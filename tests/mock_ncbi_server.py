#!/usr/bin/env python3
"""
A tiny fake NCBI, used by tests/test_ncbi_mock.R to exercise the pipeline's
real network code (httr calls, response parsing, polling, caching) without
touching the real NCBI servers.

It speaks just enough of two protocols:

  BLAST URL API (Blast.cgi)
    POST CMD=Put                       -> HTML page with  RID = ...  RTOE = ...
    GET  CMD=Get&FORMAT_OBJECT=SearchInfo&RID=...
                                       -> Status=WAITING / READY / FAILED, ThereAreHits=yes|no
    GET  CMD=Get&FORMAT_TYPE=XML&RID=... -> BLAST XML built from tests/fixtures/blast_example.xml

  E-utilities
    POST esummary.fcgi  db=nuccore  -> JSON  {"result": {"uids": [...], "<uid>": {...}}}
    POST efetch.fcgi    db=taxonomy -> the fixture TaxaSet XML

Test hooks (so the R test can trigger each code path):
  * a FASTA query whose name contains NOHITS  -> that request reports no hits
  * a FASTA query whose name contains FAILME  -> that request reports Status=FAILED
  * --reject-db NAME   -> a Put with this DATABASE gets NCBI's "no RID" error page
  * --waits N          -> report WAITING N times before READY (default 1)
  * --log FILE         -> one line per request: METHOD PATH [key params]

Usage:  python3 mock_ncbi_server.py --port 8765 --fixtures tests/fixtures [--reject-db X] [--waits 2] [--log req.log]
"""
import argparse
import csv
import json
import os
import re
import sys
import threading
import xml.etree.ElementTree as ET
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from urllib.parse import parse_qs, urlparse

ARGS = None
STATE = {"rid_counter": 0, "jobs": {}, "lock": threading.Lock()}
FIXTURE_ITERATIONS = []   # list of (xml_string_of_Iteration, has_hits)
ACC2TAXID = {}
TAXONOMY_XML = ""
NUCCORE = []              # sequences served by efetch db=nuccore (see --nuccore-fasta)


def load_fixtures(d):
    global TAXONOMY_XML
    tree = ET.parse(os.path.join(d, "blast_example.xml"))
    for it in tree.getroot().iter("Iteration"):
        has_hits = it.find("Iteration_hits") is not None and len(it.find("Iteration_hits")) > 0
        if has_hits:
            FIXTURE_ITERATIONS.append(ET.tostring(it, encoding="unicode"))
    with open(os.path.join(d, "accession_taxid.csv"), newline="") as f:
        for row in csv.DictReader(f):
            ACC2TAXID[row["Accession"]] = row["TaxID"]
    with open(os.path.join(d, "taxonomy_example.xml"), encoding="utf-8") as f:
        TAXONOMY_XML = f.read()


def log(line):
    if ARGS.log:
        with open(ARGS.log, "a") as f:
            f.write(line + "\n")


def parse_fasta(text):
    names = []
    for line in text.splitlines():
        if line.startswith(">"):
            names.append(line[1:].split()[0])
    return names


def blast_xml_for(names):
    """One BlastOutput with one Iteration per query, cycling through the fixture iterations."""
    its = []
    for i, name in enumerate(names):
        if "NOHITS" in name:
            its.append(
                "<Iteration><Iteration_iter-num>%d</Iteration_iter-num><Iteration_query-ID>Query_%d</Iteration_query-ID>"
                "<Iteration_query-def>%s</Iteration_query-def><Iteration_query-len>900</Iteration_query-len>"
                "<Iteration_hits></Iteration_hits><Iteration_message>No hits found</Iteration_message></Iteration>"
                % (i + 1, i + 1, name))
            continue
        tmpl = FIXTURE_ITERATIONS[i % len(FIXTURE_ITERATIONS)]
        tmpl = re.sub(r"<Iteration_iter-num>\d+</Iteration_iter-num>", "<Iteration_iter-num>%d</Iteration_iter-num>" % (i + 1), tmpl)
        tmpl = re.sub(r"<Iteration_query-ID>[^<]*</Iteration_query-ID>", "<Iteration_query-ID>Query_%d</Iteration_query-ID>" % (i + 1), tmpl)
        tmpl = re.sub(r"<Iteration_query-def>[^<]*</Iteration_query-def>", "<Iteration_query-def>%s</Iteration_query-def>" % name, tmpl)
        its.append(tmpl)
    return ('<?xml version="1.0"?>\n<!DOCTYPE BlastOutput PUBLIC "-//NCBI//NCBI BlastOutput/EN" '
            '"http://www.ncbi.nlm.nih.gov/dtd/NCBI_BlastOutput.dtd">\n<BlastOutput>'
            "<BlastOutput_program>blastn</BlastOutput_program><BlastOutput_version>BLASTN 2.17.0+</BlastOutput_version>"
            "<BlastOutput_db>mock</BlastOutput_db><BlastOutput_iterations>" + "".join(its) +
            "</BlastOutput_iterations></BlastOutput>\n")


class Handler(BaseHTTPRequestHandler):
    def log_message(self, *a):  # keep the console quiet
        pass

    def _send(self, body, ctype="text/html"):
        data = body.encode("utf-8")
        self.send_response(200)
        self.send_header("Content-Type", ctype + "; charset=UTF-8")
        self.send_header("Content-Length", str(len(data)))
        self.end_headers()
        self.wfile.write(data)

    def _params(self):
        u = urlparse(self.path)
        q = {k: v[0] for k, v in parse_qs(u.query).items()}
        if self.command == "POST":
            n = int(self.headers.get("Content-Length", 0))
            body = self.rfile.read(n).decode("utf-8")
            q.update({k: v[0] for k, v in parse_qs(body).items()})
        return u.path, q

    def do_GET(self):
        self.handle_any()

    def do_POST(self):
        self.handle_any()

    def handle_any(self):
        path, q = self._params()
        if path.endswith("Blast.cgi"):
            return self.blast(q)
        if path.endswith("esummary.fcgi"):
            return self.esummary(q)
        if path.endswith("efetch.fcgi"):
            return self.efetch(q)
        self.send_error(404)

    # ---------------------------------------------------------------- BLAST
    def blast(self, q):
        cmd = q.get("CMD")
        if cmd == "Put":
            db = q.get("DATABASE", "")
            names = parse_fasta(q.get("QUERY", ""))
            log("POST Blast.cgi Put db=%s n=%d email=%s tool=%s expect=%s hitlist=%s megablast=%s entrez=%s" % (
                db, len(names), q.get("EMAIL", "-"), q.get("TOOL", "-"), q.get("EXPECT", "-"),
                q.get("HITLIST_SIZE", "-"), q.get("MEGABLAST", "-"), q.get("ENTREZ_QUERY", "-")))
            if db in ARGS.reject_db:
                # what NCBI really returns for an unknown database: HTTP 200, an error, no RID
                return self._send("<html><body><p class=\"error\">Message ID#24 Error: Failed to read the Blast query: "
                                  "Database %s is not available</p></body></html>" % db)
            with STATE["lock"]:
                STATE["rid_counter"] += 1
                rid = "MOCK%05d" % STATE["rid_counter"]
                STATE["jobs"][rid] = {"names": names, "polls": 0,
                                      "fail": any("FAILME" in n for n in names)}
            return self._send("<html><body>\n<!--QBlastInfoBegin\n    RID = %s\n    RTOE = 2\nQBlastInfoEnd\n-->\n"
                              "<p>Your request has been submitted</p></body></html>" % rid)
        if cmd == "Get":
            rid = q.get("RID", "")
            job = STATE["jobs"].get(rid)
            if q.get("FORMAT_OBJECT") == "SearchInfo":
                log("GET Blast.cgi SearchInfo rid=%s" % rid)
                if job is None:
                    return self._send("<!--QBlastInfoBegin\n\tStatus=UNKNOWN\nQBlastInfoEnd\n-->")
                job["polls"] += 1
                if job["polls"] <= ARGS.waits:
                    return self._send("<!--QBlastInfoBegin\n\tStatus=WAITING\nQBlastInfoEnd\n-->")
                if job["fail"]:
                    return self._send("<!--QBlastInfoBegin\n\tStatus=FAILED\nQBlastInfoEnd\n-->")
                hits = "yes" if any("NOHITS" not in n for n in job["names"]) else "no"
                return self._send("<!--QBlastInfoBegin\n\tStatus=READY\n\tThereAreHits=%s\nQBlastInfoEnd\n-->" % hits)
            if q.get("FORMAT_TYPE") == "XML":
                log("GET Blast.cgi XML rid=%s" % rid)
                if job is None:
                    return self._send("<html>unknown RID</html>")
                return self._send(blast_xml_for(job["names"]), "text/xml")
        self.send_error(400)

    # ------------------------------------------------------------ E-utilities
    def esummary(self, q):
        ids = [i for i in q.get("id", "").split(",") if i]
        log("POST esummary db=%s n=%d api_key=%s tool=%s" % (q.get("db"), len(ids), "yes" if q.get("api_key") else "no", q.get("tool", "-")))
        result = {"uids": []}
        for i, acc in enumerate(ids):
            tid = ACC2TAXID.get(acc)
            if tid is None:
                continue                       # unknown accession: NCBI simply leaves it out
            uid = str(900000 + i)
            result["uids"].append(uid)
            result[uid] = {"uid": uid, "caption": acc.split(".")[0], "accessionversion": acc,
                           "title": "mock title", "taxid": int(tid), "slen": 1500}
        return self._send(json.dumps({"header": {"type": "esummary", "version": "0.3"}, "result": result}), "application/json")

    def efetch(self, q):
        ids = set(i for i in q.get("id", "").split(",") if i)
        log("POST efetch db=%s n=%d api_key=%s" % (q.get("db"), len(ids), "yes" if q.get("api_key") else "no"))
        if q.get("db") == "nuccore":
            # reference sequences for the Tree page: made-up names, sequences from --nuccore-fasta
            out = []
            for acc in sorted(ids):
                if not NUCCORE:
                    continue
                k = sum(acc.encode()) % len(NUCCORE)
                out.append(">%s Mockbacter exemplum strain M%d 16S ribosomal RNA, partial sequence\n%s" % (acc, k, NUCCORE[k]))
            return self._send("\n".join(out) + "\n", "text/plain")
        root = ET.fromstring(TAXONOMY_XML)
        for tx in list(root):
            own = {tx.findtext("TaxId")} | {a.text for a in tx.findall("AkaTaxIds/TaxId")}
            if not own & ids:
                root.remove(tx)
        return self._send('<?xml version="1.0" ?>\n' + ET.tostring(root, encoding="unicode"), "text/xml")


def main():
    global ARGS
    p = argparse.ArgumentParser()
    p.add_argument("--port", type=int, default=8765)
    p.add_argument("--fixtures", default=os.path.join(os.path.dirname(__file__), "fixtures"))
    p.add_argument("--reject-db", action="append", default=[])
    p.add_argument("--waits", type=int, default=1)
    p.add_argument("--log", default="")
    p.add_argument("--nuccore-fasta", default="", help="FASTA file whose sequences are served as nuccore records")
    ARGS = p.parse_args()
    load_fixtures(ARGS.fixtures)
    if ARGS.nuccore_fasta:
        with open(ARGS.nuccore_fasta) as f:
            seq = None
            for line in f:
                line = line.strip()
                if line.startswith(">"):
                    if seq:
                        NUCCORE.append(seq)
                    seq = ""
                elif seq is not None:
                    seq += re.sub("[^A-Za-z]", "", line).upper()
            if seq:
                NUCCORE.append(seq)
    srv = ThreadingHTTPServer(("127.0.0.1", ARGS.port), Handler)
    print("mock NCBI listening on http://127.0.0.1:%d" % ARGS.port, flush=True)
    try:
        srv.serve_forever()
    except KeyboardInterrupt:
        pass


if __name__ == "__main__":
    main()
