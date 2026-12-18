# =============================================================================
#  For the self-tests only: a fake NCBI download folder for "BLAST on this computer".
#  It needs BLAST+ (blastn, blastdbcmd, makeblastdb) on the test computer, packs
#  them the way NCBI does (ncbi-blast-<version>+-<platform>.tar.gz with an .md5)
#  and makes a small 16S_ribosomal_RNA database from the given sequences.
#
#    tp_make_blast_fixture(dir, seqs)  seqs: named character vector; the names are
#      "<accession> <title>" lines, e.g. "NR_115714.1 Bacillus cereus ATCC 14579 16S ..."
#  Returns the folder to serve (python3 -m http.server --directory <it>), or NULL
#  when BLAST+ is not installed here.
# =============================================================================
tp_make_blast_fixture <- function(dir, seqs, version = "2.12.0") {
  tools_needed <- Sys.which(c("blastn", "blastdbcmd", "makeblastdb"))
  if (any(!nzchar(tools_needed))) return(NULL)
  www <- file.path(dir, "www")
  latest <- file.path(www, "blast", "executables", "blast+", "LATEST")
  dbdir <- file.path(www, "blast", "db")
  dir.create(latest, recursive = TRUE); dir.create(dbdir, recursive = TRUE)
  md5 <- function(f) writeLines(sprintf("%s  %s", unname(tools::md5sum(f)), basename(f)), paste0(f, ".md5"))
  # the program archive, laid out like NCBI's
  top <- sprintf("ncbi-blast-%s+", version)
  stage <- file.path(dir, "stage"); dir.create(file.path(stage, top, "bin"), recursive = TRUE); dir.create(file.path(stage, top, "doc"))
  file.copy(tools_needed[c("blastn", "blastdbcmd")], file.path(stage, top, "bin", c("blastn", "blastdbcmd")))
  writeLines("BLAST+ (test copy)", file.path(stage, top, "doc", "README.txt"))
  arc <- file.path(latest, sprintf("%s-%s.tar.gz", top, tp_blast_platform()))
  old <- setwd(stage); utils::tar(arc, files = top, compression = "gzip", tar = "internal"); setwd(old)
  md5(arc)
  # a second, older archive for the same platform and one for another platform: the newest fitting one must be picked
  file.copy(arc, file.path(latest, sprintf("ncbi-blast-2.2.31+-%s.tar.gz", tp_blast_platform())))
  file.copy(arc, file.path(latest, "ncbi-blast-9.9.9+-other-platform.tar.gz"))
  # the database
  fa <- file.path(dir, "ref.fasta")
  writeLines(paste0(">", names(seqs), "\n", seqs), fa)
  dbstage <- file.path(dir, "dbstage"); dir.create(dbstage)
  out <- system2(tools_needed[["makeblastdb"]], c("-in", fa, "-dbtype", "nucl", "-parse_seqids",
                 "-title", shQuote("16S ribosomal RNA (Bacteria and Archaea type strains)"),
                 "-out", file.path(dbstage, "16S_ribosomal_RNA")), stdout = TRUE, stderr = TRUE)
  dbarc <- file.path(dbdir, "16S_ribosomal_RNA.tar.gz")
  old <- setwd(dbstage); utils::tar(dbarc, files = list.files("."), compression = "gzip", tar = "internal"); setwd(old)
  md5(dbarc)
  www
}
