# TaxaPeak

**From chromatogram peaks to the name of your bacterium.**

<img src="docs/img/logo.png" width="96" align="right" alt="TaxaPeak logo">

TaxaPeak is a point-and-click app for identifying bacteria from Sanger 16S reads (`.ab1` files). It trims the reads, joins forward and reverse, BLASTs them against NCBI's 16S type strains — on your own computer, in seconds — and gives each sample a careful name. It teaches while it works: every step has a short lesson, and every number has a stop sign that shows how far it is safe to go.

It runs on your own computer and opens in your web browser. Your `.ab1` files stay on your computer.

Inside is [`Sanger_Pipeline.R`](app/engine/Sanger_Pipeline.R) v2.2, its code unchanged (only its author lines were updated on 7 December 2026). The app starts that script for every run, so the app and the script give the same results.

## Start in three steps (Windows)

1. Download and unzip TaxaPeak, for example to `D:\TaxaPeak`.
2. Double-click **`Setup_TaxaPeak.bat`**. It needs the internet once and takes 10–20 minutes. It:
   - finds R 4.1 or newer (it installs R only if the computer has none);
   - downloads the R packages that are missing into `TaxaPeak\library` — your R installation is not changed;
   - checks that everything works;
   - gets **BLAST+**, NCBI's own BLAST program, and NCBI's **16S type-strain database** into your user profile, so BLAST runs on your computer (see [Where BLAST runs](#where-blast-runs)). If this step fails, the setup goes on and you can get them later from the app;
   - puts a **TaxaPeak** shortcut with the TaxaPeak logo on your Desktop and in the Start menu.
3. Double-click the **TaxaPeak** shortcut. Your browser opens. Follow the steps on the left.

**The logo on the shortcut.** Windows keeps a picture of every icon it has drawn, filed under the path of the icon file, and can go on showing an old or empty picture after the logo file at that path was replaced (a new TaxaPeak copied over the old one). So the shortcut does not point into the TaxaPeak folder: it points to a copy of the logo in your profile, `%LOCALAPPDATA%\TaxaPeak\icons\taxapeak-<8 characters>.ico`, whose name is a fingerprint of the logo — a path Windows has never drawn, so it reads the file. Each time TaxaPeak starts, it brings the logo of its own Desktop and Start-menu shortcuts up to date this way, in the background (`setup\shortcut.ps1 -Repair`: only shortcuts that start this TaxaPeak folder, only their icon). So after copying a new TaxaPeak over the old one, starting it once from the old shortcut is enough. If the Desktop still shows an old icon, press F5 on the Desktop, or sign out and in again.

A small window stays open (minimised) while TaxaPeak runs. Closing it stops TaxaPeak. Closing the browser tab also stops it, unless a run is still working.

On macOS or Linux there is no installer yet. Install the packages with `Rscript setup/install_packages.R`, then start with `Rscript setup/launch.R`.

## What you do in the app

| Step | Page | What happens |
|---|---|---|
| 1 | **Your files** | Point to the folder with your `.ab1` files. TaxaPeak shows how it understood every file name: sample, forward or reverse, group, duplicate copies, negative controls. In **Make pairs yourself** and **Forward and reverse read of each sample** you can choose the reads yourself (see below). |
| 2 | **Your numbers** | The recommended settings are already chosen. Look at the **traces** of any sample to see where the trimming numbers cut each read. Move a slider and click **Try these numbers**: in a few seconds you see how many samples pass, how many hidden errors come with them, and how many could still reach a species name. **Show me** draws the whole range of one number. Choose where BLAST runs, and whether names may come from type strains only. |
| 3 | **Run** | Choose *Quality check only* (about a minute, no internet), a *Test run* (a few samples with BLAST) or the *Full run*. While it works you read the lesson for the current step. |
| 4 | **Results** | Names with confidence, charts per rank and per group, the BLAST hits and chromatograms of any sample, a list of samples that deserve a second look, and all files (Excel, FASTA, PDFs, methods text). |
| 5 | **Tree** | A family tree of your samples and the type strains they matched: neighbor-joining, UPGMA or maximum likelihood, drawn as a phylogram, cladogram, circular or unrooted tree, with identity and alignment charts. |
| ? | **Learn** | All lessons and quizzes of the pipeline in one place. |

## Choosing the forward and reverse reads yourself

TaxaPeak pairs the reads by their file names. On the **Your files** page you can change that in two places.

**Make pairs yourself** lists every read with a tick box, how TaxaPeak read its name, and where it is used now. Tick the forward and the reverse read of one sample, give the sample a name and click **Pair the ticked reads**. The pair moves into the table below (marked "pair you made") and goes on to the run; its reads leave the sample they were in, and they leave this list too (tick *show them* to see them again). If you tick all the reads of a sample, the new sample may keep that sample's name.

**One read only.** Tick one read to make a sample of a single read. If the read belongs to a sample that has two reads, **Use only this read for sample …** keeps the sample and leaves its other read out (for example a forward read with no good bases).

**Suggested samples.** Above the list, TaxaPeak suggests samples for the reads that are in no sample yet: pairs whose names are the same apart from the direction, and reads that find no partner as samples of one read (a read whose name says nothing about the direction is taken as forward; BLAST searches both strands). **Accept** takes one suggestion, **Accept all pairs** the pairs, **Accept all, also the single reads** everything.

**How TaxaPeak reads a file name — folder by folder.** The pipeline reads each name on its own with four patterns (`F12…`, `12F…`, `<name>_<primer>`, `…_PCR_<id>_<primer>…`) and, if those fail, the sample name stored inside the `.ab1` file. A name can often be read in more than one way: `60F` is "sample 60, forward" in your files but would be the primer 60F in others; `R1-3_27F` is the forward read of sample R1-3, but the pipeline's F/R-first pattern reads "reverse read of sample 1". So TaxaPeak reads **all the names of a folder together**, the way a person would:

- it cuts every name into parts and finds every part that could say the direction: `F`/`R` first or last (`F08`, `60F`, `Swab12F`, `S12F1`), a word of its own (`F`, `fwd`, `rev`, `forward`, `reverse`), a primer name (`27F`/`1492R`, `515F`/`806R`, `fD1`/`rP2`, `ITS1`/`ITS4`, `NL1`/`NL4`, `M13F`/`M13R`, `LCO1490`/`HCO2198` …), or a label with the direction glued on (`GoFw`);
- it tries every way of reading on all names of the folder and keeps the way that pairs the most reads — one forward and one reverse with the same rest of the name, never two of one direction. A second way is tried on the reads the first leaves unpaired, so a folder may mix two ways of naming;
- what is the same in both reads of a pair is the sample; what differs (a well, a capillary number) is not; a word every name of the folder has (`16S`, `PCR`, `premixed`, an order number) is left out of the sample's name;
- what a sequencer adds is ignored: the date and everything after it (time, capillary, run protocol: `F122025-11-03-16-55-020116-55-02StdSeq50_POP7_Z` is forward of sample 12), a well with its capillary at the end (`_A01_001`), a copy mark (`(2)`, ` - Copy`, `Copy of`).

The card **How the file names were read** (right under the tiles) lists the ways of naming found, each with an example and how many reads and pairs it covers, and checks the pipeline's reading against TaxaPeak's. For names straight from an ABI sequencer it finds, for example, *F or R first, then the sample* (`F082025-10-30…` → sample 8, forward) and *the sample, then F or R* (`60F2025-11-27…` → sample 60, forward), and says when the pipeline read every name the same way. Where TaxaPeak's reading of a folder pairs more reads than the pipeline's, the card shows that folder with examples ("`F2-1_1492R.ab1`: the pipeline read sample 2, forward; TaxaPeak reads sample F2-1, reverse") and a button **Use TaxaPeak's reading**; **Back to the pipeline's reading** undoes it. A run then uses TaxaPeak's reading the same way it uses your own choice of reads (below), and the list saved with the results says which reads were read by TaxaPeak.

How well does this work? The tests read 355 names written in 37 ways seen in Sanger work (the two above, single-digit samples, primers with wells, `27F_S1`, `Isolate 12 forward`, `12_fwd`, `BS-3_16S-F_C05`, `KP12-27F_premixed`, `HN00195723_S1_27F`, ABI's `S1F_A01_01`, `A01_S1_F`, `R2A-5_F`, `R1-3_27F`, `S12F`, `Tube15.GoFw`, `ITS1`/`ITS4`, `M13F`/`M13R`, copies, a date first, the PCR style, samples named like wells, `S12_F1`, `S12F1`, lower case, `fD1`/`rP2`, `S.12.F`, reverse reads only, a folder mixing four ways …). TaxaPeak reads all 355 right. The pipeline's own patterns read 212 right, 124 not at all (those go to *Make pairs yourself*) and 19 wrongly, in 3 of the 37 folders (`27F_S1` as sample 27, `R1-3_27F` as sample 1 reverse, `Copy of S2_27F`) — the case the card is for. 600 names in one folder are read in about a second.

Other Sanger programs solve the same problem in these ways, and TaxaPeak borrows from them: DNA Subway's *Auto Pair* pairs reads whose names are the same apart from `F`/`R`, takes every read as forward until you flip it, and lets you pair by ticking; MicroSeq strips known primer names wherever they are in the name and pairs what is left; CodonCode Aligner and Geneious split names at separators into parts you give a meaning; sangeranalyseR reads the direction from a suffix pattern or from a table you fill in. Reading a whole folder at once, and choosing the reading that pairs the most reads, is TaxaPeak's own.

**It learns.** When you pair two reads yourself, TaxaPeak notes which part of the names says forward and reverse (for example `top` and `bot`) and where it stands in the name, and reads the other names of the folder that way — in the suggestions and in the card above. The words are remembered on this computer for next time (only the words, in `pair_words.json` in your user profile); **Forget** clears them.

**Names that are the same.** Sample numbers are often used again in the next run. Two samples with the same name are kept apart, and wherever TaxaPeak shows them (Files page, results, tree) the folder each one is in is added to the name; if that folder has the same name too, the folder above it, and so on until the names differ: `1 (Inj1 2025-08-06)` and `1 (Inj1 2025-08-13)`, `12 (Run1/Plate1)` and `12 (Run2/Plate1)`. A time of day in a folder name is left out when the date is enough. Names that are already different stay as they are. The Excel report keeps the pipeline's own label (group / run / sample) and the sample key (S0001 …).

**Forward and reverse read of each sample** has one row per sample with a dropdown for the forward read and one for the reverse read:

- **Automatic** (the start): the pairing from the file names. If a sample has two forward reads (two injections), the one with more good bases is used.
- **Any other read of the same run folder**: the better injection, a read whose name was not understood, or a forward and reverse that were labelled the wrong way round.
- Under each dropdown the **whole file name** of the read it shows is written out, so long names can be told apart.
- **None**: the sample is built from one read only.
- The tick box on the left leaves a whole sample out.
- A pair you made has **Rename** and **Delete**. The rename box shows the whole names of the pair's two reads; a new name is checked like the first one. *Delete* gives the reads back to their sample.

**Read every trace (quality + pair check)** (in *Make pairs yourself*) reads every trace once. It adds the number of good bases to each read, so you can see which one is better, and fills the column **Do F and R match?**: the forward and reverse read of each sample are trimmed and lined up as the pipeline does it. Reads of one sample overlap and agree ("overlap 251 bp, 100% same"); a reverse read that matches the forward read without being reversed means the two were swapped. **All back to automatic** undoes every choice. A read can belong to one sample only; if you choose a read for a second sample, TaxaPeak says so before the run.

**Samples of one read and the minimum length.** A sample is built from one read when it has only one, or when its forward and reverse read do not overlap. The pipeline then needs that read to keep at least the *minimum length* after trimming (800 bases, step 2). If samples fail only because of this, the Results page says how many, and how many would be long enough with 700, 600 or 500 bases. The pipeline advises never to go below 500 bp; its PLAY_AROUND guide found 700 bp a reasonable choice for the swab data.

The consensus of the reads you chose is what is trimmed, joined and sent to BLAST, and *Try your numbers* uses the same reads. The pipeline script itself is not changed: for such a run it is handed only your reads, renamed in memory to `<sample>__F__<file>` and `<sample>__R__<file>`, which is how they appear in the Excel report. Nothing is renamed or moved on disk. The results folder gets `TaxaPeak_read_choice.csv`, a list of which read went into which sample and which samples you left out.

## Looking at the traces (Your numbers)

The card **Trimming the ends** shows the chromatogram of every read of one sample, so the trimming numbers can be judged on the peaks themselves. Choose a sample in the list, or step through them with ◀ ▶.

For each read:

- a **strip with the quality of every base** over the whole read: the bars that your numbers keep are coloured, the bars they cut away are grey. The line is the average quality over your window, the dashed line the quality it must reach;
- the **trace itself**: the four dyes (A green, C blue, G black, T red), the base calls and the quality bar of each base. What your numbers cut away is grey and striped; your cut is a solid line, the cut of the recommended numbers a dashed orange line. Drag the trace sideways, click the strip above it, or use *Your first cut* / *Your last cut*.

Move a slider and the cuts move with it. Under the traces a small table shows what the numbers do to the sample: how much of each read is kept, whether forward and reverse are joined, and whether the final sequence goes on to BLAST — with your numbers and with the recommended ones. All of it is worked out with the pipeline's own trimming and joining, so it is exactly what a run would do.

Good cuts: the messy start (dye blobs, low and overlapping peaks) and the tired end (wide, low, mixed peaks) are grey; clean, separate peaks are kept.

## Where BLAST runs

**Why BLAST at NCBI can take hours.** Every search at NCBI waits in NCBI's public queue, shared by everyone in the world. NCBI says how long it expects ("NCBI estimate ~16495 s" in the run's lines is about 4½ hours for one request). TaxaPeak waits at most 30 minutes for a request and then tries the samples again one by one, as NCBI asks, so at busy times a run can take hours. Nothing is wrong with your computer or your data.

**On this computer (the default).** TaxaPeak runs BLAST+, NCBI's own BLAST program, against NCBI's **16S ribosomal RNA database** (the type strains of Bacteria and Archaea) on your computer. It is the same database as *16S rRNA, type strains only* at NCBI, without the queue: a search takes seconds. Only the names of the hits are looked up at NCBI afterwards (quick, needs the internet).

- The setup gets BLAST+ and the database once (a download of a few hundred MB). Or click **Get BLAST+ and the 16S database** in step 2.
- They go into your user profile, not the TaxaPeak folder, so a new TaxaPeak version keeps them: `%LOCALAPPDATA%\R\data\R\TaxaPeak\blast` on Windows.
- Both come from `ftp.ncbi.nlm.nih.gov` and are checked against the checksums NCBI publishes next to them before anything is unpacked. A BLAST+ that does not start is not kept.
- NCBI updates the database from time to time. **Get a fresh copy of the 16S database** in step 2 fetches the current one; the methods text of every run names the BLAST+ version and the date of the database.
- Results of different database versions are kept apart in the cache.
- If Windows says that a part BLAST+ needs is missing, install Microsoft's *Visual C++ Redistributable (x64)* and click the button again.

**At NCBI.** Needed for the big databases `core_nt` and `nt` (all of GenBank), which are far too large to download. The searches wait in NCBI's queue, as above. Finished searches are saved, so a stopped run continues where it stopped.

**Name only from type strains.** Type strains are the reference strains that define a species. The 16S database holds nothing else, so with it every name comes from a type strain. With `core_nt` or `nt` you can tick **Name only from type strains**: NCBI then searches only sequences from type material (NCBI's Entrez filter `"sequence from type"[filter]`). Fewer hits, but trustworthy ones. The methods text says so.

## The Tree page

After a run, the Tree page shows how your samples are related to each other and to the type strains.

1. **Choose what goes in.** All samples that passed (up to 300 sequences in one tree), or only some groups or genera. Add the best type-strain match of each sample (or the best three); TaxaPeak fetches their sequences from NCBI once and keeps them in your results folder. You can add your own accession numbers, for example an outgroup.
2. **Choose how to build it.** Neighbor-joining (with K80, JC69, TN93 or plain differences), UPGMA, or maximum likelihood (GTR+G). Neighbor-joining and UPGMA can add bootstrap support (100 or 500 repeats).
3. **Look at it.** Phylogram (branch length = amount of change), cladogram (branching order only), circular or unrooted. Root it at the midpoint or on any sequence. Samples are coloured by group; type strains are grey and italic.
   **Drawing** (open it under the view): the arms of the cladogram by the number of sequences below a branch (the usual cladogram) or in even steps, a slanted cladogram, the length of the arms (30 to 100 % of the width the names leave free), line width, space between the names, names lined up on the right with dotted lines, the order of the branches (smaller or larger groups on top), from which bootstrap value the numbers are shown, and the scale bar. In a phylogram the arm lengths are the amount of change and are not changed; the whole tree can only be made narrower. The pictures and the PDF are drawn the same way.
4. **Charts.** A table of percent identity for every pair, the alignment as a picture (where does each sequence differ?), and the agreement along the gene.
5. **Names, colours and groups.** Rename any sequence (one by one, or all at once: *sample + name*, *sample only*, *name + sample*), make groups of your own (for example "Soil isolates"), tick sequences and put them into a group, and give every group a colour. Choose whether the colour goes on the names, on the branches of a group, as a dot at each tip, and whether the legend is in the picture. The tree, the charts, the pictures you save and the tree files all use your names; they are kept in the results folder (`TaxaPeak_tree_style.json`), so the next tree of the same results starts with them.
6. **Save the picture.** The tree as shown (or one of its charts) as **SVG** or **PDF** (lines and letters: sharp at any size, no dpi needed, editable in Inkscape or Illustrator) or as **PNG** or **TIFF** at **300, 350, 600 or 1200 dpi**. Choose the width (one or two journal columns, an A4 page, or any size from 3 to 120 cm), the height (or let it fit the tree; up to 250 cm, enough for 300 sequences at 8 pt), the text size and a white or see-through background. *Save in the results folder* or *Download*.
7. **Files.** The tree as Newick (opens in MEGA, FigTree, iTOL), the aligned FASTA, the identity table, a PDF with phylogram, cladogram and charts, a methods paragraph with references, and a list of the names, groups and colours. *Save the files again* writes them with your latest names and colours.

Big trees: 300 sequences were lined up in about 10 seconds and took about 1.5 minutes as a maximum-likelihood tree and half a minute for 100 bootstrap repeats on the test computer (2 cores); 500 repeats take about five times as long. A tree of 300 is tall: save it as a picture to see it whole.

Sequences are lined up with DECIPHER; trees are built with ape and phangorn. Sequences that share fewer than 300 bases with others (for example a forward-only and a reverse-only read) are left out and named, because their distance would be noise. The tree is an addition of the app: the pipeline script itself has no tree step, and a tree does not replace the naming rules.

## Stop signs

Every slider has a safe range, taken from [`PLAY_AROUND.md`](docs/PLAY_AROUND.md) of the pipeline. Outside it the app shows why you should stop. Examples:

| Number | Recommended | Safe range | Why stop |
|---|---|---|---|
| Trimming quality | Q20 | Q15 – Q25 | below Q15 the hidden errors rise fast |
| Minimum length | 800 bp | 500 – 800 bp | 500 bp is the published minimum for 16S identification |
| Species threshold | 99 % | 98.7 – 99.5 % | below 98.7 % different species are often this similar |
| Lead over the next species | 0.8 % | 0.5 – 1.0 % | species within 0.5 % cannot be told apart by 16S |

The two NCBI waiting times (at least 10 seconds between searches, status checks at most once a minute) are not on any slider. The app never goes below them.

## Your data, NCBI and your key

- Your `.ab1` files are only read. Results are written to the folder you choose.
- With BLAST on this computer (the default) no sequence leaves your computer: only the accession numbers of the hits are looked up at NCBI to get their names. With BLAST at NCBI, the sequences you BLAST are sent to NCBI, as the NCBI website would do.
- NCBI asks for an e-mail address from programs that use BLAST. The API key is optional.
- The e-mail and the key are saved in your personal `.Renviron` file (the same place the pipeline script uses), **never in the TaxaPeak folder**. So they are never passed on when the folder is copied.
- Neither of them is written into the results folder or the Excel report, and the saved key is never sent to the browser page.
- TaxaPeak answers only to the browser window it opened itself on this computer. Other web sites, other programs and other computers cannot use it. See [SECURITY.md](SECURITY.md) for all guards, what a full check of the code found, and what is not covered.
- NCBI asks that jobs of more than 50 searches run at weekends or between 9 pm and 5 am US Eastern time. The app tells you when your job is that big.

## Folder layout

```
TaxaPeak/
├── Setup_TaxaPeak.bat        one-time setup (double-click)
├── Start_TaxaPeak.bat        start the app
├── START_HERE.txt            the same instructions, short
├── app/
│   ├── app.R                 start file of the app
│   ├── engine/
│   │   ├── Sanger_Pipeline.R the pipeline, v2.2, its code unchanged
│   │   ├── run_pipeline.R    runs it in a second R process
│   │   └── read_choice.R     your own choice of forward and reverse reads
│   ├── code/                 the app: pages, buttons, tables, stop points, trees
│   └── www/                  look (CSS), logo, Windows icon, the Sora font for the name
├── setup/                    setup.ps1, install_packages.R, verify.R, launch.R, get_blast.R (BLAST+ and the 16S database), shortcut.ps1 (the shortcuts and their logo)
├── tests/                    self-tests and a fake NCBI for testing
├── SECURITY.md               what is sent and written, the guards, what was checked
├── CHANGELOG.md              what changed in each version
├── CITATION.cff              how to cite TaxaPeak
├── CHECKSUMS.sha256          SHA-256 of every program file (compared by the setup and the Start page)
└── library/                  R packages (made by the setup on each computer)
```

BLAST+ and the 16S database are not in the TaxaPeak folder: they are in your user profile (see [Where BLAST runs](#where-blast-runs)).

## Testing

```
Rscript tests/test_app.R                                   # 190 checks, no data needed
Rscript tests/test_app.R --input "D:/Sequencing/Input"     # 238 checks, with your .ab1 files
python3 tests/test_browser.py --input "D:/Sequencing/Input"  # 125 checks, a real browser clicks through every page and plays the attacker
pwsh -File tests/test_shortcut.ps1                         # 15 checks of the shortcut script, with stand-in shortcuts (test_app.R runs it when PowerShell is there)
```

The last two start a fake NCBI on your own computer (`tests/mock_ncbi_server.py`), so nothing is sent to NCBI. The names that the fake NCBI returns are made up; they only test that the app handles answers correctly. If BLAST+ is installed on the test computer, the tests also build a fake NCBI download folder (`tests/blast_fixture.R`) and test the download of BLAST+ and the database, refused downloads, and runs with BLAST on this computer.

What the tests check, among other things:

- the Files page preview agrees with the real run, file by file;
- a run started by the app gives the same sequences and the same names as the script run by hand with the same settings;
- a results folder made by the plain script (without the app) opens in the app;
- every default sits inside its safe range, and the stop signs fire outside it;
- all three tree methods find the families that were put into made-up sequences, and a tree written to a file reads back as the same tree;
- file names of 16 different shapes are read as the right sample and direction; samples with the same name get the folder names that tell them apart; a read without a partner is suggested as a sample of one read;
- a tree of 300 sequences is built, the cladogram can be drawn in every way the Drawing panel offers, and forged drawing values are not taken over;
- your names, groups and colours reach the tree, the charts, the saved pictures and the tree files, and are still there after the tree is built again; SVG, PDF, PNG and TIFF pictures are written at the size and dpi you chose, and a picture that is too big is refused;
- the trimming and joining shown with the traces are what the run did, sample by sample, and the four dyes of a trace are matched to the right bases;
- a download that does not match NCBI's checksum is refused, and a BLAST+ that does not start is not kept;
- with *Name only from type strains* every search asks NCBI for sequences from type material only;
- the guards hold when attacked: another web site, a missing start secret, a crafted key, a disguised script, hostile text in results, a changed program file.

**Tested so far:** Linux, R 4.3.3, against the fake NCBI, and BLAST+ 2.12.0 (Linux) from a fake NCBI download folder. The shortcut script with stand-in shortcuts under PowerShell 7 (Linux). On Windows, the setup of 0.4.2 ran once on one PC (R 4.5.2): all five steps passed, the packages and BLAST+ were found, and both shortcuts were made — but their logo did not show, which 0.4.3 changes (see *The logo on the shortcut*). **Not tested yet:** the 0.4.3 shortcut on Windows, whether BLAST+ for Windows starts, the real 16S database, the folder dialog on Windows, R 4.4 or newer for a whole run, and a search at the real NCBI. Please run a *Test run* with a few samples first.

## Limits

- Made for bacterial 16S reads sequenced from both ends. Other genes work only with the `nt` database, and the naming thresholds are 16S thresholds.
- One run at a time.
- A sequence identity from 16S cannot separate some close species (for example *Bacillus cereus* / *anthracis* / *thuringiensis*). The app then reports the genus and lists the competitors. That is the method's limit, not an error.
- Not for clinical diagnosis.

## How to cite

Gandhi, R. R., & Khandeparker, R. (2026). *TaxaPeak: Software for Identifying Bacteria from Sanger Sequencing Reads* (Version 0.4.3) [Computer software]. Zenodo. https://doi.org/10.5281/zenodo.25382240

The same is in [CITATION.cff](CITATION.cff).

## Authors and licence

Authors: **Rishi Rajendra Gandhi** (first author) and **Dr. Rakhee Khandeparker** (second author).

TaxaPeak was developed at CSIR-National Institute of Oceanography, Dona Paula, Goa, India.

Copyright © 2026 Rishi Rajendra Gandhi, Dr. Rakhee Khandeparker, Council of Scientific and Industrial Research (CSIR), India, and Academy of Scientific and Innovative Research (AcSIR), India. Licensed under **[CC BY-NC-ND 4.0](https://creativecommons.org/licenses/by-nc-nd/4.0/)** (Creative Commons Attribution-NonCommercial-NoDerivatives 4.0 International): you may use TaxaPeak, copy it and give it to others free of charge, as long as you name the authors. You may not use it for commercial purposes or sell it, and you may not share changed versions. For commercial use or to share a changed version, ask the authors at CSIR-National Institute of Oceanography, Dona Paula, Goa for permission. It comes without any warranty. The Sora font in `app/www/fonts` keeps its own licence (SIL Open Font License 1.1). See [LICENSE.txt](LICENSE.txt).

TaxaPeak runs with R and R packages that are not part of it and keep their own licences. See [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md).

The pipeline's methods and references (CLSI MM18; Janda & Abbott 2007; Yarza et al. 2014; NCBI BLAST developer guidelines) are described in the pipeline's README and in the `_Methods.txt` file that every run writes.
