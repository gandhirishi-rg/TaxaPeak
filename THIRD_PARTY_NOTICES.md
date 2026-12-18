# Third-party software used by TaxaPeak

TaxaPeak is run with R and with R packages written by other people. **They are not part of TaxaPeak and are not included in the TaxaPeak folder.** `Setup_TaxaPeak.bat` downloads them from their official sources (CRAN and Bioconductor) onto each computer. Each one stays under its own licence.

The licences below were read from the versions used for testing in December 2026. A newer version can have a different licence: the `DESCRIPTION` file of each installed package states the one that applies.

| Software | Used for | Licence |
|---|---|---|
| R | runs everything | GPL-2 \| GPL-3 |
| shiny | the app in the browser | GPL-3 |
| htmltools, httpuv | parts of shiny | GPL (>= 2) |
| bslib | the look of the app | MIT |
| DT | tables | GPL-3 |
| processx, later | runs the pipeline in the background | MIT |
| jsonlite | settings files | MIT |
| openxlsx | the Excel report | MIT |
| httr, xml2 | talking to NCBI, reading its answers | MIT |
| curl | downloading BLAST+ and the 16S database | MIT |
| dplyr, ggplot2 | counting and charts | MIT |
| ape | trees: distances, neighbor-joining, drawing | GPL-2 \| GPL-3 |
| phangorn | trees: UPGMA, maximum likelihood | GPL (>= 2) |
| DECIPHER | lining sequences up for the tree | GPL-3 |
| Biostrings | DNA sequences | Artistic-2.0 |
| pwalign (R 4.4 or newer) | aligning forward and reverse reads | see its DESCRIPTION file |
| sangerseqR | reading .ab1 files, drawing chromatograms | GPL-2 |

## Included in the TaxaPeak folder

| Item | Where | Licence |
|---|---|---|
| Sora Bold (font, used for the name "TaxaPeak") | `app/www/fonts/sora-700.woff2` | SIL Open Font License 1.1, © 2019 The Sora Project Authors; full text in `app/www/fonts/OFL.txt`. The licence allows the font to be bundled with software that is sold. |

## Downloaded from NCBI onto each computer (not part of TaxaPeak)

| Item | Used for | Licence |
|---|---|---|
| BLAST+ (`blastn`, `blastdbcmd`), by NCBI | BLAST on this computer | A "United States Government Work", in the public domain in the United States ([NCBI public domain notice](https://spdx.org/licenses/NCBI-PD.html)); the notice is kept next to the programs as `LICENSE`. |
| 16S ribosomal RNA database (Bacteria and Archaea type strains), by NCBI | the sequences BLAST compares with | NCBI data. NCBI places no restrictions on the use of its databases; some records may be subject to rights of their submitters (see NCBI's policies). |

Both are fetched by `setup/get_blast.R` from `https://ftp.ncbi.nlm.nih.gov` straight onto the computer that uses them, and kept in the user profile; they are not in the TaxaPeak folder and are not passed on with it.

TaxaPeak also uses the public NCBI BLAST and E-utilities web services. Their use is governed by NCBI's own policies.

The source code of every package above is available from CRAN (https://cran.r-project.org) or Bioconductor (https://bioconductor.org).
