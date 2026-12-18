# Play around: changing the numbers, and knowing when to stop

Every setting in `Sanger_Pipeline.R` is a trade-off between two things:

- **How many samples get a result.** More passes look better.
- **How trustworthy each result is.** Fewer errors and honest names.

It is easy to push the first number up. Loosening almost any setting makes more samples "pass". But past a certain point the extra samples carry hidden errors, or get species names that 16S cannot support. This guide shows what each number does, how far you can safely move it, and **where to stop and why**.

---

## The five golden rules

1. **Change one number at a time.** Otherwise you cannot tell what caused the change.
2. **Judge settings on QC numbers, not on the names you get.** Choose your settings *before* you look at the species list. If you re-tune because you "expected *Staphylococcus*", you are fitting the method to your expectation.
3. **Stop when any of these happens:**
   - the results stop improving (a plateau);
   - you reach a published limit;
   - the hidden error rate (`Errors_per_kb`) starts to rise.
4. **Write down what you used.** It is saved automatically in the **Settings** sheet and `pipeline_settings.json`. Put it in your methods.
5. **If no number helps, the problem is the sample, not the script.** Re-sequence (see the end of this file).

---

## Cheat sheet

| Setting | Default | Safe to play between | STOP at | Why stop there |
|---|---|---|---|---|
| `trim_qv` | 20 | 15 – 25 | below 15 / above 25 | below: hidden errors rise fast; above: Sanger reads rarely stay that good, so samples are lost |
| `trim_window` | 20 | 10 – 30 | below 10 / above 30 | both ends let more errors through (lowest error rate was at 20) |
| `min_single_read` | 800 | 500 – 800 | **below 500** | 500 bp is the published minimum for 16S identification |
| `min_consensus_for_blast` | 800 | 500 – 800 | **below 500** | same reason |
| `min_overlap` | 40 | 20 – 100 | below 20 / above ~100 | below: chance matches; above: real overlaps get rejected |
| `min_overlap_identity` | 90 | 85 – 95 | below 85 | lower risks joining reads from two different samples |
| `max_ambiguous_pct` | 2 | 1 – 3 | above 3 | many double peaks suggest a mixed culture; and they can never give a species name |
| `prefer_clean_pct` | 1 | keep = 100 − `id_species` | — | linked to the species threshold |
| `blast_evalue` | 1e-20 | 1e-50 – 1e-10 | looser than 1e-10 | only short, partial matches get added |
| `min_query_cover` | 90 | 80 – 98 | below 80 | the identity would describe only part of your sequence |
| `blast_max_hits` | 20 | 10 – 50 | below 10 | you may not see the competing species |
| `blast_batch_size` | 10 | 5 – 20 | above 20 | big requests time out more often |
| `blast_submit_delay` | 11 s | **do not lower** | below 10 s | **NCBI rule**, or your IP may be blocked |
| `blast_poll_interval` | 60 s | **do not lower** | below 60 s | **NCBI rule** |
| `id_species` | 99.0 % | 98.7 – 99.5 | **below 98.7** | different species are often this similar, so a name would be a guess |
| `id_genus` | 97.0 % | 94.5 – 97 | below 94.5 | different genera start to overlap |
| `tie_margin` | 0.8 % | 0.5 – 1.0 | **below 0.5** | species within 0.5 % cannot be told apart by 16S |
| `chart_top_n` | 12 | 6 – 12 | above ~12 | colours become hard to tell apart |
| `chromatogram_max` | 15 | 5 – 30 | above ~30 | the PDF gets very large (about 0.3 MB per sample) |
| `chromatogram_min_corrections` | 10 | 5 – 20 | — | lower flags more samples for review; it changes nothing in the results |

---

## How to play: takes seconds, no BLAST needed

Run this in the RStudio Console from the project folder:

```r
options(sanger.no_run = TRUE)          # load the functions, don't start the pipeline
source("Sanger_Pipeline.R")
play <- load_for_play("Input")         # reads your .ab1 files once (or give the full path)

explore_settings(play, trim_qv = c(15, 20, 25))
explore_settings(play, min_single_read = c(500, 600, 700, 800))
explore_settings(play, max_ambiguous_pct = c(1, 2, 3))
explore_settings(play, trim_qv = c(15, 20), trim_window = c(10, 20))   # two at once = every combination
```

When you vary one number, a chart is also drawn. Each row of the table is one try:

| Column | Meaning | You want it… |
|---|---|---|
| `Passed` | Samples whose final sequence passed QC | high |
| `Merged_FR` / `Single_Read` | How the passing sequences were built | more merged = longer sequences |
| `Median_Length` | Typical final length | long (≈1,400 bp when F+R merge) |
| `Mean_Pct_Ambiguous` | % of N / IUPAC letters | low |
| `Errors_per_kb` | **Hidden** wrong bases per 1,000 bp, estimated from the quality scores | low (aim < 5, stop above 10) |
| `Species_Possible` | Passing samples clean enough to reach the 99 % species threshold | high |

> Why `Errors_per_kb` matters: every wrong base lowers the BLAST identity. **10 errors per 1,000 bases = 1 % lower identity.** That is enough to fall from "species" to "genus", or to lose the 0.8 % lead over the next species. These errors are invisible in the sequence; they look like normal A, C, G and T.

### Identification thresholds: re-use your saved BLAST hits

After one full run with BLAST, you can test the naming rules without searching again:

```r
explore_identification("Output/Sanger_Results.xlsx", id_species = c(98.7, 99, 99.5), show_changes = TRUE)
explore_identification("Output/Sanger_Results.xlsx", tie_margin = c(0.5, 0.8, 1.0), show_changes = TRUE)
```

`show_changes = TRUE` lists every sample whose name changes, e.g.
`Swab 20 degree / 12   Bacillus (Genus) -> Bacillus cereus (Species)`. Ask yourself whether that new species name is really supported.

### Keeping a setting

Change the value in the `SETTINGS` list at the top of `Sanger_Pipeline.R`, then click **Source** again. You can also answer "n" when the script asks whether to keep the recommended values.

---

## Example: what happened on our test data

These numbers come from **24 samples of the swab experiment**. Your full data set will give different numbers, so run it yourself.

### Minimum length (`min_single_read`)

![Changing min_single_read](img/play_min_length.png)

| min length | Passed | Could reach species | Errors per kb |
|---|---|---|---|
| 1000 | 8 | 4 | 9.5 |
| 900 | 11 | 6 | 9.7 |
| **800 (default)** | **11** | **7** | 8.9 |
| 700 | 14 | 11 | 8.5 |
| 600 | 16 | 12 | 8.6 |
| 500 | 17 | 12 | 10.0 |
| 400 | 17 | 12 | 10.0 |

- **700 is a reasonable choice for this data.** It adds 3 samples, and 4 more could reach species level.
- **Stop at 500**, for two reasons:
  - *The data:* 400 gives exactly the same result as 500, so there is nothing left to gain (a plateau).
  - *The literature:* Janda & Abbott (2007) give **500–525 bp as the minimum** for 16S identification (1,300–1,500 bp is ideal). Below about 500 bp too few of the variable regions are covered to separate close relatives.

### Trimming quality (`trim_qv`)

![Changing trim_qv](img/play_trim_qv.png)

| trim_qv | Passed | Could reach species | Errors per kb |
|---|---|---|---|
| 10 | 15 | 3 | **29.2** |
| 15 | 14 | 4 | 14.5 |
| **20 (default)** | 11 | **7** | 8.9 |
| 25 | 11 | 6 | 7.8 |
| 30 | 4 | 3 | 3.7 |

**This is the most important lesson in this file.** Going from Q20 down to Q10:

- **"Passed" goes up**, from 11 to 15.
- **Hidden errors triple**, from 8.9 to 29.2 per 1,000 bases.
- **Samples that could be named to species fall**, from 7 to 3.

More passes, worse science. The best value is the **peak of the orange line**, here Q20. **Stop at 15 on the low side and 25 on the high side.** At Q30 only 4 of 24 samples survive, because Sanger reads rarely stay above Q30 for 800 bases.

### Other settings on the same data

- **`max_ambiguous_pct`.** Going from 2 to 5 raises "Passed" from 11 to 13, but "Could reach species" stays at **7**. The extra samples can only ever be named to genus, and they bring more errors (12.4 per kb). **Stop at 3.**
- **`trim_window`.** Error rates were 13.1 (window 5), 9.6 (10), **8.9 (20)**, 9.5 (30) and 12.2 (50) per kb. Both very small and very large windows let more errors through, so **stay between 10 and 30**.
- **`min_overlap`.** Values from 10 to 150 changed nothing, because the real overlaps in this data were 128–364 bp. At 300 most merges were lost (7 merged → 2). A setting that changes nothing is a sign to **leave it alone**.
- **`min_overlap_identity`.** Real overlaps agreed 94.7–100 %. At 95 one real merge was lost, and at 99 most were lost. Going below 85 gains nothing and risks joining reads that are not from the same sample.

---

## Setting by setting: details

### Quality trimming

- **`trim_qv`.** The average quality a 20-base window must reach for that part of the read to be kept.
  - Lower → longer reads, more passes, more hidden errors.
  - Higher → shorter, cleaner reads, fewer samples.
  - Watch `Errors_per_kb` and `Species_Possible`, not just `Passed`.
- **`trim_window`.** How many bases are averaged.
  - Too small (5) reacts to single good bases inside bad regions.
  - Too large (50) averages bad stretches together with good ones.

### Length rules

- **`min_single_read`** and **`min_consensus_for_blast`.** The minimum length of a usable sequence.
  - Longer sequences cover more of the gene's variable regions, so they separate species better.
  - Never go below 500 bp.
  - When you change `min_single_read`, `explore_settings()` moves `min_consensus_for_blast` with it.

### Merging forward and reverse reads

- **`min_overlap`.** How many bases F and R must share before they are merged.
  - In a test with shuffled (random) sequences, chance matches reached about 10 bases, so **never go below 20**.
  - A 27F/1492R amplicon is about 1,465 bp, so two 800 bp reads overlap by roughly 130 bp. Settings above about 100 reject real overlaps.
- **`min_overlap_identity`.** How well F and R must agree in the overlap, counting only clear A/C/G/T calls.
  - Real overlaps agree at about 95–100 %.
  - Much lower values would also merge reads from a sample mix-up.
- **`min_trimmed_for_pair`.** Reads shorter than this are not used for merging. It rarely matters.

### Ambiguous bases

- **`max_ambiguous_pct`.** How many N / IUPAC letters (double peaks) a sequence may contain.
  - A few are normal at noisy positions.
  - Many suggest **two templates**: a mixed colony, or two PCR products.
  - Raising it lets these through, but they cannot reach species level anyway.
- **`prefer_clean_pct`.** If the merged sequence has more ambiguous bases than this, a clean single read is used instead.
  - Keep it equal to `100 − id_species` (1 % for a 99 % species threshold).
  - If you change one, change the other.

### BLAST

- **`blast_database`.** This has the biggest effect of all.
  - `16S` (curated type strains) is the right choice for **naming** bacteria.
  - `core_nt` or `nt` contain everything, including many "uncultured bacterium" entries and some mislabelled sequences.
  - Use `nt` only when `16S` finds nothing (e.g. for fungi or non-16S genes).
- **`blast_evalue`.** For sequences of 500 bp or more, real 16S hits have E-values of about 0. Loosening beyond 1e-10 only adds short, partial matches.
- **`min_query_cover`.** Below 80 %, a 99 % identity might describe only half of your sequence. That can be a sign of a **chimera** (two organisms joined in the PCR).
  - Strict CLSI-style workflows use 98 %.
- **`blast_max_hits`.** You need enough hits to see the *competing* species. Below 10 you may miss the one that makes the name uncertain.
- **`blast_batch_size`.** Sequences sent per request. In practice, very large requests time out more often (this is not an official NCBI limit).
- **`blast_submit_delay` and `blast_poll_interval`: hard stops.** These are NCBI's published rules: at least 10 seconds between searches, and status checks at most once a minute. Lowering them gets your results no faster and can get your internet address blocked for the whole lab.

### Identification thresholds

- **`id_species`** (default 99 %, Janda & Abbott 2007; CLSI MM18).
  - Raising it to 99.5 % (Janda & Abbott's "ideal") makes names safer but fewer.
  - **Never go below 98.7 %.** That is the species boundary proposed by Kim et al. (2014: 98.65 %) and Yarza et al. (2014: 98.7 %). Below it, two *different* species are commonly this similar, so the name becomes a guess.
- **`id_genus`** (97 %, CLSI MM18). Do not go below 94.5 %, the median genus boundary from Yarza et al. (2014).
- **`tie_margin`** (0.8 %, CLSI MM18). How far ahead of every other species the best species must be.
  - Lowering it creates species names.
  - In the example BLAST results in `tests/fixtures`, a margin of 0.1 % turned **3 genus-level results into species names**. One of them picked a single name out of *B. cereus / B. thuringiensis / B. anthracis*, which 16S cannot separate.
  - **Never go below 0.5 %.** Janda & Abbott (2007) state that species within 0.5 % of each other need additional (non-sequence) tests.
- **Family / order / class / phylum** (86.5 / 82 / 78.5 / 75 %, Yarza et al. 2014). Leave these alone.

---

## When nothing helps: fix it in the lab

You have reached the limit of what the numbers can do when:

- `Passed` and `Species_Possible` hardly move, whatever you change;
- `Errors_per_kb` stays above 10;
- the forward reads are full of IUPAC letters. In our test data some forward reads had 6–9 % double peaks, while the reverse reads were almost clean.

Then improve the data instead:

- **Re-sequence the poor direction.** A clean second read lets the merge correct the first.
- **Check purity.** Re-streak to a single colony. Double peaks along a whole read usually mean two organisms.
- **Clean the PCR product.** Remove primer-dimers and leftover primers, and use the amount of DNA the sequencing facility recommends.
- **Add an internal primer** (e.g. 515F or 907R) so the middle of the gene is read twice.

---

## Exercise for students

1. Run `explore_settings(play, trim_qv = c(15, 20, 25))`. Which value gives the highest `Species_Possible`? Is it the one with the highest `Passed`?
2. Run `explore_settings(play, min_single_read = c(500, 600, 700, 800))`. At which value does `Passed` stop increasing?
3. Choose your settings and write them into `SETTINGS`. Run the full pipeline **once**.
4. **Only now** look at the species names. Do not go back and change numbers because you dislike a name. If a name looks wrong, check the chromatogram and the `Note` column instead.

---

### References

- Janda JM, Abbott SL (2007). *J Clin Microbiol* 45:2761–2764. Species ≥ 99 % (ideal 99.5 %); results within 0.5 % need extra tests; 500–525 bp minimum, 1,300–1,500 bp ideal.
- CLSI (2018). *MM18*, 2nd ed. Species ≥ 99 % with ≥ 0.8 % separation; genus ≥ 97 %. Applied as in Locher et al. (2022), *Microbiol Spectr*.
- Kim M, Oh HS, Park SC, Chun J (2014). *Int J Syst Evol Microbiol* 64:346–351. Species boundary 98.65 %.
- Yarza P et al. (2014). *Nat Rev Microbiol* 12:635–645. Median boundaries: species 98.7 %, genus 94.5 %, family 86.5 %, order 82.0 %, class 78.5 %, phylum 75.0 %.
- NCBI BLAST developer guidelines: <https://blast.ncbi.nlm.nih.gov/doc/blast-help/developerinfo.html>
