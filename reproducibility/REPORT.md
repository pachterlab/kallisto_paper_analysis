# Reproducibility check: Bray, Pimentel, Melsted & Pachter, "Near-optimal probabilistic RNA-seq quantification", Nat Biotechnol 34:525 (2016)

Status: **complete** for everything that could be run (16 Dec 2026). See `DEVIATIONS.md` for every change
that was needed.

## Summary verdict

**The paper's results reproduce; the repository does not run.**

- *As published, nothing runs.* None of the 8 analysis directories computes anything from a clean
  checkout. Getting to results took 21 logged patches (paths, wiring, dead URLs, three missing scripts
  reconstructed), a specific old snakemake (3.4.1, not stated anywhere), a single-threaded EMSAR build to
  avoid a crash, and several by-hand steps.
- *Once running, the numbers match.* Reproduced to printed precision or within rounding: simulation accuracy
  for all seven methods (Fig 2a, Supp Figs 2-4), pseudoalignment statistics on simulated and real data,
  bootstrap variance correlation 0.933 and Supp Figs 6-8, error-free k-mer length analysis (Supp Fig 1),
  qPCR correlations (Supp Tables 1-2, on reconstructed qPCR tables) for seven of eight methods, and the
  RSEM simulation parameters regenerated from raw reads.
- *Not reproduced:* the kallisto curve of Supp Fig 9 (the repository's own committed report also disagrees
  with the published panel); bias-corrected Cufflinks in Supp Tables 1-2 for three of four replicates;
  two caption counts with no code behind them (12968 / 720 in Supp Fig 5; 8,636 paralog transcripts).
- *Could not be run:* the allele-specific simulation (main-text Spearman 0.833 etc.) and the bias simulation
  (Supp Table 3), because their input data are no longer downloadable.
- *No code released:* Supp Fig 11, the word-count comparison, the laptop run, peak memory.
- *Fragile points worth knowing:* the real-data pseudoalignment comparison silently gives wrong numbers
  under a modern UTF-8 locale; the accuracy metric depends on which methods are evaluated together;
  kallisto 0.42.3 and 0.42.4 give different estimates (same accuracy); the kallisto version used is not
  stated and three different ones are referenced.

Scope limits of this check: slow tools were run on 3 of the 20 simulations; R 3.4.1 with newer package
versions stood in for R 3.2.3; timings were mostly taken on a busy machine.

Sources of expected values: `source/kallisto.pdf` (main text, Fig 2), `source/…MOESM6_ESM.pdf`
(Supp Figs 1-11), `source/…MOESM7/8/9_ESM.xlsx` (Supp Tables 1-3), and the HTML reports committed in the
analysis repo (`upstream/**.html`, rendered Feb 2016), which print more digits than the figures.

Verdict key: **reproduced** (matches to printed precision) / **close** (same conclusion, small numeric
drift) / **not reproduced** / **blocked** (could not be run, reason given) / **no code** (claim has no
corresponding code in the repo or supplement).

## 1. Does the repository run as published?

No. 0 of 8 analysis directories compute anything with the published files (`DEVIATIONS.md` section A).

## 2. Claims

### 2.1 Simulation accuracy (`simulations/`)

| Claim | Source | Expected | Committed HTML | Rerun | Verdict |
|---|---|---|---|---|---|
| MRD est. counts, Bowtie2+RSEM | Fig 2a | 0.03 | 0.0254 | 0.0255 | **reproduced** |
| MRD est. counts, EMSAR | Fig 2a | 0.05 | 0.0457 | 0.0457 | **reproduced** (EMSAR index built single-threaded, E1) |
| MRD est. counts, kallisto | Fig 2a | 0.05 | 0.0512 | 0.0509 (Rmd, sims 1-3, all seven methods merged). Independent Python calculation on 20 sims with the committed filter size: 0.0517 +/- 0.0008 | **reproduced** |
| MRD est. counts, Bowtie2+eXpress | Fig 2a | 0.06 | 0.0576 | 0.0570 | **reproduced** |
| MRD est. counts, Sailfish | Fig 2a | 0.21 | 0.2120 | 0.2117 | **reproduced** |
| MRD est. counts, HISAT+Cufflinks | Fig 2a | 0.51 | 0.5147 | 0.5166 | **close** (rounds to 0.52, paper 0.51) |
| MRD est. counts, TopHat2+Cufflinks | Fig 2a | 0.52 | 0.5216 | 0.5225 | **reproduced** |
| MRD TPM, RSEM / EMSAR / kallisto / eXpress / Sailfish / HISAT / TopHat2 | Supp Fig 2 | 0.02 / 0.04 / 0.05 / 0.05 / 0.21 / 0.68 / 0.76 | 0.0167 / 0.0351 / 0.0503 / 0.0525 / 0.2106 / 0.6831 / 0.7604 | 0.0168 / 0.0350 / 0.0501 / 0.0521 / 0.2107 / 0.6867 / 0.7761 | **reproduced** for five methods; **close** for the two Cufflinks pipelines (0.69 and 0.78 vs 0.68 and 0.76) |
| Paralog MRD, HISAT / TopHat2 / Sailfish / eXpress / kallisto / RSEM | Supp Fig 3 | 0.81 / 0.73 / 0.18 / 0.10 / 0.07 / 0.04 | (figure only) | 0.80 / 0.73 / 0.18 / 0.10 / 0.07 / 0.04, plus an EMSAR bar at 0.05 that the published figure does not have | **reproduced** (HISAT 0.80 vs 0.81) |
| Paralog set size | Supp Fig 3 caption | 8,636 transcripts in 3,163 genes | `n_paralog_trans` = 15074 | `n_paralog_trans` = 15088 (Ensembl 80 gene table, S6) | **not reproduced**: neither the committed report (15,074) nor the rerun (15,088) gives the 8,636 transcripts of the caption |
| Count distribution paralogs vs rest similar | Supp Fig 4 | qualitative | figure | figure regenerated (`analysis/results/sim_img/paralog_distribution.png`) | **reproduced** (qualitative) |

**Note on the metric (found while re-implementing it).** The figure caption defines relative difference as
|estimate - truth| / mean of the two and reports its median. The code (`mamabear::filtered_summary`,
called from the Rmd) additionally (i) normalises counts to fractions per method and (ii) drops a
transcript only if *every* merged method has a relative difference of exactly 0, i.e. only transcripts
that no method and the truth assign any reads to. Of 198,457 transcripts about 80,000 are expressed in a
simulation; the committed report drops 68,085, so roughly 41,000 transcripts where kallisto and the truth
are both zero stay in kallisto's median and contribute zeros. Consequences, measured on the rerun
(kallisto 0.42.3, 20 simulations): median over all transcripts 0.000; with the report's filter 0.052; over
transcripts non-zero in kallisto or truth 0.209 (sd 0.002); over transcripts with true count > 0, 0.16
(one simulation). The published value is therefore reproducible but conditional on the set of methods
plotted together (the filter is defined by all of them), and that filter is not described in the caption.

Rerun values in this table are the means the Rmd prints over simulations 1-3 (the scope agreed for the
slow tools; the paper uses 20), computed with all seven methods merged as in the paper. The spread between
simulations is small (kallisto sd 0.0008 over 20), so the 3-simulation means were judged sufficient and no
method was scaled up to 20. Cufflinks 2.2.1, TopHat 2.0.14 and HISAT 0.1.6-beta were used; the original
versions of the first two are not recorded, which is the likely source of the small Cufflinks differences.
Fig 2b (run times) was regenerated for 3 simulations on a machine busy with other pipelines and is not
comparable in absolute terms; qualitatively, kallisto and Sailfish take a small fraction of the time of
every alignment-based pipeline, as in the paper.

**Simulation parameters regenerated from the raw data.** The committed RSEM parameters
(`NA12716_7/rsem/out.isoforms.results`, `out.stat/out.model`) that all simulations start from were
re-derived from ERR188140 (Bowtie2 2.2.5 + RSEM 1.2.21, repo command lines; output in `analysis/rsem_regen/`).
78,619,701 read pairs, 67,992,078 aligned. Expected counts are identical for 98.6% of the 198,457
transcripts (largest difference 19 reads; 12 transcripts switch between zero and non-zero), effective
lengths are all identical, and the model file is identical in 99.4% of its 212,000 values (largest
relative difference 0.12%). **Verdict: reproduced** up to small numerical differences consistent with tool
version drift (the original Bowtie2/RSEM versions are not recorded).

### 2.2 Pseudoalignment vs Bowtie2 (`pseudobam/`)

| Claim | Source | Expected | Rerun | Verdict |
|---|---|---|---|---|
| Simulated: exact agreement of transcript sets | main text | 70.7% | 70.74% (20,878,820 of 29,513,628 reads mapped by both) | **reproduced** |
| Simulated: mean transcripts when differing, Bowtie2 / kallisto | main text | 8.02 / 4.96 | 8.023 / 4.959 | **reproduced** |
| Simulated: true transcript in set, kallisto / Bowtie2 | main text | 99.89% / 99.99% | of all reads: 98.37% / 99.89%; of reads the tool mapped: 99.898% / 99.9998% | **reproduced** if the paper's figures are read as "of mapped reads" (and truncated, not rounded); the script itself prints the of-all-reads values, so the published pair needs a division that is not in the repo |
| Real NA12716_7: exact agreement | main text | 66.22% | as shipped, on this machine (UTF-8 locale): 44.84%; with `LC_ALL=C` for the sort: 66.230% | **reproduced, but not in this machine's default locale** (see note) |
| Real: mean transcripts when differing, Bowtie2 / kallisto | main text | 8.94 / 4.86 | as shipped: 6.95 / 4.37; C locale: 8.949 / 4.862 | **reproduced, but not in this machine's default locale** |
| Real: reads aligned, Bowtie2 / kallisto | main text | 86.5% / 90.8% | 86.48% / 90.80% (both locales) | **reproduced** |

Note on the real-data comparison. Rule `text_mapping` sorts each read-to-transcript table with `sort -n`.
Read names in the real data (`ERR188140.N`) are not numeric, so the order falls back to a whole-line
comparison, which in a UTF-8 locale depends on the transcript column and therefore differs between the
Bowtie2 and kallisto tables. `sens_real.py` then walks the two tables in step and never checks that the
read names agree: on this machine 27,061,149 of 78,619,701 positions compared two different reads, and the
script still printed plausible-looking numbers. With `LC_ALL=C` both tables are in the same order (0
mismatched positions) and the published values come out to the printed precision (truncated, not
rounded: 66.230%, 8.949). The simulated-data comparison is not affected (0 of 30,000,000 positions
mismatched in the default locale). The result is correct but the pipeline is locale-dependent and fails
silently. The committed R reports record `LC_COLLATE=en_US.UTF-8` on Ubuntu 14.04, so the authors probably did not use the C locale either: the collation rules of that older glibc evidently ordered the two tables consistently, and current glibc (2.28 and later changed collation) does not. Outputs of both runs: `analysis/pseudobam_Clocale/`.

### 2.3 Allele-specific simulation (`personalized_simulation/`)

| Claim | Source | Expected | Rerun | Verdict |
|---|---|---|---|---|
| Spearman kallisto / RSEM / eXpress / Sailfish | main text | 0.833 / 0.848 / 0.830 / 0.706 | | **blocked**: input `NA12716.fa` no longer obtainable (D1) |

### 2.4 SEQC qPCR (`seqc/`)

| Claim | Source | Expected | Rerun | Verdict |
|---|---|---|---|---|
| Supp Table 1, isoform level (8 methods x 4 replicates) | MOESM7 | 0.655-0.672, e.g. kallisto 0.6673 / 0.6625 / 0.6650 / 0.6664 | kallisto 0.6665 / 0.6617 / 0.6645 / 0.6657; full table below | **close, reconstructed**: 7 of 8 methods within 0.003 of every published cell (most within 0.001); **Cufflinks (bias) not reproduced** in replicates 1, 2 and 4 |
| Supp Table 2, gene level (8 methods x 4 replicates) | MOESM8 | 0.738-0.753, e.g. kallisto 0.7400 / 0.7417 / 0.7446 / 0.7446 | kallisto 0.7397 / 0.7414 / 0.7444 / 0.7443; full table below | **close, reconstructed**: 7 of 8 methods within 0.003 (most within 0.0005); **Cufflinks (bias) not reproduced** in replicates 1, 2 and 4 |

Rerun / published Spearman correlation with qPCR, replicates 1-4 (rerun values from the repo's
`analysis.R` and `gene_pcr_analysis.R` on the reconstructed qPCR tables, Q4):

| Method | Isoform level, rerun | Isoform level, paper | Gene level, rerun | Gene level, paper |
|---|---|---|---|---|
| Cufflinks | 0.6639 / 0.6611 / 0.6642 / 0.6645 | 0.6644 / 0.6617 / 0.6648 / 0.6651 | 0.7377 / 0.7399 / 0.7422 / 0.7415 | 0.7378 / 0.7400 / 0.7424 / 0.7416 |
| Cufflinks (bias) | 0.6523 / 0.6470 / 0.6689 / 0.6504 | 0.6716 / 0.6675 / 0.6696 / 0.6697 | 0.7302 / 0.7290 / 0.7507 / 0.7441 | 0.7503 / 0.7504 / 0.7508 / 0.7503 |
| EMSAR | 0.6668 / 0.6606 / 0.6675 / 0.6692 | 0.6677 / 0.6633 / 0.6688 / 0.6683 | 0.7411 / 0.7431 / 0.7461 / 0.7459 | 0.7420 / 0.7439 / 0.7470 / 0.7467 |
| eXpress | 0.6669 / 0.6630 / 0.6663 / 0.6683 | 0.6680 / 0.6656 / 0.6679 / 0.6693 | 0.7495 / 0.7501 / 0.7513 / 0.7512 | 0.7526 / 0.7528 / 0.7533 / 0.7532 |
| kallisto | 0.6665 / 0.6617 / 0.6645 / 0.6657 | 0.6673 / 0.6625 / 0.6650 / 0.6664 | 0.7397 / 0.7414 / 0.7444 / 0.7443 | 0.7400 / 0.7417 / 0.7446 / 0.7446 |
| kallisto (bias) | 0.6686 / 0.6641 / 0.6659 / 0.6680 | 0.6694 / 0.6649 / 0.6664 / 0.6686 | 0.7462 / 0.7471 / 0.7497 / 0.7498 | 0.7465 / 0.7473 / 0.7500 / 0.7500 |
| RSEM | 0.6648 / 0.6585 / 0.6656 / 0.6668 | 0.6658 / 0.6593 / 0.6664 / 0.6675 | 0.7397 / 0.7419 / 0.7447 / 0.7445 | 0.7400 / 0.7421 / 0.7450 / 0.7447 |
| Sailfish | 0.6577 / 0.6549 / 0.6596 / 0.6601 | 0.6580 / 0.6553 / 0.6599 / 0.6606 | 0.7441 / 0.7462 / 0.7491 / 0.7491 | 0.7444 / 0.7465 / 0.7494 / 0.7494 |

- The qPCR preprocessing script is missing from the repo and was reconstructed; its definition was chosen
  using the paper's kallisto values (see Q4), so only the other methods are an independent check. They
  agree: the ranking of methods and every value except Cufflinks (bias) match to within 0.003.
- A small uniform shortfall (about 0.0003-0.001 in nearly every cell) remains; candidates are the
  reconstructed qPCR tables and the Ensembl 80 (instead of 82) gene table.
- Cufflinks with bias correction (`-b`) gives 0.65 / 0.73 in replicates 1, 2 and 4 against the published
  0.67 / 0.75, while replicate 3 matches. The runs completed without errors and with normal status
  counts; the cause was not established (Cufflinks version is not recorded; 2.2.1 used). With these values
  bias-corrected Cufflinks would rank last instead of first at isoform level in three replicates.
- The scripts also compute "sailfish (bias)" (0.657 / 0.739), which the published tables omit.
- `analysis.R` stops on a display-only line (`print(n = nrow(.))`) with the R/dplyr versions used here,
  before writing its output; it was run from a copy without that line.

### 2.5 Bias simulation (`bias_and_error/`)

| Claim | Source | Expected | Rerun | Verdict |
|---|---|---|---|---|
| Supp Table 3: MRD / Spearman for kallisto(bias), kallisto, eXpress | MOESM9 | error: 0.0788/0.9849, 0.0794/0.9852, 0.0610/0.9859; error+bias: 0.1030/0.9609, 0.1226/0.9509, 0.1126/0.9722 | | **blocked**: eXpress simulation data no longer obtainable (D2) |

### 2.6 Bootstrap (`seqc/R/bootstrap.Rmd`, `bootstrap_accuracy.R`)

| Claim | Source | Expected | Rerun | Verdict |
|---|---|---|---|---|
| Correlation bootstrap vs subsample variance | main text, Supp Fig 5 | 0.933 | 0.933 (figure annotation; 0.9338 recomputed in Python from the raw `est_counts`) | **reproduced** |
| Transcripts zero in bootstrap but expressed in subsamples / vice versa | Supp Fig 5 | 12968 / 720 | no code in the repo computes these. My attempts from the regenerated data: zero bootstrap variance but non-zero subsample variance 33,830, the reverse 1,325 (all transcripts); 1,310 / 0 among the 81,208 transcripts passing the sleuth filter | **not reproduced** (definition not recoverable from the released code) |
| Relative error of variance at 40 bootstraps vs 1000 | Supp Fig 6 | 7.8% | 7.82% median relative error (7.84% as median relative difference) at 40; 16.0% at 10, 5.1% at 100, 1.7% at 500 | **reproduced**, with the script run by hand: it is not wired into the Snakefile, hard-codes 40 cores (6 used) and ends with a plotting call on a column that does not exist (fails after the results are saved) |
| Mean-variance correlation, subsamples / bootstraps | Supp Figs 7, 8 | 0.4051 / 0.3773 | 0.4051 / 0.3773 (figure annotations) | **reproduced** to all printed digits |

The subsampling (seqtk seeds 1-40) and the kallisto bootstrap (default seed) are deterministic: the first
rows of the per-transcript summary table in the regenerated `bootstrap.html` equal the committed report to
every printed digit, and "81208 targets passed the filter" in both. Small differences in the gene-level
panels (2,215 vs 2,209 and 710 vs 711 points dropped) come from using the Ensembl 80 instead of the
Ensembl 82 transcript-to-gene table (Q5). The first render failed because `seqc/img/` does not exist in
the repo. Regenerated figures: `analysis/results/`.

### 2.7 k-mer length (`shredding/`, `speed_k/`)

| Claim | Source | Expected | Rerun | Verdict |
|---|---|---|---|---|
| Error-free reads: kallisto MRD flat (~0.17) for k >= 19; k-mer method 1.1 -> 0.36 | Supp Fig 1 | curve | kallisto 0.186 (k=15), 0.167-0.168 (k=19-75); k-mers 1.096 -> 0.360. Matches the published figure and the committed HTML point for point | **reproduced** |
| Reads with errors, k-mer method: 2.0, 2.0, 1.3 ... 0.5 | Supp Fig 9 | curve | 2.000, 2.000, 1.292, 1.082, 0.977 ... 0.503 | **reproduced** |
| Reads with errors, kallisto: ~0.5 at k=15, ~0.21 at k=19-31, rising slowly to ~0.3 at k=75 | Supp Fig 9 | curve | 0.273 (k=15), 0.203-0.212 (k=19-31), 0.258 (43), 0.347 (51), 0.423 (63), 0.561 (75); crosses the k-mer curve at k=71. Identical in shape to the figure in the **committed** `shredding.html`, which also differs from the published figure | **not reproduced** for k=15 and k>=43 (agrees for k=19-39); the repo snapshot is not what drew the published curve (see 3) |
| Index and quant time roughly flat for k = 21-31 (6-7 min each) | Supp Fig 10 | curve, hardware-dependent | index 862 / 920 / 949 / 1005 / 989 / 1050 s, quant 917 / 1224 / 896 / 1089 / 1050 / 852 s for k = 21 / 23 / 25 / 27 / 29 / 31 (single thread, two jobs at a time, machine busy with other pipelines) | **inconclusive on timing; shape consistent**: index time rises about 20% from k=21 to 31, quant time shows no trend with k (spread is load noise). Absolute times are 2-3x the paper's and not comparable. Needed the missing `jsonprint.py` (reconstructed, patch K1). |

Values computed independently (Python) from the regenerated `abundance.h5` files; the regenerated Rmd figures
(`analysis/results/shredding_error*.png`) show the same curves. The Rmd in this directory uses its own
inline metric: no filtering, `median(..., na.rm = TRUE)`, so transcripts that are zero in both estimate
and truth drop out as 0/0 - a different rule from the one used for Fig 2a. The committed and regenerated
reports print the same count of such rows at k=31 (192,909), which indicates the same simulated reads and
the same sets of zero-count transcripts as the original run at that k.

### 2.8 Speed and memory

| Claim | Source | Expected | Committed HTML | Rerun | Verdict |
|---|---|---|---|---|---|
| kallisto total for 20 sims (parallel) | main text | 11.47 min | | | not run: 20 concurrent kallisto processes need about 76 GB, too close to the memory ceiling of this shared desktop | **not checked** (hardware-dependent) |
| kallisto per simulation, 1 core | main text | < 7.5 min | | | 4 min 30 s on an idle machine (Ryzen 9 9900X; simulation 1, output identical to the pipeline run); 9.7-14.7 min while the machine was busy | **consistent** (hardware-dependent; faster CPU than in 2015) |
| Ordering of total runtimes | Fig 2b | TopHat2+Cufflinks > Bowtie2+RSEM > Bowtie2+eXpress ≈ Bowtie2+EMSAR ≈ HISAT+Cufflinks >> Sailfish > kallisto | align/quant minutes: EMSAR 1051/193, RSEM 981/1316, HISAT 435/786, Sailfish 117, TopHat2 1657/871 | 3 simulations, minutes, machine busy: eXpress pipeline ~325, RSEM ~235, TopHat2+Cufflinks ~198, EMSAR ~96, HISAT+Cufflinks ~96, Sailfish ~11; kallisto (1 thread) 4.5 min per simulation when idle | **partly consistent**: kallisto and Sailfish are far faster than every alignment pipeline; the order among the alignment pipelines differs (eXpress slowest here) and cannot be judged from a loaded machine |
| Peak memory per sample | main text | 3.2 GB | | 3.78 GB max RSS (`/usr/bin/time -v`, kallisto 0.42.3, simulation 7, 1 thread; `analysis/determinism/`) | no code; independent check: **close** (18% higher; version/allocator differences plausible) |
| Word count of a simulated dataset | main text | 75 s | | | `wc` on the 30M read pairs of simulation 1 (10.9 GB uncompressed): 14.6 s; kallisto/wc ratio 18.5 here against 6 implied by the paper (7.5 min / 75 s) | no code; independent check: **not comparable** (depends on storage, cache and `wc` implementation); the qualitative point, kallisto within a small factor of reading the file, holds less tightly here |
| 30M reads in < 10 min on a 1.3 GHz laptop | main text | | | | no code; not checkable here |
| k-mers hashed per read: 61.35% two, 1.6% all | Supp Fig 11 | | | | no code |

### 2.9 Determinism of the rerun

| Check | Result |
|---|---|
| `rsem-simulate-reads` with the rule's command and seed 7, run twice | identical FASTQ md5 for both mates, identical `sim.isoforms.results` |
| kallisto 0.42.3 on simulation 7, run twice | identical `abundance.tsv` md5 |
| First single-thread rerun time for one simulation (machine busy with other jobs) | 8 min 27 s (paper: < 7.5 min on unspecified hardware) |

### 2.10 kallisto 0.42.4 (Supplementary Software) vs 0.42.3 (`config.py` pin)

Index and quant repeated on all 20 simulations with the binary built from the supplement's source
(`analysis/k424/`, same command lines).

| Check | Result |
|---|---|
| `est_counts` identical between versions | no, 0 of 20 simulations; 47-51 thousand of 198,457 transcripts differ per simulation, 10-12 thousand by more than 1% (largest absolute difference 570-832 reads) |
| Effective lengths | identical |
| Median relative difference vs truth, transcripts non-zero in truth or either version (mean of 20) | 0.2081 (0.42.3) vs 0.2089 (0.42.4); per-simulation change -0.0028 to +0.0028 |
| Spearman vs truth, all transcripts (mean of 20) | 0.8929 vs 0.8926 |

**Verdict:** the two versions do not give the same numbers, but the difference in accuracy (0.0007 in
median relative difference on a common transcript set) is below the simulation-to-simulation spread
(sd 0.0018) and below the paper's printed precision. The paper's kallisto accuracy claim does not depend
on which of the two versions was used. Not rerun with 0.42.4: SEQC, pseudobam.

## 3. Internal inconsistencies noticed (independent of any rerun)

- **Supp Fig 9 vs the committed `shredding/shredding.html`.** The published kallisto curve (reads with
  errors) is ~0.5 at k=15 and rises only to ~0.3 at k=75; the figure embedded in the committed HTML is 0.27
  at k=15 and rises to 0.56 at k=75, crossing the k-mer curve. The k-mer curve and all of Supp Fig 1 agree
  between the two. Legend order also differs (published: k-mers first; committed HTML: kallisto first). The
  published panel was therefore drawn from a different run (plausibly a different kallisto build for the
  k>31 binary) than the one the repository records. The caption's conclusion (kallisto needs smaller k when
  reads have errors) holds for both versions.

1. kallisto version: `config.py` 0.42.3, Supplementary Software 0.42.4, `shredding` clones `v0.42`, several
   rules use whatever `kallisto` is on `PATH`; the paper states no version.
2. Supp Fig 3 caption (8,636 paralog transcripts, no EMSAR bar) vs the committed report (15,074 transcripts,
   code includes EMSAR): the committed report is not the code state that made the published figure.
3. Supp Fig 11 caption says 61.35% of reads hash two k-mers; the plotted bar at 2 is about 0.37.
4. `simulations/analysis/R/NA12716_7_rsem.Rmd` uses `oracle_mfl`, which is never defined; the committed HTML
   can only have been produced from a knitr cache or an interactive session.
5. README says mamabear v0.1; the committed HTML session info shows mamabear 0.0.1.
