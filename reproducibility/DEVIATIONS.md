# Deviations log

Everything that had to differ from the published repository
(`pachterlab/kallisto_paper_analysis` @ `3affd97`, byte-identical to Supplementary Code MOESM11).

## A. As-published audit (no changes)

Command per directory, as in `run_all.sh`: `snakemake -p -j 40 --dryrun`.
Logs: `logs/audit_<snakemake>_<dir>.log`. Run on an untouched copy (`audit/`).

| Directory | snakemake 3.4.2 (2015) | snakemake 9.27.2 (current) | First error |
|---|---|---|---|
| top level | fail | fail | `Missing input files for rule merge_anno_ercc: /home/hjp/kallisto_paper_analysis/index/ERCC.fa, …/annotation/Homo_sapiens.GRCh38.80.fa` |
| seqc | fail | fail | `Missing input files for rule hisat_bootstrap: /home/hjp/…/index/hisat_GRCh38_80/GRCh38_80.1.bt2, …_splicesites.txt` |
| simulations | "Nothing to be done." | "Nothing to be done." | vacuous: see below |
| pseudobam | fail | fail | `Missing input files for rule text_mapping: results/NA12716_7_rsem.bam` |
| shredding | fail | fail | `Missing input files for rule kallisto_quant: ../simulations/NA12716_7/rsem/sim/30000000/1_{1,2}.fq.gz` |
| personalized_simulation | "Nothing to be done." | "Nothing to be done." | vacuous: see below |
| speed_k | "Nothing to be done." | fail | 9.x: `TabError … inconsistent use of tabs and spaces` |
| bias_and_error | fail | fail | `Missing input files for rule kal_idx: /home/hjp/…/software/kallisto-0.42.3/kallisto` |

**Verdict:** 0 of 8 directories would compute anything as published. The three that exit 0 do so only
because their final HTML report is committed to the repo and the report rule has no (uncommented /
missing) data inputs, so snakemake considers the target up to date. `run_all.sh` itself is committed
with `--dryrun`, so it never executes anything.

## B. Patches applied on branch `repro` of `work/`

(one commit per entry on branch `repro`)

| # | File | Problem | Fix | Kind | Commit |
|---|---|---|---|---|---|
| P1 | `config.py` | `BASE_PATH` hard-coded to `/home/hjp/kallisto_paper_analysis`; `N_THREADS = 40` | derived from the location of `config.py` (top of snakemake's include stack), so no path needs editing; 20 threads (paper Fig 2b says 20 cores) | wiring (documented by README) | `1a1cb03` |
| P2 | `Snakefile` | `emsar_ercc_index_100/101` are `run:` blocks containing only a string expression, so they execute nothing; they also reference undefined `ANNO_PREF` | `run:` -> `shell:`, `ANNO_PREF` -> `ANNO_PREFIX` | bug | see `git log` |
| P3 | `Snakefile` | `get_geuvadis` also creates the `personalized_simulation` symlink (with a wrong relative target), colliding with `make_symlinks` | drop the duplicate `ln -s` | bug | `60de2af` |
| P4 | `Snakefile` | `get_genome`/`get_anno` `cd` into directories that do not exist; `get_anno` needs the genome but does not declare it | `mkdir -p`; add input | bug | `60de2af` |
| P5 | `Snakefile` | `get_personal`: host `lmcb.math.berkeley.edu` is dead; rule `cd`s to a non-existent path; declares `NA12716_7.hap` but fetches `NA12716.hap` | paths/outputs fixed. **URL remains unresolved, see D1** | bug + dead link | `60de2af` |
| P6 | `Snakefile` | `index/ERCC.fa` is required but no rule creates it and it is not in the repo | added `get_ercc` (Thermo `ERCC92.zip`, linearised because `ercc_gtf` assumes one sequence line per record) | **missing content, reconstructed** | see `git log` |
| P7 | `Snakefile` | download rules declare relative outputs, consumers use absolute `config.py` paths, so no rule matches | use config variables in both places | bug | see `git log` |
| S1 | `simulations/Snakefile` | `emsar_index` is a no-op `run:` string | `run:` -> `shell:` | bug | `b1df220` |
| S2 | `simulations/Snakefile` | every data input of `sim_report` is commented out, so the pipeline computes nothing | inputs restored; slow tools limited to `REPRO_SLOW_SIMS` (default 3) | wiring + **staging choice of this rerun** | `b1df220` |
| S3 | `simulations/analysis/R/NA12716_7_rsem.Rmd` | `oracle_mfl` used but never defined; `../img` does not exist; `1:20` hard-coded | define `oracle_mfl <- lapply(all_oracle, get_oracle_mean_fl)`; create dir; parametrise | bug | `5567aa3` |
| S4 | `simulations/Snakefile`, `bias_and_error/Snakefile` | commit `9d689f1` ("update to latest submission", 2016-02-09) prepended the tool binary to rule inputs without shifting `{input[N]}`: kallisto, Sailfish and HISAT rules pass the binary as read 1 and read 1 as read 2; `SAILFISH` is a command string, not a file, so its rules can never be scheduled | binary removed from those input lists (restores the indices of the previous commit) | bug introduced in the final commit | see `git log` |
| S5 | `simulations/Snakefile` | `rsem_simulate` runs `gzip -f <dir>/<n>*.fq`; `1*` also matches simulations 10-19 and `2*` matches 20, so parallel jobs compress and delete each other's FASTQ while still being written (observed here: two `gzip` on the same file, `No such file` failures) | glob -> `<n>_*.fq` | bug (race) | see `git log` |
| B1 | `pseudobam/Snakefile` | same `{input[N]}` shift as S4 in both kallisto rules | use `{input[1]} {input[2]}` | bug | `fa434fd` |
| K1 | `speed_k/benchmarks/jsonprint.py` | script called by the Snakefile is not in the repo | minimal replacement written | **missing content, reconstructed** | `37dbcb8` |
| Q1 | `seqc/Snakefile`, `seqc/R/get_samp_a_reconstructed.py` | `bgi_samples` runs `R/get_samp_a.R`, which sources `R/seqc_helpers.R` (not in repo) | replacement script with the same selection rule (SRP025982, `ILM_BGI_A_[1-4]_`), run table from ENA | **missing content, reconstructed** | `0360278` |
| Q2 | `seqc/Snakefile` | `fastq_dump` rule has no `input`, so `-O {input}` is empty and `gzip {output}` targets names that do not exist | write to `data/<id>` and gzip the dumps | bug | `0360278` |
| Q3 | `seqc/Snakefile` | `rsem_bootstrap` uses undefined `RSEM_REF` | -> `ANNO_RSEM` | bug | `5e5a700` |
| E1 | `Snakefile`, `simulations/Snakefile` | `emsar-build` segfaults on the full transcriptome with more than one thread: `update_rshbucket()` reallocs a global table from worker threads without the lock (backtrace: `analysis/emsar_gdb.log`). Timing-dependent; it failed in 5 of 6 attempts here (shipped and locally compiled binaries) | `-p 4` / `-p {threads}` -> `-p 1` for the index build only | third-party tool bug; **thread count changed**, no algorithmic parameter | `3c43f08` |
| Q4 | `seqc/R/get_qpcr.R` | script called by rule `get_pcr` is not in the repo; nothing else says how the qPCR tables were prepared | `R/get_qpcr_reconstructed.R`: reads GEO GSE56457 `SEQC_qPCR_GEOSub.txt.gz`; isoform table = assays naming exactly one transcript (6,271 assays, Cq of sample A); gene table = minus mean Cq per Ensembl gene (18,690 genes). The definition was chosen among a few candidates (Cq < 35 filter or not; duplicates kept or averaged; multi-transcript assays expanded or dropped) by which one came closest to the paper's kallisto values, so kallisto's agreement is partly by construction; the other methods are the independent check | **missing content, reconstructed** | `b220186` |
| Q5 | `seqc/R/gene_pcr_analysis.R`, `seqc/R/bootstrap.Rmd` | biomaRt query against `sep2015.archive.ensembl.org` (Ensembl 82): host now redirects to a help page; in addition biomaRt 2.36.1 (the version available for R 3.4.1) fails on every archive host because it first fetches a page that no longer exists | the same three attributes downloaded once with curl from the Ensembl 80 BioMart (`may2015.archive.ensembl.org`, the release of the annotation; 214,285 rows; copy in `analysis/data/ensembl80_t2g.tsv`) and read with `read.delim`. Release 80 instead of 82: transcript-to-gene assignments could differ for a few transcripts | external service gone; data source changed | `0b0b7a4` |
| S6 | `simulations/analysis/R/NA12716_7_rsem.Rmd` | same dead biomaRt host as Q5 (used for the paralog analysis, Supp Figs 3-4) | reads the same Ensembl 80 download (`seqc/data/ensembl80_t2g.tsv`) | external service gone; data source changed | `f563c3d` |

### Run-mode deviations (no file changes)

- Tool binaries are expected under `software/` next to `config.py` (`SOFTWARE_PRE`). In the rerun this was
  an untracked symlink to a directory outside the clone; it is not part of the branch.
- `--allowed-rules` is used in `simulations/` to exclude `rsem_align`/`rsem`: as published, the pipeline
  re-derives the RSEM parameters from ERR188140 and would overwrite the committed
  `NA12716_7/rsem/out.isoforms.results` and `out.model`. The rerun simulates from the **committed**
  parameters (regeneration is compared separately).
- `-R sim_report` (and equivalents elsewhere) is needed because the final HTML reports are committed, so
  snakemake otherwise reports "Nothing to be done".
- Sub-targets are requested explicitly where `rule all` asks for more than the paper uses (e.g. `seqc`
  `rule all` downloads all 80 "deepest A" runs, 100 GB, of which 16 are used).
- kallisto/HDF5 builds in `shredding` need `CMAKE_PREFIX_PATH`, `CXXFLAGS="-include limits"` set in the
  environment (gcc 13).
- `seqc/R/bootstrap_accuracy.R` (Supp Fig 6) is not called by any rule. It was run by hand from a copy
  (`analysis/bootstrap_accuracy/bootstrap_accuracy_run.R`) that differs in two lines: `mc.cores` 40 -> 6
  and an absolute input path. Its last two plotting calls reference a column (`error`) the script never
  creates; the saved `all_errors.rds` is what is compared.
- `speed_k` was run with `-j 2` while other pipelines were using the machine, so its timings carry
  load noise and are not comparable in absolute terms.
- The slow tools were run through driver scripts (`analysis/drivers/`) that call `snakemake` on
  explicit sub-targets with reduced parallelism (the machine has 24 cores and is shared), and that
  truncate large intermediate FASTQ/BAM files to zero bytes (keeping mtime) once their consumers finish.
- `seqc/R/bootstrap.Rmd` saves figures to `../img/`, a directory that is neither in the repo nor created by
  any rule; the first render failed with `could not open file '../img/rainbow.png'`. `mkdir seqc/img` by hand.
- `pseudobam` real-data comparison: rerun by hand with `LC_ALL=C` for the `sort -n` step (outside snakemake,
  from the tables the pipeline produced), because in the default `en_US.UTF-8` locale the two tables are
  ordered differently and `sens_real.py` silently compares different reads. No file changed. `sens.py` /
  `sens_real.py` are Python 2 and were run with Python 2.7.
- `seqc/R/analysis.R` (Supp Table 1) was run by hand from a copy without its line 59
  (`all_qpcr %>% arrange(spearman) %>% print(n = nrow(.))`), which errors under R 3.4.1 / dplyr 0.7.6
  (`invalid 'na.print' specification`) before the result file is written. Copy: `analysis/seqc_analysis_noprint.R`.
- SEQC replicate 1 was quantified with EMSAR in a later snakemake call than the other tools, because the
  single-threaded EMSAR index was not ready when that replicate started.
- The kallisto 0.42.4 cross-check (`analysis/drivers/run_k424.sh`) calls the binary directly with the
  command lines of rules `kallisto_index` / `kallisto_rsem_sim`, writing to `analysis/k424/`.

## D. Unrecoverable inputs

| # | Input | Needed by | Status |
|---|---|---|---|
| D1 | `http://lmcb.math.berkeley.edu/kallisto/NA12716.fa` (personalized diploid transcriptome) | `personalized_simulation` (allele-specific Spearman 0.833 / 0.848 / 0.830 / 0.706) | Host dead. `bio.math.berkeley.edu` only redirects to the department home page. No Wayback Machine capture. No script to regenerate it is in the repo. `NA12716.hap` is committed in the repo, the FASTA is not. |
| D2 | `http://lmcb.math.berkeley.edu/eXpress/simdata/` (eXpress-paper simulated reads, `hg19-ucsc_transcripts.fa.gz`, `transcripts.in`) | `bias_and_error` (Supplementary Table 3) | Host dead. `pachterlab.github.io/eXpress/simdata/` is a meta-refresh to the dead host. Wayback has only the directory listing page (2014), not the files. |

## C. Environment deviations

| Component | Paper / repo says | Used here | Note |
|---|---|---|---|
| snakemake | unspecified | **3.4.1** for all computing runs (audit dry-runs were done with 3.4.2 and 9.27.2) | the Rmd and `speed_k` read benchmark files as JSON (`wall_clock_times`); snakemake >= 3.4.2 writes TSV instead, so the pipeline only works with snakemake <= 3.4.1. Found the hard way: the first kallisto run (under 3.4.2) produced TSV benchmarks and was repeated. Current 9.27.2 also fails on `speed_k` (tab/space `TabError`). |
| rhdf5 (R) | 2.12.0 recorded | 2.22.0 | bioconda's `rhdf5 2.24.0` build for R 3.4.1 is broken (calls `on.exit(after=)`, R >= 3.5 only: every dataset read fails silently and sleuth returns 0 rows); found when the first `shredding` report render failed. `r-codetools` also had to be added (knitr cache). |
| pandoc | unspecified | 1.19.2 | rmarkdown 1.10 passes `--smart`, removed in pandoc 2; with a current pandoc every report fails at the last step |
| bare `kallisto` on PATH | unspecified (`seqc`, `simulations` bootstrap rule, `personalized_simulation`) | wrapper `bin/kallisto` -> 0.42.3 | version used for these rules in the paper is not recoverable from the repo |
| kallisto | `config.py`: 0.42.3; Supp. Software: 0.42.4; `versions/` (deleted May-2015 dir): 0.42.1 | 0.42.3 release binary (primary); 0.42.4 built from MOESM10 | MOESM10 source does not compile with gcc 13 unmodified (`std::numeric_limits` without `<limits>`); built with `-include limits`, no source edits. Release and supplement builds give identical output on the bundled test data. |
| bowtie2 | 2.2.5 (deleted `versions/` dir) | 2.2.5 | |
| TopHat2 | 2.0.14 (deleted `versions/` dir) | 2.0.14 | |
| eXpress | 1.5.1 (deleted `versions/` dir) | 1.5.1 | |
| Sailfish | 0.6.3 (`config.py`) | 0.6.3 release binary | |
| HISAT | 0.1.6-beta (`config.py`) | 0.1.6-beta release binary | |
| RSEM | not recorded (`rsem_version.txt` was empty) | 1.2.21 | guess: release current in spring 2015 |
| Cufflinks | not recorded | 2.2.1 | guess |
| samtools | not recorded | 1.2 | inferred: rules pipe HISAT **SAM** into `samtools sort - <prefix>`. 0.1.19 rejects SAM there (tested: `invalid BAM binary header`), >= 1.3 dropped the `<prefix>` syntax, so only 1.0-1.2 can run the rule as written |
| EMSAR | path only, no version | `parklab/emsar` @ `218d1ea` (v2.0.1) compiled here with gcc 13 | the binaries shipped in that repo **segfault** in `emsar-build` on the full GRCh38.80 transcriptome (fine on a 3,000-transcript subset); the same source compiled locally gets past that point. Paper-era version unknown (v2.0.0 was released 2015-05-18). |
| gffread | not recorded | the one bundled with Cufflinks 2.2.1 | |
| seqtk / sra-tools | not recorded | 1.5-r133 / 3.4.1 | modern; `seqtk sample` RNG may differ, see report |
| R | 3.2.3, dplyr 0.4.3, ggplot2 2.0.0, rhdf5 2.12.0 | R 3.4.1, dplyr 0.7.6, ggplot2 3.1.0, rhdf5 2.24.0 | R 3.2.x / dplyr 0.4.3 are no longer installable from conda channels (dependency `icu 54` gone). Oldest stack that solved. |
| sleuth | v0.27.3 | v0.27.3 (GitHub tag) | |
| mamabear | README: v0.1; committed HTML session info: 0.0.1 | v0.1 (GitHub tag) | repo-internal inconsistency |
