# CATSLife Methylation Pipeline

Sequential Illumina EPIC preprocessing and epigenetic-age clock computation for
CATSLife DNA methylation data. Tissues: blood (PBMC + Buffy Coat) and Saliva,
plus Cell Line QC controls. Supports both **EPIC v1** (legacy) and **EPIC
v2.0** arrays via `ARRAY_VERSION` in `config.R`.

## Where things are

Code lives in this git checkout; data lives outside it, in two sibling trees that
`config.site.R` points at:

```
<delivery>/
├── catslife-methylation-pipeline/   this repo (code only)
├── data/                            raw inputs (read-only)
└── work/                            all generated output
    ├── derived/       analysis-ready data: person table, dyads, phenotype,
    │                  cell proportions, mAge_clocks{,_adjusted}.csv
    ├── intermediate/  regenerable stage 1-4 artifacts: *.RDat, adjusted betas,
    │                  rank_corr (safe to delete; rebuilt from raw + code)
    ├── results/       findings: tables/, sensitivity/, reports/(figures), QC report
    └── logs/          run logs + orchestrator checkpoints
```

`config.R` resolves every path through `METHYL_*` env vars set in `config.site.R`
(see `config.site.example.R`). The four output sub-trees default to
`METHYL_ANALYSIS_DIR` (one flat directory) and can each be pointed at its own
location: `METHYL_DERIVED_DIR`, `METHYL_INTERMEDIATE_DIR`, `METHYL_RESULTS_DIR`,
`METHYL_LOGS_DIR`. Run `source("config.R"); describe_paths()` to print the resolved
map and confirm where each stage will read and write.

| Artifact | Location |
|---|---|
| Per-sample clock matrices (`mAge_clocks{,_adjusted}.csv`) | `derived/` |
| Person table, dyads, phenotype, cell proportions | `derived/` |
| Normalized/adjusted betas + QC checkpoints (`*.RDat`, `B.adjusted.platebatches.txt`) | `intermediate/` |
| Descriptive / validity / reliability tables | `results/tables/` |
| Stage-6 sensitivity tables | `results/sensitivity/` |
| QC figures (PCA, violins, missingness) | `results/reports/` |
| Clock QC & validity report | `results/CATSLife_methylation_clocks_QC_report.md` |

## Pipeline stages

| # | Script | Does |
|---|--------|------|
| 1 | `1.methylation_minfi.R` | Read IDATs (minfi) -> detection-p QC (sample + probe missingness) -> `noob` background correction -> `mapToGenome` + drop SNP loci (applied as a probe filter on the noob output) -> `dasen` normalization (wateRmelon) -> betas / M-values + QC PDFs |
| 2 | `2.methylation_pca.R` | PCA on M-values (top most-variable CpGs by default; all CpGs via `METHYL_PCA_SUBSET=FALSE`), colored by tissue |
| 3 | `3.methylation_adjust.chunked.R` | Estimate cell-type proportions (EpiDISH for blood, BeadSorted/`estimateLC` for saliva) -> residualize betas on cell proportions -> residualize on plate batch. Chunked via `--part`/`--nparts` for parallel (e.g. SLURM array) runs |
| 4 | `4.methylation_merge.chunked.R` | Merge the per-chunk blood + saliva outputs -> `B.adjusted.platebatches.txt` |
| 5 | `run_stage5.R` (sources `stage5/`) | 15 epigenetic clocks via `dnaMethyAge` (a primary pass on stage 1's unadjusted betas, plus a second comparison pass on stage 4's adjusted betas), then descriptive stats and clock-vs-age validation |
| 6 | `run_stage6.R` (sources `stage6/`) | Sensitivity & validity checks on the stage 1-5 output: clock-vs-age validity recomputed one-per-person / one-per-family, DNAmTL identity, ID resolution + clock-NA propagation, an audit of the sample-label corrections against the phenotype file and the clock table with clock-age evidence for each relabel, and the 15 x 15 clock-by-clock correlation (values and age acceleration) with its robustness to method, one-per-person / one-per-family sampling and wave |

Stage 5 needs a person-level phenotype file (age, sex, family). Build it by
running `scripts/build/build_person_table.R` (merges the individual-admin `.sav` with
the sample list into the person table `CLEAN_ID_FILE`), then
`scripts/build/catslife_id_dyads.R` and `scripts/build/build_phenotype_file.R`, before
`run_stage5.R` (see below).

Stage 6 runs after stage 5 and reads only tables: its `mAge_clocks.csv`, the phenotype file and
the person table, never the betas. The checks are independent: if one fails (for example because
its input is missing), the others still run. `stage6/validity_clocks.R` writes tables to
`results/sensitivity/`; `stage6/sample_swaps_check.R` writes `results/reports/sample_swaps_check.csv`
(see "Sample-swap check" below).
`stage6/clock_intercorrelation.R` writes the 15 x 15 clock correlation matrices (clock values and
age acceleration, full sample) and their robustness tables to `results/sensitivity/`
(`clock_intercorrelation_*`), and heatmaps to `results/reports/clock_intercorrelation.pdf`.
It compares Pearson with Spearman, one sample per person and per family, and each wave with the
full sample; 95% CIs come from a bootstrap over families (`METHYL_INTERCOR_BOOT`, default 1000).

## The ID bridge (array IDs <-> person IDs)

Stages 1-4 key on the array id, a de-identified `random_id`; stage 5 keys on person and
family ids (`aid`/`pfamid`). `scripts/build/build_person_table.R` merges the admin file
with the sample list, so the person table carries `random_id`, and
`scripts/build/build_phenotype_file.R` joins the sample sheet on it. The sheet's
`_<wave>` suffix gives the `Wave`: one row **per sample**, with `Age` from the admin
`LabAge` (wave 2) or `LabAge1` (wave 1).

The phenotype build also

- keeps intentional duplicate pairs (`DUPS_FILE`) and groups them for a consistency check,
- applies sample-label corrections (`SAMPLE_SWAPS_FILE`, see below),
- excludes known-problem samples (`PROBLEM_HISTORY_FILE`),
- flags likely cross-wave longitudinal resamples (`IBD_FILE`) without dropping them, and
- writes a sex QC report comparing the admin, pedigree and sample-sheet sex
  (`results/reports/sex_qc.csv`).

## Environment

1. Confirm R version (expect 4.5.x):
   ```bash
   R --version
   ```
2. Install the CRAN + Bioconductor packages this QC + clock-measurement pipeline
   needs, pinned to the Bioconductor 3.22 release so versions match what it was
   built and tested against:
   ```r
   install.packages("BiocManager")
   BiocManager::install(version = "3.22", update = FALSE, ask = FALSE)

   BiocManager::install(c(
     "remotes", "optparse", "data.table", "tidyverse", "matrixStats",
     "corrplot", "haven", "readxl",
     "minfi", "wateRmelon", "EpiDISH", "ExperimentHub",
     "FlowSorted.Blood.EPIC", "BeadSorted.Saliva.EPIC",
     "IlluminaHumanMethylationEPICmanifest",
     "IlluminaHumanMethylationEPICanno.ilm10b4.hg19",
     "IlluminaHumanMethylationEPICv2manifest",
     "IlluminaHumanMethylationEPICv2anno.20a1.hg38",
     "impute", "RPMM"
   ), update = FALSE, ask = FALSE)
   ```
3. Install the two GitHub-only packages, pinned to the same commits this
   pipeline was tested against:
   ```r
   remotes::install_github("hhhh5/ewastools@bb1a67dfa737c9bf3166bd366df2979c6228c724", upgrade = "never")
   remotes::install_github("yiluyucheng/dnaMethyAge@0d40c9bb02c7d9a4d91ce01d150a9c0b12edf1f4", upgrade = "never")
   ```
4. Sanity-check the install:
   ```r
   for (p in c("minfi", "wateRmelon", "EpiDISH", "FlowSorted.Blood.EPIC",
               "BeadSorted.Saliva.EPIC", "ewastools", "dnaMethyAge")) {
     suppressMessages(library(p, character.only = TRUE)); cat("OK ", p, "\n")
   }
   ```


### Run

1. On a new delivery wave, run `Rscript scripts/build/inspect_2026_delivery.R` first.
   It prints the sample sheet / admin file / pedigree / QC-file structure
   (column names, row counts) and a crosswalk dry-run match rate, without
   loading any participant data wholesale, since exact filenames vary between
   waves.
2. `cp config.site.example.R config.site.R` and edit `config.site.R`.
   Set input root(s), the writable output root (`METHYL_ANALYSIS_DIR`), the
   IDAT directory + sample sheet, the pedigree file, the individual-admin
   file (`METHYL_ADMIN_FILE`), and the sample list (`METHYL_SAMPLE_LIST_FILE`,
   the `random_id`<->`nidaid` crosswalk).
3. Confirm the mapping resolves and inputs/outputs exist:
   ```r
   source("config.R"); describe_paths()
   validate_paths("stage1"); validate_paths("person_table")
   validate_paths("phenotype_bridge"); validate_paths("stage5")
   ```
4. Run in order:
   ```bash
   Rscript 1.methylation_minfi.R
   Rscript 2.methylation_pca.R
   Rscript 3.methylation_adjust.chunked.R --nparts 5 --part 1   # repeat for parts 1..5
   Rscript 4.methylation_merge.chunked.R

   # ID bridge: person table -> dyads -> phenotype
   Rscript scripts/build/build_person_table.R       # ADMIN_FILE + SAMPLE_LIST_FILE -> CLEAN_ID_FILE
   Rscript scripts/build/catslife_id_dyads.R
   Rscript scripts/build/build_phenotype_file.R
   Rscript run_stage5.R
   Rscript run_stage6.R                             # sensitivity & validity checks
   ```
   `build_phenotype_file.R` stops with an error if any non-control sample's
   `random_id` does not resolve to a person.

   For long or failure-prone runs, `run_stage5_pipeline.sh` (the ID bridge + stage 5)
   and `run_stage6_pipeline.sh` (stage 6) checkpoint each step to `.ckpt/` under `METHYL_LOGS_DIR` and skip
   completed ones on re-run, so a failure resumes where it stopped
   (`--status` / `--from <step>` / `--force`; `--help` for detached usage).
5. Set `METHYL_ARRAY_VERSION=v1` if the raw IDATs are legacy EPIC v1 arrays
   (the default is `v2`).

## Optional tools

- `scripts/build/inspect_2026_delivery.R` - read-only recon + crosswalk dry-run for a
  new delivery wave (run this first, see step 1 above).
- `scripts/build/crosscheck_genomestudio_betas.R` - compares our computed dasen betas
  against GenomeStudio's own `Methylation_Profile.txt` for a probe/sample
  spot-check. It is not part of the normal run.

## Extracts for collaborators

The scripts in `scripts/extract/` are not part of the pipeline: no stage runs them, and they
change none of its outputs. Each reads the outputs of a completed run and writes a subset for
a collaborator's request.

- `scripts/extract/blood_index.R` - for a list of Buffy Coat lab IDs (`SampleLog` on
  `SAMPLE_LIST_FILE`, in a one-column file headed `lab ID`), finds each person's arrays in
  both waves and extracts their cell-type proportions. Arrays are matched on the corrected
  `Subject_ID`, so a swapped array goes to the person whose DNA it holds. Writes
  `blood_index.csv` (one row per person, wave and array, with `wave_coverage` and a `status`
  that notes swaps, identity flags, duplicate aliquots, or why a row has no array) and
  `cell_proportions.blood_subset.csv` (one row per bridged array, with the person's
  `random_id` from `SAMPLE_LIST_FILE` as the identifier). Reads `PHENOTYPE_FILE` and
  `CELL_PROPORTIONS_FILE`.
  `Rscript scripts/extract/blood_index.R <lab-ID file> [out dir]` (default out dir: the
  lab-ID file's directory).
- `scripts/extract/subset_extract.R` - for the arrays in a sample index such as
  `blood_index.csv`, writes the stage-5 clocks, a clock-vs-age sanity table, and optionally
  the stage-1 betas at a list of CpGs (with each CpG's coverage status). The package
  identifies a sample by its lab ID and a person by `random_id`: the index's `nidaid` is not copied.
  Before zipping, the script reads each file back and compares it with its source, and writes
  the result with the run's counts (no ids) to `<out>.check.txt` beside the zip.
  `scripts/extract/morandini_cpg_lists.R` turns the supplement of Morandini et al. (2025) into
  CpG lists. `Rscript scripts/extract/subset_extract.R --index <file> [--out <dir>] [--cpgs <file>]`
  (default out dir: `chris_cpg`).

[scripts/extract/README.md](scripts/extract/README.md) walks through a request from lab IDs
to the files to send, and lists what EPIC v2 cannot measure from the Morandini et al. lists.

## Additional notes

- Sample-label corrections. `SAMPLE_SWAPS_FILE` (a CSV with `Incorrect Random ID`,
  `Correct Random ID` and `Notes` columns) lists sample-sheet labels found to be wrong.
  A row whose two ids differ relabels that sample (a swap is two rows); the corrected id can be
  newly assigned, and reaches a person through the sample list like any other. A row whose two
  ids are equal keeps the sample with `Identity_flag`, and its clocks are set to NA and marked
  `clock_excluded` (set `METHYL_EXCLUDE_IDENTITY_FLAGGED=FALSE` to keep them). The phenotype
  file keeps the sheet's original label in `Subject_ID_sheet`. Every listed id must appear on
  the sample sheet exactly once (wave 1 may be written `<id>_1` or `<id>`). A relabeled sample
  is kept even when `PROBLEM_HISTORY_FILE` lists its sheet label, since the vendor reports a
  swap as a sample problem; the log names each one. A cohort without corrections supplies the
  header only.
- Pending ids. A sample-list row whose `nidaid` is empty or `NA` is a random_id whose person is
  not yet confirmed. It is left out of the person table, and its samples are left out of the
  phenotype file (each is named in the log) until the `nidaid` is filled in and the person
  table is rebuilt (`./run_stage5_pipeline.sh --from person_table`). A random_id that is not in
  the sample list at all still stops the build.
- Sex checks. Mismatches between the admin file's self-report and the pedigree file are
  flagged in `results/reports/sex_qc.csv`. Both sources follow the sample's label, so a
  mislabeled sample does not show up there.
- Sample-swap check. `stage6/sample_swaps_check.R` writes `results/reports/sample_swaps_check.csv`,
  one row per `SAMPLE_SWAPS_FILE` row, in two parts:
  - Audit. It stops, after writing the report, unless every relabel and identity flag in the
    phenotype file is one the swaps file lists, applied as written; each relabeled array
    resolves to a person; and `mAge_clocks.csv` carries the phenotype file's `random_id` and
    identity flag for every sample. A clock table computed before a change to the swaps file
    therefore fails, and the fix is to rebuild the phenotype file and rerun stage 5. A row whose
    array is not in the phenotype file (left out as pending, or excluded by
    `PROBLEM_HISTORY_FILE`) is reported, not an error.
  - Clock-age evidence, reported but never a stop. The chronological-age clocks in
    `SWAP_AGE_CLOCKS` (`config.R`) are calibrated against age on the arrays the swaps file does
    not list, within each `DNA_Source`, and give every array a consensus age estimate. An age
    label fits an array when that estimate lies within `SWAP_AGE_Z` (3) robust SDs of the
    calibration error from the label's age. `clock_evidence` reads "supports relabel" when only
    the corrected label fits, "contradicts relabel" when only the sheet label fits, "both labels
    fit" or "neither label fits", or "not testable" with the reason; the log names every
    contradicted or unfitted relabel. The log also states the age gap below which the clocks
    cannot tell two labels apart (about 7 years in CATSLife blood), so a swap between co-twins or
    same-age siblings fits both labels. The clocks do not see sex: `relabel_type` records whether
    a relabel crosses sex, but a cross-sex relabel is tested through age like any other.
- Age is the admin file's `LabAge` (wave 2) or `LabAge1` (wave 1), assigned by the
  sample's `Wave` (the sheet's `_2` suffix). Samples with no age for their wave
  resolve normally but have no age-acceleration value.
- The array->person crosswalk is `random_id` -> `nidaid` (via the sample list) -> the admin
  person.
- Stage 2 PCA uses the top `PCA_NCPG` (5,000) most-variable CpGs by default
  (`METHYL_PCA_SUBSET=TRUE`), the standard input for a methylation structure/QC diagnostic:
  minfi's `mdsPlot()` defaults to the 1,000 most-variable positions (Aryee et al. 2014,
  *Bioinformatics* 30:1363, doi:10.1093/bioinformatics/btu049) and the Bioconductor methylation
  workflow runs its sample-relationship MDS on the top most-variable CpGs (Maksimovic et al.
  2016, *F1000Research* 5:1281, doi:10.12688/f1000research.8839). Set `METHYL_PCA_SUBSET=FALSE`
  to PCA all CpGs.
