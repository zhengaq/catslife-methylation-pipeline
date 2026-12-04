# Extracts for collaborators

These scripts answer a collaborator's request for data on a set of samples. They read the
outputs of a completed pipeline run and write only to the output directory you name. No
pipeline stage runs them, and they change none of its outputs.

| Script | Does |
|---|---|
| `blood_index.R` | Maps a list of Buffy Coat lab IDs to arrays in both waves (the sample index), and extracts cell-type proportions |
| `subset_extract.R` | For the arrays in a sample index: the epigenetic clocks; optionally betas at a list of CpGs |
| `morandini_cpg_lists.R` | Writes the CpG lists of Morandini et al. (2025) as inputs for `subset_extract.R --cpgs` |

## Running a request

Run from the repo root on the machine that holds the pipeline outputs, with `config.site.R`
set up as for the pipeline. `source("config.R"); describe_paths()` shows where the run's
outputs are.

1. **Build the sample index.** Put the requested lab IDs in a text file, one per line, under
   the header `lab ID`, then:
   ```bash
   Rscript scripts/extract/blood_index.R request/lab_ids.txt request/
   ```
   This writes `request/blood_index.csv`: one row per person, wave and array, with each
   person's other wave added (`requested = FALSE`), and a `status` that notes swaps, identity
   flags, duplicate aliquots, or why a row has no array. Read the status counts it prints.

2. **Extract.** Clocks only:
   ```bash
   Rscript scripts/extract/subset_extract.R --index request/blood_index.csv
   ```
   Clocks and betas at a CpG list:
   ```bash
   Rscript scripts/extract/subset_extract.R --index request/blood_index.csv \
       --cpgs morandini/cpg_lists/morandini_repeat_cpgs.csv
   ```
   Every output file goes to `chris_cpg/` under the directory you run from, and the same files
   are zipped to `chris_cpg.zip` beside it; `--out <dir>` names another directory. The sample
   index stays in `request/`: it carries `nidaid` and is not sent.
   The clocks-only run takes seconds. `--cpgs` loads the stage-1 beta file
   (`dasen_betas.RDat`), which needs as much memory as stage 5; run it where stage 5 runs.

3. **Check before sending.** The run ends by printing its check report, also saved as
   `chris_cpg.check.txt` beside the zip: every file is read back and compared with its source,
   and a failed check stops the run before the zip is written. The report holds counts only, no
   ids, so it can be pasted outside the lab. Read its counts (see "Reading the output" below),
   then move the zip to the collaborator's directory and confirm the copy with `md5sum` against
   the report's `zip:` line. It identifies a sample by its lab ID (the requester's own key) and
   a person by `random_id`; it has no `nidaid`, `aid` or family id, and its `README.txt` explains
   every file to the recipient.

Any sample index with the columns `random_id`, `lab ID`, `wave`, `Sample_Group`, `requested`,
`wave_coverage` and `status` works, so a request that does not start from Buffy Coat lab IDs
only needs its own way to build that table. Other columns of the index are not copied.

A CpG list is any CSV with a `CpG` column of probe ids (`cg########`). Its other columns are
not copied into the output: a list built from a paper's supplement carries that paper's
annotation, which its license may not allow passing on. The recipient joins the published
source on the CpG id.

## Outputs

| File | Rows | Content |
|---|---|---|
| `samples.csv` | array | The index rows that have an array, without `nidaid`; with `--cpgs`, `in_beta_matrix` |
| `clocks.csv` | array | `Age`, `Sex`, `Identity_flag`, `clock_excluded` and the 15 stage-5 clocks with their acceleration |
| `clocks_adjusted.csv` | array | The same clocks from stage 5's pass on cell- and plate-adjusted betas |
| `clock_sanity.csv` | clock | What each clock measures, its correlation with age, and for clocks in years the mean of clock minus age |
| `cpg_betas.csv` | CpG | Stage-1 (dasen) betas, one column per array (`Sample_Group`) |
| `cpg_coverage.csv` | CpG | Every listed CpG with its `status` |
| `README.txt` | | What each file and column is, with this run's counts, for the recipient |

The acceleration columns come from stage 5, which takes the residual of each clock on age
over the whole cohort; they are not recomputed within the subset.

## Reading the output

- **`status` in `samples.csv`.** Arrays relabeled by the swaps file, identity-flagged arrays and
  duplicate aliquots are included and marked. Identity-flagged arrays have NA clocks
  (`clock_excluded`), as in stage 5.
- **`in_beta_matrix = FALSE`** marks an array that has a phenotype row but no betas, usually
  because stage 1's sample QC removed it. Its clocks are NA and it is absent from `cpg_betas.csv`.
- **`cpg_coverage.csv` status**, in pipeline order: `extracted`; `not on the EPIC v2 array`;
  `removed by the stage-1 SNP-locus filter`; `removed by the stage-1 detection-p filter`; `on the
  array but not in the beta matrix` (for example a probe `mapToGenome` could not place; worth a
  look if it covers more than a few CpGs).
- **`chris_cpg.check.txt`** (not in the package). `PASS` lines: no file has a `nidaid`, `aid` or
  family id column; samples, clocks and betas read back equal their sources; the zip
  holds each file at full size. Below them, counts to compare with what the request should
  give: arrays and people, people by number of arrays, wave, status notes, arrays with no clock
  value and why, arrays without betas and how many of them stage 1's failed-sample file lists
  (`LOOK` marks one missing for another reason), and the clock table.
- **`clock_sanity.csv`.** In adult blood, the age clocks (Hannum, Horvath, Horvath2, ZhangQ,
  PhenoAge, PCGrimAge) usually correlate with age at r = 0.6 to 0.9; compare with the same clocks
  over the whole cohort. `LuA_mAge` is telomere length and falls with age; `ZhangY_mAge` is a mortality risk score;
  PedBE is a pediatric clock and reads low in adults. A much weaker correlation for an age clock
  than in the cohort means the subset or the join is wrong.

## The Morandini et al. CpG lists

Morandini F. et al., Transposable element 5mC methylation state of blood cells predicts age and
disease, *Nature Aging* 5, 193-204 (2025), doi:10.1038/s43587-024-00757-2. The CpG lists are in
its supplement, not the paper text, and were defined on the 450k array.

**Files.** The supplement is CC BY-NC-ND and is not in this repo. Download these into one
directory (here `morandini/`), unzip Supplementary Data 1, and rename as shown:

| Supplement | Source file | Save as |
|---|---|---|
| Supplementary Data 1 | `43587_2024_757_MOESM2_ESM.zip` (holds `supplementary_file1.csv`) | `SupplementaryData1_CpG_annotation.csv` |
| Supplementary Data 4 | `43587_2024_757_MOESM5_ESM.xlsx` | `SupplementaryData4_age_predictors.xlsx` |
| Supplementary Data 5 | `43587_2024_757_MOESM6_ESM.xlsx` | `SupplementaryData5_disease_predictors.xlsx` |

The supplement files are under
`https://static-content.springer.com/esm/art%3A10.1038%2Fs43587-024-00757-2/MediaObjects/`.
SHA-256 of the files this code was checked against:

```
f8c360dd97f3a514c5b8c7946b4eb0cd4ed025708e241b22dd4c3f8a79d5776a  SupplementaryData1_CpG_annotation.csv
560d7efbc4f71df8639bf26a5582e19b8013d74d8c50f4d321a682ff7a284710  SupplementaryData4_age_predictors.xlsx
90f1dccc1b5e80fdd0e9738f5b9616011cb34b29d3b9fcd14426b9adcb2b02d9  SupplementaryData5_disease_predictors.xlsx
```

Then build the lists:
```bash
Rscript scripts/extract/morandini_cpg_lists.R morandini morandini/cpg_lists
```

**Coverage on EPIC v2.** Counts after stage 1's SNP-locus filter; detection-p failures remove a
few more, and `cpg_coverage.csv` reports the exact result.

| List (`morandini_cpg_lists.R` output) | 450k | EPIC v1 | EPIC v2 |
|---|---|---|---|
| Individual-CpG TE clock (`morandini_te_clock_cpgs.csv`) | 1,554 | 1,491 | 1,111 |
| Young L1: L1HS, L1PA2-4 (`morandini_young_L1_cpgs.csv`) | 621 | 596 | 31 |
| Disease and mortality predictors (`morandini_disease_predictor_cpgs.csv`) | 249 | 237 | 23 |
| All repeat-element CpGs (`morandini_repeat_cpgs.csv`) | 64,169 | 62,798 | 45,981 |

What this rules out on EPIC v2:
- The paper's **TE clocks**: the individual-CpG clock's 443 missing CpGs carry 28% of its
  coefficient weight, and the combined clock's family averages keep a median 78% of their CpGs.
  Neither is computed here.
- The **disease and mortality predictors**: 1 of 12 is fully on v2 (the single-CpG
  `mortality_w_the1_parsimony`, cg24012683); the two-CpG cancer predictor has neither CpG.
- **Young L1 analyses** rest on 31 of 621 CpGs (L1HS: 5 of 60).
