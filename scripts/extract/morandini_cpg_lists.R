#!/usr/bin/env Rscript
### scripts/extract/morandini_cpg_lists.R: write the CpG lists of Morandini et al. (Nature Aging
### 2025) as inputs for scripts/extract/subset_extract.R --cpgs. Each list is a CSV whose first
### column is CpG (450k ids), followed by the supplement's annotation for that CpG.
###
### Usage: Rscript scripts/extract/morandini_cpg_lists.R <supplement dir> <out dir>
###   <supplement dir>  Supplementary Data 1, 4 and 5 under the names in SUPPLEMENT_FILES
###                     (see scripts/extract/README.md)
### Writes morandini_te_clock_cpgs.csv (individual-CpG TE clock), morandini_young_L1_cpgs.csv
### (L1HS, L1PA2, L1PA3, L1PA4), morandini_disease_predictor_cpgs.csv (cancer, CHD and
### mortality predictors) and morandini_repeat_cpgs.csv (every repeat-annotated CpG).
suppressMessages({ library(data.table); library(readxl) })

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) stop("usage: Rscript scripts/extract/morandini_cpg_lists.R <supplement dir> <out dir>")
supp <- args[1]; out_dir <- args[2]
SUPPLEMENT_FILES <- c("SupplementaryData1_CpG_annotation.csv", "SupplementaryData4_age_predictors.xlsx",
                      "SupplementaryData5_disease_predictors.xlsx")
YOUNG_L1 <- c("L1HS", "L1PA2", "L1PA3", "L1PA4")
paths <- file.path(supp, SUPPLEMENT_FILES)
if (any(miss <- !file.exists(paths))) stop("morandini_cpg_lists: missing ", paste(paths[miss], collapse = ", "))

ann_cols <- c("IlmnID", "CHR", "MAPINFO", "class", "superf", "fam", "rep_name", "annotation3", "selfish", "age_coef")
ann <- fread(paths[1], select = ann_cols, na.strings = c("", "NA"))
setnames(ann, "IlmnID", "CpG")
annotate <- function(dt) merge(dt, ann, by = "CpG", all.x = TRUE, sort = TRUE)

ind <- as.data.table(read_excel(paths[2], sheet = "InvididualCpG_human_blood"))
ind <- ind[ilmnID != "(Intercept)", .(CpG = ilmnID, clock_coef = as.numeric(coef))]

sd5 <- rbindlist(lapply(excel_sheets(paths[3]), function(s) {
    x <- as.data.table(read_excel(paths[3], sheet = s, .name_repair = "unique_quiet"))
    x[IlmnID != "(Intercept)", .(CpG = IlmnID, predictor = s)]
}))
sd5 <- sd5[, .(predictors = paste(sort(unique(predictor)), collapse = ";")), by = CpG]

lists <- list(
    morandini_te_clock_cpgs            = annotate(ind),
    morandini_young_L1_cpgs            = ann[fam %in% YOUNG_L1][order(CpG)],
    morandini_disease_predictor_cpgs   = annotate(sd5),
    morandini_repeat_cpgs              = ann[!is.na(fam)][order(CpG)])
if (any(sapply(lists, function(x) anyNA(x$class))))
    stop("morandini_cpg_lists: a listed CpG is missing from Supplementary Data 1")

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
for (nm in names(lists)) {
    fwrite(lists[[nm]], file.path(out_dir, paste0(nm, ".csv")))
    cat(sprintf("%-36s %6d CpGs\n", nm, nrow(lists[[nm]])))
}
