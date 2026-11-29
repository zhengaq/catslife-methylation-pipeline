#!/usr/bin/env Rscript
### scripts/extract/subset_extract.R: epigenetic clocks and betas at a list of CpGs for the
### arrays in a sample index. Not part of the pipeline run: it reads a completed run's outputs
### and writes only to --out.
###
### Usage:
###   Rscript scripts/extract/subset_extract.R --index <file> [--out <dir>] [--cpgs <file>]
###
###   --index         a sample index with columns random_id, lab ID, wave, Sample_Group,
###                   requested, wave_coverage, status (blood_index.R writes one); every row
###                   with a Sample_Group is extracted
###   --out           directory for every output file (default: chris_cpg)
###   --cpgs          CSV with a CpG column of probe ids; other columns are carried into
###                   cpg_coverage.csv
###
### Reads the stage-5 clock tables (mAge_clocks.csv, and mAge_clocks_adjusted.csv if present)
### from DERIVED_DIR; with --cpgs also the stage-1 betas F_DASENB, which needs about as much
### memory as stage 5. Writes samples.csv, clocks.csv, clocks_adjusted.csv, clock_sanity.csv,
### and with --cpgs cpg_betas.csv and cpg_coverage.csv.
source("config.R")
suppressMessages({ library(optparse); library(data.table) })

opt <- parse_args(OptionParser(option_list = list(
    make_option("--index"), make_option("--out", default = "chris_cpg"), make_option("--cpgs"))))
if (is.null(opt$index))
    stop("usage: Rscript scripts/extract/subset_extract.R --index <file> [--out <dir>] [--cpgs <file>]")
CLOCKS_FILE     <- file.path(DERIVED_DIR, "mAge_clocks.csv")
CLOCKS_ADJ_FILE <- file.path(DERIVED_DIR, "mAge_clocks_adjusted.csv")
DETP_FAILED     <- file.path(INTERMEDIATE_DIR, "methylation_data_detP.failedprobe.txt")
need_betas <- !is.null(opt$cpgs)
for (f in c(opt$index, CLOCKS_FILE, opt$cpgs, if (need_betas) F_DASENB))
    if (!file.exists(f)) stop("subset_extract: missing ", f)
if (normalizePath(opt$out, mustWork = FALSE) %in% normalizePath(c(DERIVED_DIR, INTERMEDIATE_DIR, RESULTS_DIR), mustWork = FALSE))
    stop("subset_extract: --out must not be a pipeline output directory")
dir.create(opt$out, showWarnings = FALSE, recursive = TRUE)
out <- function(x, name) { fwrite(x, file.path(opt$out, name), na = ""); cat("wrote", name, "-", nrow(x), "rows\n") }

## Samples ----
KEYS <- c("random_id", "lab ID", "wave", "Sample_Group", "requested", "wave_coverage", "status")
ix <- fread(opt$index, colClasses = "character", na.strings = "")
if (!all(KEYS %in% names(ix))) stop("subset_extract: --index needs columns ", paste(KEYS, collapse = ", "))
samples <- ix[!is.na(Sample_Group), ..KEYS]
if (!nrow(samples)) stop("subset_extract: no row of ", opt$index, " has a Sample_Group")
if (anyDuplicated(samples$Sample_Group))
    stop("subset_extract: arrays listed twice in ", opt$index, ": ",
         paste(unique(samples$Sample_Group[duplicated(samples$Sample_Group)]), collapse = ", "))
cat("subset_extract:", nrow(samples), "arrays from", opt$index, "\n")

## Clocks ----
## The clock table identifies people by random_id. A disagreement with the index means the two
## were built from different swaps files, and the clocks would go to the wrong person.
CLOCK_META <- c("Sample", "random_id", "aid", "pfamid", "Age", "Sex", "DNA_Source", "Identity_flag", "clock_excluded")
subset_clocks <- function(path) {
    cl <- fread(path, colClasses = list(character = c("Sample", "random_id")))
    m <- match(samples$Sample_Group, cl$Sample)
    if (anyNA(m)) stop("subset_extract: arrays not in ", path, ": ", paste(samples$Sample_Group[is.na(m)], collapse = ", "))
    if (any(bad <- !(cl$random_id[m] == samples$random_id) %in% TRUE))   # a missing id is a disagreement
        stop("subset_extract: ", path, " gives a different random_id for ",
             paste(samples$Sample_Group[bad], collapse = ", "), "; rebuild it or the index from the same swaps file")
    cbind(samples[, .(random_id, `lab ID`, wave, Sample_Group)],
          cl[m, c("Age", "Sex", "Identity_flag", "clock_excluded", setdiff(names(cl), CLOCK_META)), with = FALSE])
}
clocks <- subset_clocks(CLOCKS_FILE)
clocks_adj <- if (file.exists(CLOCKS_ADJ_FILE)) subset_clocks(CLOCKS_ADJ_FILE)

## Betas ----
## An array that stage 1's sample QC removed has a phenotype row but no betas (and NA clocks).
## It stays in samples.csv with in_beta_matrix = FALSE and is absent from cpg_betas.csv.
if (need_betas) {
    cat("subset_extract: loading", F_DASENB, "\n")
    b <- load_one(F_DASENB)$b; invisible(gc())
    colnames(b) <- strip_x_prefix(colnames(b))
    samples[, in_beta_matrix := Sample_Group %in% colnames(b)]
    if (!any(samples$in_beta_matrix)) stop("subset_extract: no index array is in ", F_DASENB)
    if (!all(samples$in_beta_matrix))
        cat("subset_extract:", sum(!samples$in_beta_matrix), "array(s) not in", F_DASENB,
            "(removed by stage-1 sample QC?):", paste(samples[!(in_beta_matrix), Sample_Group], collapse = ", "), "\n")
    b <- canonicalize_v2_probe_ids(b[, samples[(in_beta_matrix), Sample_Group], drop = FALSE]); invisible(gc())
}
out(samples, "samples.csv")

## CpG betas and coverage ----
## Why a listed CpG has no betas, in pipeline order: absent from the array manifest, removed by
## stage 1's SNP-locus filter, or removed by its detection-p filter. A v2 id with replicate
## probes counts as removed only when every replicate was.
cpg_status <- function(cpgs) {
    pkg <- c(v1 = "IlluminaHumanMethylationEPICanno.ilm10b4.hg19",
             v2 = "IlluminaHumanMethylationEPICv2anno.20a1.hg38")[[ARRAY_VERSION]]
    suppressMessages(library(pkg, character.only = TRUE))
    a <- minfi::getAnnotation(get(pkg))
    probe <- data.table(id = rownames(a), CpG = sub("_[A-Za-z0-9]+$", "", rownames(a)),
                        snp = (!is.na(a$CpG_maf) & a$CpG_maf > 0) | (!is.na(a$SBE_maf) & a$SBE_maf > 0))
    failed <- if (file.exists(DETP_FAILED)) fread(DETP_FAILED, header = TRUE)[[1]] else character(0)
    probe[, detp := id %in% failed]
    by_cpg <- probe[CpG %in% cpgs, .(all_snp = all(snp), all_out = all(snp | detp)), by = CpG]
    st <- by_cpg[data.table(CpG = cpgs), on = "CpG"]
    st[, status := fcase(CpG %in% rownames(b), "extracted",
                         is.na(all_snp), paste0("not on the EPIC ", ARRAY_VERSION, " array"),
                         all_snp, "removed by the stage-1 SNP-locus filter",
                         all_out & length(failed) > 0, "removed by the stage-1 detection-p filter",
                         default = "on the array but not in the beta matrix")]
    if (!length(failed)) cat("subset_extract: no", DETP_FAILED, "; detection-p removals are not told apart\n")
    st[, .(CpG, status)]
}
if (!is.null(opt$cpgs)) {
    req <- fread(opt$cpgs, colClasses = list(character = "CpG"))
    if (!"CpG" %in% names(req)) stop("subset_extract: --cpgs needs a CpG column")
    req <- unique(req[!is.na(CpG) & CpG != ""], by = "CpG")
    cov <- cpg_status(req$CpG)[req, on = "CpG"]
    out(cov, "cpg_coverage.csv")
    print(cov[, .N, by = status])
    hit <- cov[status == "extracted", CpG]
    out(data.table(CpG = hit, b[hit, , drop = FALSE]), "cpg_betas.csv")
}

out(clocks, "clocks.csv")
if (!is.null(clocks_adj)) out(clocks_adj, "clocks_adjusted.csv")

## Sanity check ----
## Each clock's correlation with chronological age over arrays with both values, and for
## clocks in years the mean of (clock - age). Some stage-5 columns named _mAge are not ages.
NOT_YEARS <- c(Dunedin_Pace = "pace of aging (years per year)",
               epiTOC_mitoticdivisions = "mitotic divisions", epiTOC2_mitoticdivisions = "mitotic divisions",
               ZhangY_mAge = "mortality risk score", LuA_mAge = "telomere length (kb)")
clock_cols <- grep("_mAge$|_Pace$|_mitoticdivisions$", names(clocks), value = TRUE)
sanity <- rbindlist(lapply(clock_cols, function(cl) {
    x <- clocks[[cl]]; ok <- !is.na(x) & !is.na(clocks$Age)
    years <- !cl %in% names(NOT_YEARS)
    data.table(clock = cl, measures = if (years) "age (years)" else NOT_YEARS[[cl]], n = sum(ok),
               r_with_age = if (sum(ok) > 2) round(cor(x[ok], clocks$Age[ok]), 3) else NA_real_,
               mean_clock_minus_age = if (years && any(ok)) round(mean(x[ok] - clocks$Age[ok]), 2) else NA_real_)
}))
out(sanity, "clock_sanity.csv")
print(sanity)
cat("subset_extract: done; outputs in", opt$out, "\n")
