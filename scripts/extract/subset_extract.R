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
###                   with a Sample_Group is extracted. Only these columns are copied, so the
###                   index's nidaid stays out of the package
###   --out           directory for every output file (default: chris_cpg); the same files
###                   are also zipped to <out>.zip beside it, the one file to hand over
###   --cpgs          CSV with a CpG column of probe ids; its other columns are not copied,
###                   so third-party annotation in the list stays out of the package
###
### Reads the stage-5 clock tables (mAge_clocks.csv, and mAge_clocks_adjusted.csv if present)
### from DERIVED_DIR; with --cpgs also the stage-1 betas F_DASENB, which needs about as much
### memory as stage 5. Writes samples.csv, clocks.csv, clocks_adjusted.csv, clock_sanity.csv,
### README.txt, and with --cpgs cpg_betas.csv and cpg_coverage.csv. Beside the package it
### writes <out>.check.txt: the files read back and compared with their sources, and the run's
### counts, with no ids in it.
source("config.R")
suppressMessages({ library(optparse); library(data.table) })

opt <- parse_args(OptionParser(option_list = list(
    make_option("--index"), make_option("--out", default = "chris_cpg"), make_option("--cpgs"))))
if (is.null(opt$index))
    stop("usage: Rscript scripts/extract/subset_extract.R --index <file> [--out <dir>] [--cpgs <file>]")
CLOCKS_FILE     <- file.path(DERIVED_DIR, "mAge_clocks.csv")
CLOCKS_ADJ_FILE <- file.path(DERIVED_DIR, "mAge_clocks_adjusted.csv")
DETP_FAILED     <- file.path(INTERMEDIATE_DIR, "methylation_data_detP.failedprobe.txt")
SAMP_FAILED     <- file.path(INTERMEDIATE_DIR, "methylation_data_detP.failedsamp.txt")
need_betas <- !is.null(opt$cpgs)
for (f in c(opt$index, CLOCKS_FILE, opt$cpgs, if (need_betas) F_DASENB))
    if (!file.exists(f)) stop("subset_extract: missing ", f)
if (normalizePath(opt$out, mustWork = FALSE) %in% normalizePath(c(DERIVED_DIR, INTERMEDIATE_DIR, RESULTS_DIR), mustWork = FALSE))
    stop("subset_extract: --out must not be a pipeline output directory")
if (!nzchar(Sys.which("zip"))) stop("subset_extract: no zip program on the PATH, needed to write the package zip")
dir.create(opt$out, showWarnings = FALSE, recursive = TRUE)
written <- character(0)   # the zip holds this run's files only, not leftovers of an earlier run
out <- function(x, name) {
    fwrite(x, file.path(opt$out, name), na = ""); written <<- c(written, name)
    cat("wrote", name, "-", nrow(x), "rows\n")
}

## Samples ----
KEYS <- c("random_id", "lab ID", "wave", "Sample_Group", "requested", "wave_coverage", "status")
STATUS_NOTES <- c("relabeled", "identity flag", "duplicate aliquot", "no cell-type proportions")   # blood_index.R's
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
    cov <- cpg_status(req$CpG)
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

## Checks ----
## Each written file is read back and compared with its source, so a short write (a full disk)
## or an id column that should not leave the lab stops the run before the zip exists. The
## report holds counts only, no ids, so it can be shown outside the lab.
chk <- character(0)
check <- function(ok, what) chk <<- c(chk, paste(if (isTRUE(ok)) "PASS" else "FAIL", what))
tab <- function(x) { t <- table(x); paste(sprintf("%s %d", names(t), as.integer(t)), collapse = "; ") }
back <- function(name) fread(file.path(opt$out, name), colClasses = list(character = c("random_id", "Sample_Group")))
heads <- unlist(lapply(file.path(opt$out, written), function(f) names(fread(f, nrows = 0))))
check(!any(tolower(heads) %in% c("nidaid", "aid", "pfamid")), "no file has a nidaid, aid or family id column")
same_rows <- function(x) identical(x$Sample_Group, samples$Sample_Group) && identical(x$random_id, samples$random_id)
num <- function(x) as.numeric(as.matrix(x[, ..clock_cols]))   # a clock column that is all NA reads back as logical
same_clocks <- function(x, src) same_rows(x) && isTRUE(all.equal(num(x), num(src)))
check(same_rows(back("samples.csv")), "samples.csv read back lists the index arrays and people, in order")
check(same_clocks(back("clocks.csv"), clocks), "clocks.csv read back has the same arrays, people and clock values as the stage-5 table")
if (!is.null(clocks_adj))
    check(same_clocks(back("clocks_adjusted.csv"), clocks_adj), "clocks_adjusted.csv read back likewise")
no_clock <- rowSums(!is.na(clocks[, ..clock_cols])) == 0
no_beta  <- if (need_betas) !samples$in_beta_matrix else rep(NA, nrow(samples))
info <- c(sprintf("index: %d rows, %d with an array", nrow(ix), nrow(samples)),
          sprintf("arrays %d; people %d; people by number of arrays: %s", nrow(samples), uniqueN(samples$random_id),
                  tab(table(samples$random_id))),
          paste("wave:", tab(samples$wave)), paste("requested:", tab(samples$requested)),
          paste("wave_coverage:", tab(samples$wave_coverage)),
          paste("status notes:", paste(sprintf("%s %d", c("ok", STATUS_NOTES, "other"), c(
              sum(samples$status == "ok"), vapply(STATUS_NOTES, function(k) sum(grepl(k, samples$status, fixed = TRUE)), 0L),
              sum(samples$status != "ok" & !grepl(paste(STATUS_NOTES, collapse = "|"), samples$status)))), collapse = "; ")),
          sprintf("arrays with no clock value: %d (clock_excluded %d; no betas %s)", sum(no_clock),
                  sum(no_clock & clocks$clock_excluded %in% TRUE), if (need_betas) sum(no_clock & no_beta) else "not checked"))
if (need_betas) {
    bt <- fread(file.path(opt$out, "cpg_betas.csv")); m <- as.matrix(bt[, -1]); src <- b[hit, , drop = FALSE]
    shape <- identical(as.character(bt$CpG), hit) && identical(colnames(m), colnames(b))
    check(shape && identical(colnames(m), samples[(in_beta_matrix), Sample_Group]),
          "cpg_betas.csv has one row per extracted CpG and one column per index array with betas")
    check(shape && all(is.na(m) == is.na(src)) && max(abs(m - src), 0, na.rm = TRUE) < 1e-9,
          "cpg_betas.csv read back equals the stage-1 betas")
    check(nrow(cov) == nrow(req) && sum(cov$status == "extracted") == nrow(bt), "cpg_coverage.csv has every requested CpG once")
    gone <- samples[!(in_beta_matrix), Sample_Group]
    failed <- if (file.exists(SAMP_FAILED)) readLines(SAMP_FAILED) else character(0)
    listed <- sum(vapply(gone, function(a) any(grepl(a, failed, fixed = TRUE)), NA))
    info <- c(info, sprintf("betas: %d CpGs x %d arrays; range %.4f to %.4f; %d missing values", nrow(m), ncol(m),
                            min(m, na.rm = TRUE), max(m, na.rm = TRUE), sum(is.na(m))),
              paste("CpG status:", cov[, .N, by = status][, paste(sprintf("%s %d", status, N), collapse = "; ")]),
              sprintf("arrays without betas: %d, of which %d listed in stage 1's failed-sample file%s", length(gone), listed,
                      if (listed < length(gone)) "  <- LOOK: an array is missing for another reason" else ""))
    rm(bt, m, src)
}
info <- c(info, "clock, n, r with age, mean of clock minus age:",
          sanity[, sprintf("  %-26s %4d %7.3f %8s", clock, n, r_with_age,
                           ifelse(is.na(mean_clock_minus_age), "", format(mean_clock_minus_age, nsmall = 2)))])

## README and zip ----
readme <- c(
    "CATSLife DNA methylation extract (Illumina EPIC array)",
    paste0("Written ", Sys.Date(), " by scripts/extract/subset_extract.R of the CATSLife methylation pipeline."),
    "",
    sprintf("Samples: %d arrays from %d people. A sample is identified by its lab ID, a person by random_id.",
            nrow(samples), uniqueN(samples$random_id)),
    "An array is one sample on the methylation chip; its id (Sample_Group) is the join key across files.",
    "",
    "FILES",
    "samples.csv - one row per array.",
    "  random_id      de-identified person id, the same in both waves",
    "  lab ID         the lab's number for the sample, as on the request; one per person and wave",
    "  wave           CATSLife1 or CATSLife2",
    "  Sample_Group   array id (chip barcode and position)",
    "  requested      TRUE if the lab ID was on the request; FALSE if it is the same person's other wave",
    "  wave_coverage  whether the person has samples in both waves",
    "  status         ok, or a note: relabeled after a confirmed sample swap, identity flag,",
    "                 duplicate aliquot, no cell-type proportions",
    if (need_betas) "  in_beta_matrix FALSE if the array has no methylation values (removed by sample quality control)",
    "",
    "clocks.csv - one row per array: Age, Sex and the epigenetic clocks computed by the pipeline",
    "  (R package dnaMethyAge) on normalized betas that are not adjusted for cell type or plate.",
    "  *_Acceleration columns are the residual of each clock on age over the whole cohort,",
    "  not recomputed within this subset. Arrays with clock_excluded = TRUE have empty clocks.",
    if (!is.null(clocks_adj)) c("",
    "clocks_adjusted.csv - the same clocks computed on betas adjusted for cell-type proportions",
    "  and plate. Use one of the two clock files consistently; they are not interchangeable."),
    "",
    "clock_sanity.csv - one row per clock: what the column measures (not every clock is an age",
    "  in years), its correlation with age in this subset, and for clocks in years the mean of",
    "  clock minus age.",
    if (!is.null(opt$cpgs)) c("",
    sprintf("cpg_betas.csv - one row per CpG, one column per array: %d of the %d requested CpGs.",
            length(hit), nrow(cov)),
    "  Values are betas (0 = unmethylated, 1 = methylated) after noob background correction and",
    "  dasen normalization. They are NOT adjusted for cell type, plate or batch.",
    "",
    paste0("cpg_coverage.csv - one row per requested CpG (list: ", basename(opt$cpgs), ") with its status:"),
    paste0("  ", cov[, .N, by = status][, sprintf("%-45s %d", status, N)]),
    "  A CpG that is not 'extracted' has no row in cpg_betas.csv.",
    "  Annotation of the CpGs (genomic position, repeat family) is not included; join the list's",
    "  published source on the CpG id."),
    "",
    "Empty cells are missing values.")
writeLines(readme, file.path(opt$out, "README.txt")); written <- c(written, "README.txt")
zipfile <- paste0(normalizePath(opt$out), ".zip"); checkfile <- paste0(normalizePath(opt$out), ".check.txt")
unlink(zipfile)   # a failed run leaves no zip of an earlier one behind
failed_checks <- any(startsWith(chk, "FAIL"))
if (!failed_checks) {
    status <- local({
        owd <- setwd(dirname(normalizePath(opt$out))); on.exit(setwd(owd))
        utils::zip(zipfile, file.path(basename(opt$out), written), flags = "-9Xq")
    })
    if (status != 0 || !file.exists(zipfile)) stop("subset_extract: writing ", zipfile, " failed (zip exit status ", status, ")")
    zipped <- utils::unzip(zipfile, list = TRUE)
    check(setequal(zipped$Name, file.path(basename(opt$out), written)) &&
              all(zipped$Length == file.size(file.path(opt$out, basename(zipped$Name)))),
          "the zip holds this run's files, each at its full size")
    info <- c(info, sprintf("zip: %d files, %.1f MB, md5 %s", nrow(zipped), file.size(zipfile) / 1e6, tools::md5sum(zipfile)))
    if (any(startsWith(chk, "FAIL"))) { unlink(zipfile); failed_checks <- TRUE }
}
report <- c(paste("subset_extract check,", format(Sys.time(), "%Y-%m-%d %H:%M"), "- counts only, no ids"), "", chk, "", info)
writeLines(report, checkfile); cat(report, sep = "\n")
if (failed_checks) stop("subset_extract: a check failed (see ", checkfile, "); no zip was written")
cat("subset_extract: done;", length(written), "files in", opt$out, "and in", zipfile, "; checks in", checkfile, "\n")
