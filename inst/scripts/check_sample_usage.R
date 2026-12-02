#!/usr/bin/env Rscript
# ------------------------------------------------------------------------------
# Check whether a given set of samples was used in the stored ERP and ERPM analyses.
#
# Usage, from the package root on the cluster:
#   LC_ALL=C.UTF-8 ENTEROTYPES_MIRROR=/data/projects/enterotypes \
#     Rscript inst/scripts/check_sample_usage.R ids.txt [out_dir]
# ids.txt: one sample ID per line (as in the row names of the abundance table).
#
# Reads what is available among:
#   ERP   the 16 experiments stored in 2022-2023 (Experiments/, read_legacy_erp());
#         the ERP reruns with matched naming (script 08, out/cache/erp_matched_*.rds);
#         the stratified-complement runs (script 12, out/cache/12_erp_stratified_*.rds):
#         only the anchors are stored there, not the IDs of the drawn complement.
#   ERPM  the full-cohort fractions (script 00, out/cache/erpm_legacy.rds) and the
#         sub-cohort runs (script 00b, out/cache/erpm_subcohorts.rds).
# A sample counts as used in a run when it was clustered in at least one iteration.
#
# Writes to out_dir (default out/sample_usage):
#   sample_usage_long.csv     one row per sample x run where the sample appears
#   sample_usage_summary.csv  one row per sample: number of runs and iterations, per analysis
# Both files contain sample IDs: keep them on the cluster (out/ is not tracked by git).
# ------------------------------------------------------------------------------
suppressMessages(pkgload::load_all(".", quiet = TRUE))
args <- commandArgs(TRUE)
if (length(args) < 1) stop("Usage: Rscript inst/scripts/check_sample_usage.R ids.txt [out_dir]")
ids <- unique(trimws(readLines(args[1], warn = FALSE))); ids <- ids[nzchar(ids)]
out_dir <- if (length(args) >= 2) args[2] else "out/sample_usage"
mirror <- Sys.getenv("ENTEROTYPES_MIRROR")
if (!nzchar(mirror) || !dir.exists(mirror)) stop("Set ENTEROTYPES_MIRROR to the directory holding the 2022 analyses.")
exp_dir <- file.path(mirror, "analyses/2.Estimating_DMM/Article/Experiments")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
cat(length(ids), "sample IDs to check\n\n")

unwrap <- function(file) { x <- readRDS(file); if (is.list(x) && !is.null(x$manifest) && "value" %in% names(x)) x$value else x }
rows <- list()
# one row per queried sample present in `assignments` (samples x iterations, NA = not clustered)
record <- function(analysis, run, assignments, anchors = character(0), role_other = "complementary") {
  hit <- intersect(ids, rownames(assignments))
  n_iter <- if (length(hit)) rowSums(!is.na(assignments[hit, , drop = FALSE])) else integer(0)
  hit <- hit[n_iter > 0]; n_iter <- n_iter[n_iter > 0]
  cat(sprintf("  %-5s %-45s %4d of %d queried samples used\n", analysis, run, length(hit), length(ids)))
  if (length(hit))
    rows[[length(rows) + 1]] <<- data.frame(sample = hit, analysis = analysis, run = run,
      role = ifelse(hit %in% anchors, "anchor", role_other), n_iterations = as.integer(n_iter),
      of_iterations = ncol(assignments), stringsAsFactors = FALSE)
}

# ---- ERP: the stored 2022-2023 experiments -----------------------------------------------
cat("ERP, stored experiments (Figures 1-2)\n")
for (lab in legacy_erp_experiments()$label) {
  r <- tryCatch(read_legacy_erp(exp_dir, lab, keep_fits = FALSE), error = function(e) { message("  skip ", lab, ": ", conditionMessage(e)); NULL })
  if (is.null(r)) next
  record("ERP", lab, r$assignments, r$samples$anchors)
  rm(r); invisible(gc())
}

# ---- ERP: reruns cached by scripts 08 and 12 ----------------------------------------------
f08 <- sort(list.files("out/cache", pattern = "^erp_matched_.*\\.rds$", full.names = TRUE))
if (length(f08)) cat("\nERP, reruns with matched naming (script 08)\n")
for (f in f08) {
  x <- unwrap(f); lab <- sub("^erp_matched_(.*)\\.rds$", "\\1", basename(f))
  record("ERP", paste0(lab, " (08 rerun)"), x$assignments, anchors = character(0), role_other = "anchor or complementary")
}
f12 <- sort(list.files("out/cache", pattern = "^12_erp_stratified_.*\\.rds$", full.names = TRUE))
if (length(f12)) cat("\nERP, stratified complement (script 12): anchors only; drawn complement IDs are not stored\n")
for (f in f12) {
  x <- unwrap(f); aset <- sub("^12_erp_stratified_(.*)\\.rds$", "\\1", basename(f))
  record("ERP", paste0(aset, " anchors (12 stratified)"), x$labels$rank$stratified, x$anchors)
}

# ---- ERPM: full cohort and sub-cohorts ----------------------------------------------------
if (file.exists("out/cache/erpm_legacy.rds")) {
  cat("\nERPM, full cohort (Figure 3; script 00 cache)\n")
  x <- unwrap("out/cache/erpm_legacy.rds")
  cat(sprintf("  %d of %d queried samples are in the ERPM cohort (%d samples)\n",
              sum(ids %in% x$samples), length(ids), length(x$samples)))
  fr <- x$fractions
  for (k in fr$file) record("ERPM", sprintf("Q=%.2f %s", fr$fraction[fr$file == k], k), x$assignments[[k]], role_other = "drawn")
} else message("No out/cache/erpm_legacy.rds: run inst/scripts/revision/00_cache_erpm.R to include the ERPM fractions.")
if (file.exists("out/cache/erpm_subcohorts.rds")) {
  cat("\nERPM, sub-cohorts (Supplementary Figure S5; script 00b cache)\n")
  x <- unwrap("out/cache/erpm_subcohorts.rds")
  for (k in names(x$assignments)) record("ERPM sub", k, x$assignments[[k]], role_other = "drawn")
} else message("No out/cache/erpm_subcohorts.rds: run inst/scripts/revision/00b_cache_subcohorts.R to include the sub-cohorts.")

# ---- output ---------------------------------------------------------------------------------
long <- if (length(rows)) do.call(rbind, rows) else
  data.frame(sample = character(0), analysis = character(0), run = character(0), role = character(0),
             n_iterations = integer(0), of_iterations = integer(0))
utils::write.csv(long, file.path(out_dir, "sample_usage_long.csv"), row.names = FALSE)
summ <- data.frame(sample = ids, stringsAsFactors = FALSE)
for (a in c("ERP", "ERPM", "ERPM sub")) {
  d <- long[long$analysis == a, , drop = FALSE]
  key <- gsub(" ", "_", a)
  summ[[paste0(key, "_runs")]] <- as.integer(table(factor(d$sample, levels = ids)))
  summ[[paste0(key, "_iterations")]] <- as.integer(tapply(d$n_iterations, factor(d$sample, levels = ids), sum, default = 0))
}
summ$ERP_anchor_in <- vapply(ids, function(s) paste(unique(long$run[long$sample == s & long$role == "anchor"]), collapse = "; "), character(1))
summ$used_anywhere <- rowSums(summ[, grep("_runs$", names(summ)), drop = FALSE]) > 0
utils::write.csv(summ, file.path(out_dir, "sample_usage_summary.csv"), row.names = FALSE)
cat(sprintf("\n%d of %d queried samples were used in at least one stored analysis; %d were not.\n",
            sum(summ$used_anywhere), length(ids), sum(!summ$used_anywhere)))
cat("Written:", file.path(out_dir, "sample_usage_long.csv"), "and", file.path(out_dir, "sample_usage_summary.csv"), "\n")
