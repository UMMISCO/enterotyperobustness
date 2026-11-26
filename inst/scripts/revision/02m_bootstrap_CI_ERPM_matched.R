#!/usr/bin/env Rscript
# ------------------------------------------------------------------------------
# 02m  Bootstrap confidence intervals for ERPM robustness, with the enterotypes
#      named by matching to the full cohort (Reviewer 1, major points 1 and 6)
#
# Self-contained: does not need scripts 00, 02 or 03b.
#   1. Reference: a DMM (K = 4, seed 314) fitted on the full cohort and named with
#      the Bacteroides-rank rule; its four centroids define Bact1, Bact2, Prevotella
#      and Ruminococcus.
#   2. Naming: every one of the 500 stored DMM fits of every ERPM fraction
#      (Conf*_TotalEnvironment.RData) is named by Hungarian matching of its component
#      centroids to the reference centroids (Jensen-Shannon distance), instead of the
#      per-fit Bacteroides-rank rule of the paper. The published (rank) names are
#      rebuilt from the stored maps for comparison only.
#   3. Robustness under the matched names, per cohort fraction and enterotype
#      (Fig. 3A), per core/variable status (3B), per enterotype pair (4A) and
#      pair x status (4B), as in script 02:
#        * BCa bootstrap over SAMPLES (primary),
#        * bootstrap over ITERATIONS (supplementary; resamples the 500 fits),
#        * the submitted /n ribbon and the correct /sqrt(n) ribbon.
#   4. Comparison with the published naming: per fraction, share of drawn-sample
#      labels identical, name -> component maps identical, consensus changes, and
#      mean robustness per enterotype under both namings.
#
# Inputs : mirror (ERPM environments, the TotalEnvironmentTable, the
#          samplesList_alluvials_*.rda core/variable lists), METACARDIS_DATA (the
#          full-cohort table for the reference fit).
# Outputs: out/02m_bootstrap_CI_matched/  fig3A_ci.csv fig3B_ci.csv fig4A_ci.csv
#          fig4B_ci.csv matching_by_fraction.csv rank_vs_matched_3A.csv,
#          Figure3A.pdf Figure3B.pdf Figure4A.pdf Figure4B.pdf CI_comparison.pdf
#          Figure3A_rank_vs_matched.pdf, summary.txt
# Caches : out/cache/reference_fit.rds (shared with scripts 03, 03b, 08),
#          out/cache/02m_matched/<file>.rds (one per fraction, resumable)
# Usage  : Rscript inst/scripts/revision/02m_bootstrap_CI_ERPM_matched.R [n_cores]
#          (fractions are named in parallel; each worker holds one environment and
#          its 500 fits, up to ~1 GB)
# ------------------------------------------------------------------------------
suppressMessages({ pkgload::load_all(".", quiet = TRUE); library(ggplot2) })
source("inst/scripts/metacardis_data.R"); source("inst/scripts/cache_utils.R")
args <- commandArgs(trailingOnly = TRUE); n_cores <- if (length(args)) as.integer(args[1]) else 4L
mirror <- Sys.getenv("ENTEROTYPES_MIRROR")
if (!nzchar(mirror) || !dir.exists(mirror)) stop("Set ENTEROTYPES_MIRROR to the directory holding the 2022 analyses (private, not distributed).")
conf_dir <- file.path(mirror, "analyses/2.Estimating_DMM/Article/Confidence")
fig <- file.path(mirror, "analyses/9.analyses_mars2026")
out <- "out/02m_bootstrap_CI_matched"; dir.create(out, showWarnings = FALSE, recursive = TRUE)
frac_cache_dir <- "out/cache/02m_matched"; dir.create(frac_cache_dir, showWarnings = FALSE, recursive = TRUE)
ent <- enterotype_names()                      # Bact1 Bact2 Prevotella Ruminococcus = codes 1..4
R_samples <- 2000; R_iter <- 200; seed <- 314
md <- load_metacardis_data(); A <- md$abundance

# ---- 1. Reference fit on the full cohort (rank-named centroids) -----------------------------
ref_file <- "out/cache/reference_fit.rds"
ref_manifest <- reference_fit_manifest(A, md)
ref <- cache_read(ref_file, ref_manifest)
if (is.null(ref)) {
  t0 <- Sys.time()
  ref_fit <- fit_dmm(A, K = 4, seed = 314, integerise = "trunc")
  ref <- reference_centroids(A, md$marker_features, md$richness, fit = ref_fit)
  attr(ref, "fit_time_min") <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  cache_write(ref, ref_file, ref_manifest)
}
ref_ann <- attr(ref, "annotation")
cat("reference fit on", nrow(A), "samples: components", paste(ref_ann$component_names, collapse = "/"),
    "| flags:", paste(names(ref_ann$flags)[unlist(ref_ann$flags)], collapse = ","), "\n")

# ---- 2. The ERPM fractions --------------------------------------------------------------------
files <- sort(list.files(conf_dir, pattern = "_TotalEnvironment\\.RData$"))
if (!length(files)) stop("No *_TotalEnvironment.RData in ", conf_dir)
# the hand-maintained reference table maps file -> fraction (file names are irregular), as in script 00
tab_file <- file.path(conf_dir, "TotalEnvironmentTable_21052024.txt")
frac_of <- if (file.exists(tab_file)) {
  tb <- utils::read.table(tab_file, sep = "\t", header = FALSE, quote = "", comment.char = "", stringsAsFactors = FALSE)
  stats::setNames(as.numeric(tb$V2) / 10, basename(tb$V1))
} else numeric(0)
cat(length(files), "environments;", sum(files %in% names(frac_of)), "mapped in the reference table (others: Percen of the environment)\n")

# ---- 3. Name every fit of a fraction by matching to the reference -----------------------------
fraction_manifest <- function(file) {
  fi <- file.info(file)
  cache_manifest(params = list(algorithm = "02m matched naming v1: Hungarian matching (JSD) of each stored fit to the full-cohort reference centroids, on Data_Used",
                               marker_features = md$marker_features),
                 inputs = list(file = basename(file), size = fi$size, mtime = format(fi$mtime, "%Y-%m-%d %H:%M:%S"),
                               reference = ref[, , drop = FALSE]))
}
name_fraction <- function(key) {
  file <- file.path(conf_dir, key); cf <- file.path(frac_cache_dir, sub("\\.RData$", ".rds", key))
  man <- fraction_manifest(file)
  hit <- suppressMessages(cache_read(cf, man)); if (!is.null(hit)) return(hit)
  t0 <- Sys.time()
  env <- new.env(); load(file, envir = env)
  miss <- setdiff(c("result", "EachIterationFinalEnterotypes", "Data_Used"), ls(env))
  if (length(miss)) stop("not an ERPM environment (missing ", paste(miss, collapse = ", "), ")")
  fits <- env$result; maps <- env$EachIterationFinalEnterotypes; X <- env$Data_Used
  n_iter <- length(fits)
  if (length(maps) != n_iter) stop("inconsistent iteration counts")
  # integer codes 1..4 = ent, NA = not drawn
  matched <- matrix(NA_integer_, nrow(X), n_iter, dimnames = list(rownames(X), paste0("iter", seq_len(n_iter))))
  rank <- matched
  it <- vector("list", n_iter)
  for (j in seq_len(n_iter)) {
    fit <- fits[[j]]; ids <- rownames(dmm_posterior(fit)); comp <- dmm_assign(fit)
    if (anyDuplicated(ids)) stop("iteration ", j, ": duplicated samples (ERPM draws are without replacement)")
    am <- annotate_clusters(fit, X[ids, , drop = FALSE], md$marker_features, method = "match", reference = ref)
    matched[ids, j] <- match(am$component_names[comp], ent)
    map <- unlist(maps[[j]])[ent]               # published (rank) naming, as stored in 2022
    rank_names <- character(4); rank_names[map] <- names(map)
    rank[ids, j] <- match(rank_names[comp], ent)
    it[[j]] <- data.frame(iteration = j, map_identical = identical(unname(map), unname(am$map[ent])),
                          label_agreement = mean(matched[ids, j] == rank[ids, j]),
                          matching_cost = am$gap$matching_cost, matching_margin = am$gap$matching_margin_min,
                          bact_gap_relative = am$gap$bact_gap_relative)
  }
  frac <- if (key %in% names(frac_of)) frac_of[[key]] else if (!is.null(env$Percen)) env$Percen else NA_real_
  res <- list(file = key, fraction = frac, matched = matched, rank = rank, iterations = do.call(rbind, it),
              minutes = as.numeric(difftime(Sys.time(), t0, units = "mins")))
  cache_write(res, cf, man)
  rm(env, fits); invisible(gc())
  res
}
t0 <- Sys.time()
run_one <- function(k) tryCatch(name_fraction(k), error = function(e) structure(conditionMessage(e), class = "fraction_error"))
named <- if (n_cores > 1 && .Platform$OS.type == "unix") {
  parallel::mclapply(files, run_one, mc.cores = n_cores, mc.preschedule = FALSE)
} else lapply(files, run_one)
names(named) <- files
failed <- vapply(named, function(x) inherits(x, "fraction_error") || is.null(x), logical(1))
skipped <- data.frame(file = names(named)[failed],
                      reason = vapply(named[failed], function(x) if (is.null(x)) "no result (worker died?)" else as.character(x), character(1)),
                      stringsAsFactors = FALSE)
if (nrow(skipped)) {
  warning(nrow(skipped), " fraction(s) skipped, naming failed:\n", paste(sprintf("  %s: %s", skipped$file, skipped$reason), collapse = "\n"), call. = FALSE)
  write.csv(skipped, file.path(out, "skipped_fractions.csv"), row.names = FALSE)
} else unlink(file.path(out, "skipped_fractions.csv"))   # no stale list from an earlier run
named <- named[!failed]
if (!length(named)) stop("naming failed for every fraction.")
fractions <- data.frame(file = names(named), fraction = vapply(named, `[[`, numeric(1), "fraction"),
                        n_samples = vapply(named, function(x) nrow(x$matched), integer(1)),
                        n_iter = vapply(named, function(x) ncol(x$matched), integer(1)), stringsAsFactors = FALSE)
if (anyNA(fractions$fraction)) stop("no fraction known for: ", paste(fractions$file[is.na(fractions$fraction)], collapse = ", "))
fractions <- fractions[order(fractions$fraction), ]
cat(sprintf("%d fractions named by matching in %.1f min (%.2f to %.2f)\n", nrow(fractions),
            as.numeric(difftime(Sys.time(), t0, units = "mins")), min(fractions$fraction), max(fractions$fraction)))

# ---- 4. Summaries on the integer-coded assignment matrices -----------------------------------
freq_int <- function(m) {                      # samples x 4 frequencies over iterations drawn
  nd <- rowSums(!is.na(m))
  f <- vapply(1:4, function(k) rowSums(m == k, na.rm = TRUE) / nd, numeric(nrow(m)))
  f <- matrix(f, nrow(m), 4, dimnames = list(rownames(m), ent)); f[nd == 0, ] <- NA; attr(f, "n_drawn") <- nd; f
}
consensus <- function(f, seed = 314) {         # consensus enterotype + robustness, ties seeded
  am <- argmax_rows(f, seed = seed)
  data.frame(sample = rownames(f), enterotype = ent[am$index], robustness = f[cbind(seq_len(nrow(f)), am$index)],
             tie = am$tie, stringsAsFactors = FALSE)[!is.na(am$index), ]
}

# ---- 5. Core / variable lists of the paper (union over the three anchors) --------------------
# NB: these lists come from the ERP experiments under the published (rank) naming. A sample enters
# a core/variable group of enterotype e here only if its matched consensus at that fraction is e.
status_of <- load_published_core_variable(fig)$table[, c("sample", "enterotype", "status")]
status_of <- status_of[!duplicated(status_of[, c("sample", "enterotype")]), ]
cat("core/variable entries:", table(status_of$status), "(", length(unique(status_of$sample)), "unique samples )\n")

# ---- 6. Per fraction: robustness by enterotype, status and pair (matched naming) -------------
pairs_list <- list(comb1 = list(c("Bact1", "Bact2"), c("Prevotella", "Ruminococcus")),
                   comb2 = list(c("Bact2", "Ruminococcus"), c("Bact1", "Prevotella")),
                   comb3 = list(c("Prevotella", "Bact2"), c("Bact1", "Ruminococcus")))
ci_row <- function(x, label) {
  b <- bootstrap_ci(x, R = R_samples, type = "bca", seed = seed); p <- bootstrap_ci(x, R = R_samples, type = "percentile", seed = seed)
  ln <- normal_ci(x, "n"); ls <- normal_ci(x, "sqrt_n")
  cbind(label, data.frame(n = length(x), mean = mean(x), sd = stats::sd(x), bca_lower = b[["lower"]], bca_upper = b[["upper"]],
                          perc_lower = p[["lower"]], perc_upper = p[["upper"]],
                          submitted_n_lower = ln[["lower"]], submitted_n_upper = ln[["upper"]],
                          sqrt_n_lower = ls[["lower"]], sqrt_n_upper = ls[["upper"]]))
}
res3A <- res3B <- res4A <- res4B <- list(); iter_boot <- list(); cmp_rows <- list(); match_rows <- list()
t0 <- Sys.time()
for (key in fractions$file) {
  Q <- fractions$fraction[fractions$file == key]
  m <- named[[key]]$matched
  f <- freq_int(m); cs <- consensus(f)
  # comparison with the published naming (same fits, rank names)
  cs_rank <- consensus(freq_int(named[[key]]$rank))
  it <- named[[key]]$iterations
  common <- intersect(cs$sample, cs_rank$sample)
  match_rows[[key]] <- data.frame(fraction = Q, n_iter = nrow(it), map_identical = mean(it$map_identical),
    label_agreement_mean = mean(it$label_agreement), label_agreement_min = min(it$label_agreement),
    matching_margin_median = stats::median(it$matching_margin), matching_margin_negative = mean(it$matching_margin < 0),
    n_samples = length(common),
    consensus_changed = sum(cs$enterotype[match(common, cs$sample)] != cs_rank$enterotype[match(common, cs_rank$sample)]))
  cmp_rows[[key]] <- do.call(rbind, lapply(ent, function(e) data.frame(fraction = Q, group = e,
    n_rank = sum(cs_rank$enterotype == e), mean_rank = mean(cs_rank$robustness[cs_rank$enterotype == e]),
    n_matched = sum(cs$enterotype == e), mean_matched = mean(cs$robustness[cs$enterotype == e]))))
  # 3A: by enterotype
  res3A[[key]] <- do.call(rbind, lapply(ent, function(e) {
    x <- cs$robustness[cs$enterotype == e]
    if (length(x) >= 3) ci_row(x, data.frame(fraction = Q, group = e)) else NULL
  }))
  # 3B: by enterotype x status (all / core / variable)
  res3B[[key]] <- do.call(rbind, lapply(ent, function(e) {
    x_all <- cs$robustness[cs$enterotype == e]
    rows <- list(if (length(x_all) >= 3) ci_row(x_all, data.frame(fraction = Q, group = "all", facet = e)))
    for (st in c("core", "variable")) {
      ids <- status_of$sample[status_of$enterotype == e & status_of$status == st]
      x <- cs$robustness[cs$enterotype == e & cs$sample %in% ids]
      if (length(x) >= 3) rows[[st]] <- ci_row(x, data.frame(fraction = Q, group = st, facet = e))
    }
    do.call(rbind, rows)
  }))
  # 4A / 4B: pairs, algorithm A
  for (cb in names(pairs_list)) {
    mp <- merge_pairs(f[!is.na(f[, 1]), ], pairs = pairs_list[[cb]], method = "A", seed = seed)
    for (pr in unique(mp$pair)) {
      x <- mp$value[mp$pair == pr]
      if (length(x) >= 3) res4A[[paste(key, cb, pr)]] <- ci_row(x, data.frame(fraction = Q, combination = cb, group = pr))
      if (cb == "comb1") for (st in c("core", "variable")) {
        ids <- status_of$sample[status_of$status == st & status_of$enterotype %in% pairs_list[[cb]][[which(vapply(pairs_list[[cb]], function(z) paste(z, collapse = "") == pr, logical(1)))]]]
        xs <- mp$value[mp$pair == pr & mp$sample %in% ids]
        if (length(xs) >= 3) res4B[[paste(key, pr, st)]] <- ci_row(xs, data.frame(fraction = Q, group = st, facet = pr))
      }
    }
  }
  # bootstrap over iterations: resample the fits, recompute consensus + mean robustness per enterotype
  set.seed(seed)
  bi <- replicate(R_iter, {
    mb <- m[, sample.int(ncol(m), replace = TRUE)]
    fb <- freq_int(mb); cb <- consensus(fb, seed = NULL)
    vapply(ent, function(e) mean(cb$robustness[cb$enterotype == e]), numeric(1))
  })
  iter_boot[[key]] <- data.frame(fraction = Q, group = ent, iter_lower = apply(bi, 1, stats::quantile, 0.025, na.rm = TRUE),
                                 iter_upper = apply(bi, 1, stats::quantile, 0.975, na.rm = TRUE), row.names = NULL)
  cat(sprintf("Q=%.2f done: labels identical %.3f, consensus changed %d / %d (%.1f min)\n", Q,
              match_rows[[key]]$label_agreement_mean, match_rows[[key]]$consensus_changed, match_rows[[key]]$n_samples,
              as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
res3A <- do.call(rbind, res3A); res3B <- do.call(rbind, res3B); res4A <- do.call(rbind, res4A); res4B <- do.call(rbind, res4B)
iter_boot <- do.call(rbind, iter_boot); cmp3A <- do.call(rbind, cmp_rows); matching <- do.call(rbind, match_rows)
res3A <- merge(res3A, iter_boot, by = c("fraction", "group"), all.x = TRUE)
for (nm in c("res3A", "res3B", "res4A", "res4B", "cmp3A")) { d <- get(nm); d <- d[order(d$fraction, d$group), ]; rownames(d) <- NULL; assign(nm, d) }
rownames(matching) <- NULL
write.csv(res3A, file.path(out, "fig3A_ci.csv"), row.names = FALSE); write.csv(res3B, file.path(out, "fig3B_ci.csv"), row.names = FALSE)
write.csv(res4A, file.path(out, "fig4A_ci.csv"), row.names = FALSE); write.csv(res4B, file.path(out, "fig4B_ci.csv"), row.names = FALSE)
write.csv(matching, file.path(out, "matching_by_fraction.csv"), row.names = FALSE)
write.csv(cmp3A, file.path(out, "rank_vs_matched_3A.csv"), row.names = FALSE)

# ---- 7. Figures -------------------------------------------------------------------------------
band <- function(d, lo, hi) { d$lower <- d[[lo]]; d$upper <- d[[hi]]; d }
tag <- " (enterotypes matched to the full cohort)"
ggsave(file.path(out, "Figure3A.pdf"), plot_robustness(band(res3A, "bca_lower", "bca_upper")) +
         labs(title = paste0("Figure 3A: mean robustness by enterotype, BCa bootstrap over samples (95%)", tag)), width = 8, height = 5)
ggsave(file.path(out, "Figure3B.pdf"), plot_robustness(band(res3B, "bca_lower", "bca_upper"),
         colours = c(all = "grey40", core = "#1b9e77", variable = "#d95f02")) +
         labs(title = paste0("Figure 3B: core vs variable, BCa bootstrap over samples (95%)", tag)), width = 14, height = 4.5)
p4 <- band(res4A, "bca_lower", "bca_upper"); p4$facet <- p4$combination
ggsave(file.path(out, "Figure4A.pdf"), plot_robustness(p4) +
         labs(title = paste0("Figure 4A: pairwise groupings (algorithm A), BCa bootstrap (95%)", tag)), width = 14, height = 4.5)
ggsave(file.path(out, "Figure4B.pdf"), plot_robustness(band(res4B, "bca_lower", "bca_upper"),
         colours = c(core = "#1b9e77", variable = "#d95f02")) +
         labs(title = paste0("Figure 4B: trade-off pairs, core vs variable, BCa bootstrap (95%)", tag)), width = 10, height = 4.5)
cmp <- rbind(
  cbind(kind = "submitted: 1.96 sd / n", band(res3A, "submitted_n_lower", "submitted_n_upper")),
  cbind(kind = "normal: 1.96 sd / sqrt(n)", band(res3A, "sqrt_n_lower", "sqrt_n_upper")),
  cbind(kind = "BCa bootstrap over samples", band(res3A, "bca_lower", "bca_upper")),
  cbind(kind = "bootstrap over iterations", band(res3A, "iter_lower", "iter_upper")))
cmp$facet <- factor(cmp$kind, levels = unique(cmp$kind))
ggsave(file.path(out, "CI_comparison.pdf"), plot_robustness(cmp) +
         labs(title = paste0("Figure 3A under four interval definitions", tag)), width = 16, height = 4.5)
# published vs matched naming: mean robustness per enterotype (BCa ribbon of the matched naming)
rv <- rbind(data.frame(fraction = cmp3A$fraction, group = cmp3A$group, naming = "published (Bacteroides rank)", mean = cmp3A$mean_rank),
            data.frame(fraction = cmp3A$fraction, group = cmp3A$group, naming = "matched to the full cohort", mean = cmp3A$mean_matched))
ggsave(file.path(out, "Figure3A_rank_vs_matched.pdf"),
  ggplot(rv, aes(fraction, mean, colour = naming)) +
    geom_ribbon(data = res3A, aes(x = fraction, ymin = bca_lower, ymax = bca_upper), inherit.aes = FALSE, fill = "grey70", alpha = 0.4) +
    geom_line() + facet_wrap(~group, nrow = 1) + scale_colour_manual(values = c(`published (Bacteroides rank)` = "grey30", `matched to the full cohort` = "#d95f02")) +
    labs(x = "cohort fraction Q", y = "mean robustness", colour = NULL,
         title = "Figure 3A: published vs matched naming of the same 500 fits per fraction (ribbon: BCa 95%, matched)") +
    theme_bw() + theme(legend.position = "bottom"), width = 14, height = 4.5)

# ---- 8. Summary -------------------------------------------------------------------------------
sink(file.path(out, "summary.txt"))
cat("02m  Bootstrap CIs with enterotypes matched to the full cohort, run", format(Sys.time()), "\n")
fit_min <- attr(ref, "fit_time_min"); if (is.null(fit_min)) fit_min <- NA_real_
cat(sprintf("reference fit: %d samples, K = 4, seed 314, %.1f min; components %s\n", nrow(A), fit_min, paste(ref_ann$component_names, collapse = "/")))
cat(sprintf("%d fractions; %d sample-bootstrap replicates (BCa); %d iteration-bootstrap replicates\n", nrow(fractions), R_samples, R_iter))
if (nrow(skipped)) {
  cat(sprintf("SKIPPED %d fraction(s), naming failed (see skipped_fractions.csv):\n", nrow(skipped)))
  cat(sprintf("  %s: %s\n", skipped$file, skipped$reason), sep = "")
}
cat("\n")
cat("Matched vs published naming of the same fits, per fraction (map_identical and label_agreement: means over iterations;\n",
    "matching_margin_negative: share of fits where a component is closer to another reference centroid than to its own):\n")
print(matching, row.names = FALSE, digits = 3)
cat("\nMean robustness per enterotype, published vs matched naming (median over fractions of the difference matched - published):\n")
cmp3A$d_mean <- cmp3A$mean_matched - cmp3A$mean_rank; cmp3A$d_n <- cmp3A$n_matched - cmp3A$n_rank
print(aggregate(cbind(d_mean, d_n) ~ group, cmp3A, stats::median), row.names = FALSE, digits = 3)
w <- res3A; w$submitted <- w$submitted_n_upper - w$submitted_n_lower; w$sqrt_n <- w$sqrt_n_upper - w$sqrt_n_lower
w$bca <- w$bca_upper - w$bca_lower; w$iter <- w$iter_upper - w$iter_lower
cat("\nInterval widths (median over fractions) by enterotype:\n")
print(aggregate(cbind(submitted, sqrt_n, bca, iter) ~ group, w, stats::median), row.names = FALSE)
cat(sprintf("\nmedian ratio sqrt(n)/submitted width = %.1f ; BCa upper bound > 1 in %d cells (submitted: %d cells above 1)\n",
            stats::median(w$sqrt_n / w$submitted), sum(w$bca_upper > 1), sum(w$submitted_n_upper > 1)))
cat("\nNote: the sample bootstrap describes the between-sample spread conditional on the 500 fits; the iteration bootstrap describes\n",
    "the Monte-Carlo variability of the procedure conditional on the samples. Neither propagates both sources at once; report them as such.\n",
    "The core/variable lists are those of the paper (ERP experiments, published naming).\n")
cat("\nFirst fraction at which every enterotype's BCa lower bound exceeds 0.95:\n")
q95 <- aggregate(bca_lower ~ fraction, res3A, min); cat("  Q =", q95$fraction[which(q95$bca_lower > 0.95)[1]], "\n")
cat("\nSession:\n"); print(sessionInfo())
sink()
cat(readLines(file.path(out, "summary.txt"), n = 40), sep = "\n")
