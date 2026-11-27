#!/usr/bin/env Rscript
# ------------------------------------------------------------------------------
# 12  Isolating composition: own-group ERP condition vs a stratified complement
#
# For each anchor set (healthy 142, T2D metformin+ 226, obese 209), a new ERP
# condition keeps the same anchors but draws the complementary samples (86, 135
# or 125, as in the own-group condition) by stratified random sampling from the
# REST OF THE COHORT (every sample with a clinical group, minus the anchors), as
# ERPM draws its fractions: class proportions of the rest of the cohort kept,
# exactly n samples per draw (largest-remainder quotas, stratified_subsample(size =)),
# seeds 1:500, DMM seed 314, truncation, K = 4. Only the composition of the
# complement differs from the own-group condition (same anchors, same complement
# size, same seeds), so the comparison own-group vs stratified isolates the effect
# of clustering the anchors with their own group rather than with a cohort-like mix.
#
# Both conditions are named twice: with the published Bacteroides-rank rule and by
# matching to the full-cohort reference fit (the own-group fits are the stored
# 2022 fits, re-annotated as in script 03).
#
# Per anchor set and naming:
#   * per anchor: assignment frequencies, consensus enterotype, robustness and
#     entropy under both conditions;
#   * tests with anchors as blocks: permutation Chi-square (within-anchor
#     permutation of the two labels), McNemar per enterotype (Cochran's Q with two
#     conditions), paired Wilcoxon on entropy and on robustness;
#   * transitions of the consensus enterotype, prevalences, and changes by the
#     published core/variable status;
#   * context (rank naming): every published ERP condition of the anchor set
#     against the stratified condition, to see whether the own-group shift stands out.
#
# Inputs : METACARDIS_DATA (master table, clinical groups, richness), mirror (the
#          2022 ERP experiments, core/variable lists)
# Outputs: out/12_erp_stratified/  anchors.csv composition.csv tests.csv
#          transitions.csv prevalence.csv context.csv permutation_cells.csv
#          robustness_mean_sd.csv, prevalence.pdf transitions.pdf entropy.pdf
#          context.pdf summary_plot.pdf, summary.txt
# Caches : out/cache/reference_fit.rds (shared with 02m, 03, 08),
#          out/cache/12_erp_stratified_<anchor set>.rds
# Usage  : Rscript inst/scripts/revision/12_erp_stratified_complement.R [n_cores]
# ------------------------------------------------------------------------------
suppressMessages({ pkgload::load_all(".", quiet = TRUE); library(ggplot2) })
source("inst/scripts/metacardis_data.R"); source("inst/scripts/cache_utils.R")
args <- commandArgs(trailingOnly = TRUE); n_cores <- if (length(args)) as.integer(args[1]) else 8L
mirror <- Sys.getenv("ENTEROTYPES_MIRROR")
if (!nzchar(mirror) || !dir.exists(mirror)) stop("Set ENTEROTYPES_MIRROR to the directory holding the 2022 analyses (private, not distributed).")
exp_dir <- file.path(mirror, "analyses/2.Estimating_DMM/Article/Experiments")
fig <- file.path(mirror, "analyses/9.analyses_mars2026")
out <- "out/12_erp_stratified"; dir.create(out, showWarnings = FALSE, recursive = TRUE); dir.create("out/cache", showWarnings = FALSE)
ent <- enterotype_names(); seed <- 314; n_perm <- 9999
md <- load_metacardis_data(); A <- md$abundance

# ---- 1. Reference fit on the full cohort (for the matched naming) ----------------------------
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
cat("reference fit:", paste(attr(ref, "annotation")$component_names, collapse = "/"), "\n")

# ---- 2. Clinical groups of the cohort (strata, as in ERPM) ----------------------------------
groups <- md$groups[!is.na(md$groups) & nzchar(md$groups)]      # bioclinical row order, as ERPM
groups <- groups[names(groups) %in% rownames(A)]
n_nogroup <- nrow(A) - length(groups)
cat(length(groups), "samples with a clinical group;", n_nogroup, "without (never drawn in the stratified condition)\n")
status_tab <- load_published_core_variable(fig)$table

anchor_sets <- data.frame(anchor_set = c("healthy", "t2d", "obese"),
                          own = c("Healthy-Healthy", "DiabeticsT-DiabeticsT", "Obese-Obese"),
                          prefix = c("Healthy", "DiabeticsT", "Obese"), stringsAsFactors = FALSE)

# name every fit of a list by matching to the reference; returns a samples x iterations character matrix
matched_labels <- function(fits, all_ids) {
  m <- matrix(NA_character_, length(all_ids), length(fits), dimnames = list(all_ids, paste0("iter", seq_along(fits))))
  for (j in seq_along(fits)) {
    fit <- fits[[j]]; ids <- rownames(dmm_posterior(fit))
    u <- union_counts(A, ids)
    am <- annotate_clusters(fit, u$counts, md$marker_features, method = "match", reference = ref)
    m[u$ids_unique, j] <- am$component_names[dmm_assign(fit)][u$keep]
  }
  m
}

# ---- 3. Per anchor set: own-group (stored) and stratified (new) conditions ---------------------
runs <- list(); comp_rows <- list()
for (k in seq_len(nrow(anchor_sets))) {
  aset <- anchor_sets$anchor_set[k]; own_lab <- anchor_sets$own[k]
  t0 <- Sys.time()
  legacy_files <- {
    tab <- legacy_erp_experiments(); d <- file.path(exp_dir, tab$folder[tab$label == own_lab])
    sort(list.files(d, pattern = paste0("^", own_lab, "[_i]"), full.names = TRUE))
  }
  fi <- file.info(legacy_files)
  cache_file <- file.path("out/cache", paste0("12_erp_stratified_", aset, ".rds"))
  # the anchors, the complement size and the own-group labels are those of the stored 2022 files (fingerprinted)
  manifest <- cache_manifest(
    params = list(algorithm = "12 stratified complement v1: erp(strata = clinical group, size = n_complementary), rank + match naming",
                  own = own_lab, iteration_seeds = "1:n_iter", dmm_seed = 314, integerise = "trunc", K = 4),
    inputs = list(A = A, groups = groups, richness = md$richness, reference = ref[, , drop = FALSE],
                  legacy = list(files = basename(legacy_files), size = fi$size, mtime = format(fi$mtime, "%Y-%m-%d %H:%M:%S"))))
  res <- cache_read(cache_file, manifest)
  if (is.null(res)) {
    # own-group: stored 2022 fits, published rank names + matched names
    legacy <- read_legacy_erp(exp_dir, own_lab, keep_fits = TRUE)
    anchors <- legacy$samples$anchors; own_pool <- legacy$samples$complementary
    n_comp <- length(legacy$index[[1]]); n_iter <- ncol(legacy$assignments)
    stopifnot(all(anchors %in% rownames(A)))
    rest <- setdiff(names(groups), anchors); strata <- groups[rest]
    own_rank <- legacy$assignments[anchors, , drop = FALSE]
    own_matched <- matched_labels(legacy$fits, rownames(legacy$assignments))[anchors, , drop = FALSE]
    rm(legacy); invisible(gc())
    # stratified complement: new fits, rank names (built in) + matched names
    r <- erp(A, anchors, rest, n_complementary = n_comp, n_iter = n_iter, marker_features = md$marker_features,
             diversity = md$richness, K = 4, iteration_seeds = seq_len(n_iter), dmm_seed = 314, replace = "never",
             annotate = "rank", integerise = "trunc", n_cores = n_cores, keep_fits = TRUE, verbose = FALSE, strata = strata)
    str_rank <- r$assignments[anchors, , drop = FALSE]
    str_matched <- matched_labels(r$fits, rownames(r$assignments))[anchors, , drop = FALSE]
    lv <- r$params$strata_order
    drawn_classes <- t(vapply(r$index, function(ix) as.vector(table(factor(strata[rest[ix]], levels = lv))), numeric(length(lv))))
    colnames(drawn_classes) <- lv
    res <- list(anchors = anchors, own_pool = own_pool, n_comp = n_comp, n_iter = n_iter,
                labels = list(rank = list(own = own_rank, stratified = str_rank),
                              matched = list(own = own_matched, stratified = str_matched)),
                drawn_classes = drawn_classes, flags = r$flags, gap = r$gap,
                minutes = as.numeric(difftime(Sys.time(), t0, units = "mins")))
    cache_write(res, cache_file, manifest)
    rm(r); invisible(gc())
  }
  runs[[aset]] <- res
  anchors <- res$anchors; own_pool <- res$own_pool; n_comp <- res$n_comp; n_iter <- res$n_iter
  rest <- setdiff(names(groups), anchors)
  # composition of the complement: own-group pool, rest of the cohort, mean of the stratified draws, anchors
  lv <- colnames(res$drawn_classes)
  prop <- function(ids) as.vector(table(factor(groups[ids], levels = lv))) / length(ids)
  comp_rows[[aset]] <- data.frame(anchor_set = aset, group = lv,
    anchors = prop(anchors), own_pool = prop(own_pool), rest_of_cohort = prop(rest),
    stratified_draws = colMeans(res$drawn_classes) / n_comp,
    stratified_draws_min = apply(res$drawn_classes, 2, min), stratified_draws_max = apply(res$drawn_classes, 2, max))
  cat(sprintf("%-7s %d anchors, %d complementary per draw (own pool %d, rest of cohort %d), %d iterations, %.1f min\n",
              aset, length(anchors), n_comp, length(own_pool), length(rest), n_iter, res$minutes))
}
composition <- do.call(rbind, comp_rows); rownames(composition) <- NULL
write.csv(composition, file.path(out, "composition.csv"), row.names = FALSE)

# ---- 4. Own-group vs stratified, per anchor set and naming ------------------------------------
anchor_rows <- list(); test_rows <- list(); trans_rows <- list(); prev_rows <- list(); cell_rows <- list()
for (aset in names(runs)) for (naming in c("rank", "matched")) {
  res <- runs[[aset]]; L <- res$labels[[naming]]; anchors <- res$anchors
  f_own <- assignment_frequency(L$own); f_str <- assignment_frequency(L$stratified)
  c_own <- robustness(f_own, seed = seed); c_str <- robustness(f_str, seed = seed)
  h_own <- assignment_entropy(f_own); h_str <- assignment_entropy(f_str)
  st <- status_tab[status_tab$anchor_set == aset, ]
  a <- data.frame(anchor_set = aset, naming = naming, sample = anchors,
                  consensus_own = c_own$enterotype, consensus_stratified = c_str$enterotype,
                  robustness_own = c_own$robustness, robustness_stratified = c_str$robustness,
                  entropy_own = h_own, entropy_stratified = h_str,
                  max_abs_dfreq = apply(abs(f_own - f_str), 1, max),
                  stats::setNames(as.data.frame(f_own), paste0("own_", ent)),
                  stats::setNames(as.data.frame(f_str), paste0("stratified_", ent)),
                  status_published = ifelse(anchors %in% st$sample[st$status == "variable"], "variable",
                                            ifelse(anchors %in% st$sample[st$status == "core"], "core", "unclassified")),
                  stringsAsFactors = FALSE, row.names = NULL)
  a$changed <- a$consensus_own != a$consensus_stratified
  anchor_rows[[paste(aset, naming)]] <- a
  lab <- cbind(own = a$consensus_own, stratified = a$consensus_stratified)
  pt <- anchor_permutation_test(lab, n_perm = n_perm, seed = seed)
  cell_rows[[paste(aset, naming)]] <- cbind(anchor_set = aset, naming = naming, n = pt$n, n_perm = pt$n_perm,
                                            statistic = pt$statistic, p_global = pt$p, pt$cells)
  mc <- do.call(rbind, lapply(ent, function(e) { q <- cochran_q_test(lab, e)
    data.frame(test = paste("McNemar", e), statistic = q$test$statistic, p = q$pairwise$p,
               own = 100 * q$prevalence[["own"]], stratified = 100 * q$prevalence[["stratified"]]) }))
  mc$p_adj <- stats::p.adjust(mc$p, "BH")
  wx <- function(x, y) { d <- x - y; if (all(d == 0)) return(c(NA, 1)); w <- stats::wilcox.test(x, y, paired = TRUE, exact = FALSE); c(w$statistic, w$p.value) }
  we <- wx(a$entropy_stratified, a$entropy_own); wr <- wx(a$robustness_stratified, a$robustness_own)
  test_rows[[paste(aset, naming)]] <- cbind(anchor_set = aset, naming = naming, n = nrow(a), rbind(
    data.frame(test = "permutation Chi-square (anchors as blocks)", statistic = pt$statistic, p = pt$p, own = NA, stratified = NA, p_adj = pt$p),
    mc,
    data.frame(test = "paired Wilcoxon entropy (stratified - own)", statistic = we[1], p = we[2],
               own = stats::median(a$entropy_own), stratified = stats::median(a$entropy_stratified), p_adj = we[2]),
    data.frame(test = "paired Wilcoxon robustness (stratified - own)", statistic = wr[1], p = wr[2],
               own = stats::median(a$robustness_own), stratified = stats::median(a$robustness_stratified), p_adj = wr[2])))
  tr <- as.data.frame(table(own = factor(a$consensus_own, ent), stratified = factor(a$consensus_stratified, ent)))
  trans_rows[[paste(aset, naming)]] <- cbind(anchor_set = aset, naming = naming, tr)
  prev_rows[[paste(aset, naming)]] <- data.frame(anchor_set = aset, naming = naming, enterotype = ent,
    own = as.vector(100 * table(factor(a$consensus_own, ent)) / nrow(a)),
    stratified = as.vector(100 * table(factor(a$consensus_stratified, ent)) / nrow(a)))
}
bind <- function(l) { d <- do.call(rbind, l); rownames(d) <- NULL; d }
anchors_df <- bind(anchor_rows); tests <- bind(test_rows); trans <- bind(trans_rows); prev <- bind(prev_rows)
cells <- bind(cell_rows)
write.csv(anchors_df, file.path(out, "anchors.csv"), row.names = FALSE)
write.csv(tests, file.path(out, "tests.csv"), row.names = FALSE)
write.csv(trans, file.path(out, "transitions.csv"), row.names = FALSE)
write.csv(prev, file.path(out, "prevalence.csv"), row.names = FALSE)
write.csv(cells, file.path(out, "permutation_cells.csv"), row.names = FALSE)

# ---- 5. Context: every published ERP condition of the anchor set vs the stratified condition (rank) --
exps <- legacy_erp_experiments()
context <- do.call(rbind, lapply(seq_len(nrow(anchor_sets)), function(k) {
  aset <- anchor_sets$anchor_set[k]; res <- runs[[aset]]; anchors <- res$anchors
  c_str <- robustness(assignment_frequency(res$labels$rank$stratified), seed = seed)
  labs <- exps$label[sub("-.*", "", exps$label) == anchor_sets$prefix[k]]
  do.call(rbind, lapply(labs, function(lab) {
    a <- if (lab == anchor_sets$own[k]) res$labels$rank$own else
      tryCatch(read_legacy_erp(exp_dir, lab, keep_fits = FALSE)$assignments[anchors, , drop = FALSE],
               error = function(e) { message("context: skip ", lab, ": ", conditionMessage(e)); NULL })
    if (is.null(a)) return(NULL)
    f <- assignment_frequency(a); c_l <- robustness(f, seed = seed)
    f_s <- assignment_frequency(res$labels$rank$stratified)
    data.frame(anchor_set = aset, condition = lab, own_group = lab == anchor_sets$own[k],
               consensus_changed_vs_stratified = sum(c_l$enterotype != c_str$enterotype), n_anchors = length(anchors),
               mean_abs_dfreq_vs_stratified = mean(apply(abs(f - f_s), 1, max)),
               median_entropy = stats::median(assignment_entropy(f)))
  }))
}))
write.csv(context, file.path(out, "context.csv"), row.names = FALSE)

# ---- 6. Figures -----------------------------------------------------------------------------------
cond_cols <- c(own = "grey45", stratified = "#d95f02")
as_lv <- function(d) { d$anchor_set <- factor(d$anchor_set, anchor_sets$anchor_set); d }   # healthy, t2d, obese
prev <- as_lv(prev); trans <- as_lv(trans); anchors_df <- as_lv(anchors_df); context <- as_lv(context)
pl <- rbind(cbind(prev[, 1:3], condition = "own", prevalence = prev$own), cbind(prev[, 1:3], condition = "stratified", prevalence = prev$stratified))
pl$enterotype <- factor(pl$enterotype, ent); pl$naming <- factor(pl$naming, c("rank", "matched"))
ggsave(file.path(out, "prevalence.pdf"),
  ggplot(pl, aes(enterotype, prevalence, fill = condition)) + geom_col(position = "dodge") +
    facet_grid(naming ~ anchor_set) + scale_fill_manual(values = cond_cols) +
    labs(x = NULL, y = "anchors with this consensus enterotype (%)", fill = "complement",
         title = "Consensus enterotype of the anchors: own-group complement vs stratified complement from the rest of the cohort") +
    theme_bw(), width = 12, height = 6)
trans$naming <- factor(trans$naming, c("rank", "matched"))
ggsave(file.path(out, "transitions.pdf"),
  ggplot(trans, aes(stratified, own, fill = Freq)) + geom_tile(colour = "white") + geom_text(aes(label = Freq), size = 3) +
    facet_grid(naming ~ anchor_set) + scale_fill_gradient(low = "white", high = "#d95f02") +
    labs(x = "consensus, stratified complement", y = "consensus, own-group complement", fill = "anchors",
         title = "Consensus enterotype transitions of the anchors (diagonal: unchanged)") +
    theme_bw() + theme(axis.text.x = element_text(angle = 30, hjust = 1)), width = 12, height = 7)
el <- rbind(data.frame(anchors_df[, c("anchor_set", "naming", "sample", "status_published")], condition = "own", entropy = anchors_df$entropy_own),
            data.frame(anchors_df[, c("anchor_set", "naming", "sample", "status_published")], condition = "stratified", entropy = anchors_df$entropy_stratified))
el$naming <- factor(el$naming, c("rank", "matched"))
ggsave(file.path(out, "entropy.pdf"),
  ggplot(el, aes(condition, entropy)) + geom_line(aes(group = sample), colour = "grey80", linewidth = 0.2) +
    geom_boxplot(aes(fill = condition), width = 0.4, outlier.size = 0.4) + facet_grid(naming ~ anchor_set) +
    scale_fill_manual(values = cond_cols, guide = "none") +
    labs(x = "complement", y = "assignment entropy of the anchor", title = "Anchor entropy, own-group vs stratified complement (lines: same anchor)") +
    theme_bw(), width = 10, height = 7)
ggsave(file.path(out, "context.pdf"),
  ggplot(context, aes(consensus_changed_vs_stratified / n_anchors * 100, reorder(condition, consensus_changed_vs_stratified), colour = own_group)) +
    geom_point(size = 2.5) + facet_grid(anchor_set ~ ., scales = "free_y", space = "free_y") +
    scale_colour_manual(values = c(`TRUE` = "#d95f02", `FALSE` = "grey30"), labels = c(`TRUE` = "own group", `FALSE` = "other condition")) +
    labs(x = "anchors whose consensus differs from the stratified condition (%)", y = NULL, colour = NULL,
         title = "Distance of every published ERP condition from the composition-neutral (stratified) condition, rank naming") +
    theme_bw(), width = 10, height = 6)

# ---- 6b. Summary figure: mean robustness (A) and consensus alluvials, rank (B) and matched (C) naming --
# Alluvials: each anchor's consensus enterotype with the own-group complement (left) and the
# stratified complement (right). Stars: cells of the permutation Chi-square (anchors as blocks)
# with BH-adjusted p < 0.05, signed by the adjusted residual (+ more, - fewer anchors than expected).
if (requireNamespace("ggalluvial", quietly = TRUE) && requireNamespace("patchwork", quietly = TRUE)) {
  library(patchwork)
  rob <- rbind(data.frame(anchors_df[, c("anchor_set", "naming")], condition = "own", robustness = anchors_df$robustness_own),
               data.frame(anchors_df[, c("anchor_set", "naming")], condition = "stratified", robustness = anchors_df$robustness_stratified))
  rob_m <- stats::aggregate(robustness ~ anchor_set + naming + condition, rob, function(v) c(mean = mean(v), sd = stats::sd(v)))
  rob_m <- data.frame(rob_m[, 1:3], mean = rob_m$robustness[, "mean"], sd = rob_m$robustness[, "sd"])
  rob_m$naming <- factor(rob_m$naming, c("rank", "matched"))
  write.csv(rob_m, file.path(out, "robustness_mean_sd.csv"), row.names = FALSE)
  p_rob <- ggplot(rob_m, aes(anchor_set, mean, fill = condition)) +
    geom_col(position = position_dodge(width = 0.9), alpha = 0.5) +
    geom_errorbar(aes(ymin = mean - sd, ymax = mean + sd, colour = condition), position = position_dodge(width = 0.9), width = 0.2) +
    scale_fill_manual(values = cond_cols) + scale_colour_manual(values = cond_cols) +
    labs(x = "Anchor set", y = "Mean robustness of the anchors (± SD)", fill = "complement set", colour = "complement set", title = "A") +
    facet_grid(. ~ naming) + theme_bw()
  ent_lv <- names(enterotype_colours())          # ggalluvial stacks the first level on top
  alluvial <- function(nm, title, subtitle) {     # one panel per anchor set (ggalluvial computes per panel)
    a <- anchors_df[anchors_df$naming == nm, ]
    long <- rbind(data.frame(anchor_set = a$anchor_set, sample = a$sample, condition = "own", enterotype = a$consensus_own),
                  data.frame(anchor_set = a$anchor_set, sample = a$sample, condition = "stratified", enterotype = a$consensus_stratified))
    long$enterotype <- factor(long$enterotype, ent_lv)
    st <- cells[cells$naming == nm, ]
    st$enterotype <- factor(st$enterotype, ent_lv)
    st <- st[order(st$anchor_set, st$condition, st$enterotype), ]
    st$y <- stats::ave(st$observed, st$anchor_set, st$condition,
                       FUN = function(o) sum(o) - (cumsum(o) - o / 2))  # stratum centres, counted from the top
    st <- st[st$p_adj < 0.05, ]
    st$label <- paste0(ifelse(st$residual > 0, "+", "-"), ifelse(st$p_adj < 0.001, "***", ifelse(st$p_adj < 0.01, "**", "*")))
    st$anchor_set <- factor(st$anchor_set, levels(anchors_df$anchor_set))
    ggplot(long, aes(x = condition, stratum = enterotype, alluvium = sample, fill = enterotype)) +
      ggalluvial::geom_flow(stat = "alluvium") + ggalluvial::geom_stratum() +
      geom_text(data = st, aes(x = condition, y = y, label = label), inherit.aes = FALSE, size = 5, fontface = "bold") +
      scale_fill_manual(values = enterotype_colours(), name = "enterotype", drop = FALSE) +
      facet_grid(. ~ anchor_set) + labs(x = "Complement set", y = "Anchors", title = title, subtitle = subtitle) +
      theme_bw() + theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5), legend.position = "bottom")
  }
  p_rank <- alluvial("rank", "B", "Rank naming"); p_match <- alluvial("matched", "C", "Matched naming")
  pdf(file.path(out, "summary_plot.pdf"), height = 10, width = 12)
  print(p_rob + p_rank + p_match + plot_layout(design = "\n#AA#\nBBCC\n"))
  invisible(dev.off())
} else message("summary_plot.pdf skipped: packages ggalluvial and patchwork are needed.")

# ---- 7. Summary -----------------------------------------------------------------------------------
sink(file.path(out, "summary.txt"))
cat("12  Own-group ERP condition vs stratified complement from the rest of the cohort, run", format(Sys.time()), "\n")
cat(sprintf("%d samples with a clinical group; %d permutations; seeds 1:n_iter, DMM seed 314, K = 4, truncation\n\n", length(groups), n_perm))
for (aset in names(runs)) cat(sprintf("%-7s %d anchors, complement %d per draw (own-group pool %d; rest of cohort %d)\n",
  aset, length(runs[[aset]]$anchors), runs[[aset]]$n_comp, length(runs[[aset]]$own_pool), sum(!names(groups) %in% runs[[aset]]$anchors)))
cat("\nComposition of the complement (share of each clinical group): own-group pool vs rest of the cohort vs stratified draws:\n")
print(composition, row.names = FALSE, digits = 3)
cat("\nAnchors whose consensus enterotype changes, own-group -> stratified:\n")
print(aggregate(cbind(changed) ~ anchor_set + naming, anchors_df, function(v) sprintf("%d / %d (%.1f%%)", sum(v), length(v), 100 * mean(v))), row.names = FALSE)
cat("\n... by published core/variable status (rank naming):\n")
print(with(anchors_df[anchors_df$naming == "rank", ], table(anchor_set, status_published, changed)))
cat("\nPrevalence (%) of the consensus enterotypes among the anchors:\n"); print(prev, row.names = FALSE, digits = 3)
cat("\nTests (anchors as blocks; McNemar p_adj: BH over the four enterotypes):\n"); print(tests, row.names = FALSE, digits = 3)
cat("\nContext (rank naming): every published ERP condition of the anchor set against the stratified condition:\n")
print(context[order(context$anchor_set, -context$consensus_changed_vs_stratified), ], row.names = FALSE, digits = 3)
cat("\nStratified condition, flagged iterations (2022 checks re-derived):\n")
for (aset in names(runs)) { fl <- runs[[aset]]$flags; fl <- fl[, setdiff(names(fl), "iteration"), drop = FALSE]
  cat(sprintf("  %-7s %s\n", aset, paste(sprintf("%s=%d", names(fl), colSums(fl, na.rm = TRUE)), collapse = "  "))) }
cat("\nSession:\n"); print(sessionInfo())
sink()
cat(readLines(file.path(out, "summary.txt"), n = 60), sep = "\n")
