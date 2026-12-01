#!/usr/bin/env Rscript
# ------------------------------------------------------------------------------
# 13  Gene richness and Bacteroides abundance of the Bact2 component in each ERP
#     condition (Reviewer 1, round 2, minor point 11)
#
# The Discussion proposes that the Bact2 configuration is less rich, more dysbiotic,
# when diseased individuals are added to the cohort, so that the richest Bact2
# individuals move to Bact1. Here, in each of the 500 stored DMM fits of every ERP
# experiment, the Bact2 component is described by its members (all samples assigned
# to it in that fit, anchors and complementary samples): mean gene richness (10 M
# reads) and mean relative abundance of Bacteroides. The same is computed for the
# complementary samples in Bact2 only (what the added samples bring into the
# component), for the anchors in Bact2, and for the Bact1 component as a reference.
# Names are the published (rank) names stored with the fits; script 03 showed that
# matching gives the same name-to-component map in 99.2-100% of the ERP fits.
#
# No p-values: the 500 fits of a condition share their anchors and are not
# independent observations. Each condition is compared with the own-group condition
# of its anchor set by the difference of medians and by the probability that a fit
# of the condition has a higher value than a fit of the own-group condition.
#
# Inputs : mirror (stored ERP fits, read without refitting), METACARDIS_DATA.
# Outputs: out/13_bact2_component/  per_fit.csv, summary_by_condition.csv,
#          Bact2_component_richness.pdf (all member groups, one page per measure),
#          FigureS11B.pdf (Supplementary Figure S11B: all members of the Bact2 component,
#          gene richness | Bacteroides side by side), summary.txt
# ------------------------------------------------------------------------------
suppressMessages({ pkgload::load_all(".", quiet = TRUE); library(ggplot2) })
source("inst/scripts/metacardis_data.R")
mirror <- Sys.getenv("ENTEROTYPES_MIRROR")
if (!nzchar(mirror) || !dir.exists(mirror)) stop("Set ENTEROTYPES_MIRROR to the directory holding the 2022 analyses (private, not distributed).")
exp_dir <- file.path(mirror, "analyses/2.Estimating_DMM/Article/Experiments")
out <- "out/13_bact2_component"; dir.create(out, showWarnings = FALSE, recursive = TRUE)

md <- load_metacardis_data(); A <- md$abundance
richness <- md$richness
bacteroides <- A[, md$marker_features[["bacteroides"]]] / rowSums(A)
names(bacteroides) <- rownames(A)
own <- c(Healthy = "Healthy-Healthy", DiabeticsT = "DiabeticsT-DiabeticsT", Obese = "Obese-Obese")
set_name <- c(Healthy = "healthy", DiabeticsT = "T2D, metformin", Obese = "obese")

# ---- 1. Every experiment, every fit ------------------------------------------------------
exps <- legacy_erp_experiments()
rows <- list(); t0 <- Sys.time()
for (i in seq_len(nrow(exps))) {
  lab <- exps$label[i]; prefix <- sub("-.*", "", lab)
  r <- read_legacy_erp(exp_dir, lab, keep_fits = FALSE)
  anchors <- r$samples$anchors; asg <- r$assignments
  miss <- setdiff(rownames(asg), names(richness))
  if (length(miss)) stop(lab, ": ", length(miss), " sample(s) without gene richness, e.g. ", miss[1])
  per <- lapply(seq_len(ncol(asg)), function(j) {
    lj <- asg[, j]; drawn <- names(lj)[!is.na(lj)]
    one <- function(ids) c(n = length(ids),
                           richness = if (length(ids)) mean(richness[ids]) else NA_real_,
                           bacteroides = if (length(ids)) mean(bacteroides[ids]) else NA_real_)
    b2 <- drawn[lj[drawn] == "Bact2"]; b1 <- drawn[lj[drawn] == "Bact1"]
    m <- rbind(bact2_all = one(b2), bact2_complement = one(setdiff(b2, anchors)),
               bact2_anchors = one(intersect(b2, anchors)), bact1_all = one(b1))
    data.frame(experiment = lab, anchor_set = set_name[[prefix]], own_group = lab == own[[prefix]],
               panel = exps$panel[i], iteration = j, members = rownames(m),
               n = m[, "n"], richness = m[, "richness"], bacteroides = m[, "bacteroides"],
               row.names = NULL, stringsAsFactors = FALSE)
  })
  rows[[lab]] <- do.call(rbind, per)
  cat(sprintf("%-24s %d fits  (%.1f min)\n", lab, ncol(asg), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  rm(r); invisible(gc())
}
pf <- do.call(rbind, rows); rownames(pf) <- NULL
write.csv(pf, file.path(out, "per_fit.csv"), row.names = FALSE)

# ---- 2. Summary by condition, compared with the own-group condition of the anchor set -------
p_greater <- function(x, y) {            # P(X > Y) + 0.5 P(X = Y) over all pairs of fits
  x <- x[!is.na(x)]; y <- y[!is.na(y)]; if (!length(x) || !length(y)) return(NA_real_)
  mean(outer(x, y, ">")) + 0.5 * mean(outer(x, y, "=="))
}
keys <- unique(pf[, c("experiment", "anchor_set", "own_group", "panel", "members")])
sm <- do.call(rbind, lapply(seq_len(nrow(keys)), function(k) {
  kk <- keys[k, ]; d <- pf[pf$experiment == kk$experiment & pf$members == kk$members, ]
  ref_lab <- own[[sub("-.*", "", kk$experiment)]]
  dr <- pf[pf$experiment == ref_lab & pf$members == kk$members, ]
  q <- function(v, p) stats::quantile(v, p, na.rm = TRUE, names = FALSE)
  cbind(kk, data.frame(
    median_n = stats::median(d$n), fits_with_members = sum(d$n > 0),
    richness_median = q(d$richness, .5), richness_q25 = q(d$richness, .25), richness_q75 = q(d$richness, .75),
    richness_diff_vs_own = q(d$richness, .5) - q(dr$richness, .5),
    richness_p_greater_than_own = p_greater(d$richness, dr$richness),
    bacteroides_median = q(d$bacteroides, .5), bacteroides_q25 = q(d$bacteroides, .25), bacteroides_q75 = q(d$bacteroides, .75),
    bacteroides_diff_vs_own = q(d$bacteroides, .5) - q(dr$bacteroides, .5),
    bacteroides_p_greater_than_own = p_greater(d$bacteroides, dr$bacteroides)))
}))
sm <- sm[order(sm$members, match(sm$experiment, exps$label)), ]; rownames(sm) <- NULL
write.csv(sm, file.path(out, "summary_by_condition.csv"), row.names = FALSE)

# ---- 3. Figure: one facet per anchor set, one box per condition ---------------------------
lev_members <- c(bact2_all = "Bact2 component, all members", bact2_complement = "Bact2 component, complementary samples only",
                 bact2_anchors = "Bact2 component, anchors only", bact1_all = "Bact1 component, all members (reference)")
pd <- pf[pf$panel != "not shown" & !is.na(pf$richness), ]
pd$members <- factor(lev_members[pd$members], levels = lev_members)
pd$experiment <- factor(pd$experiment, levels = exps$label)
pd$anchor_set <- factor(pd$anchor_set, levels = unname(set_name))
pd$condition <- ifelse(pd$own_group, "own clinical group", "other clinical group")
g <- function(var, ylab) ggplot(pd, aes(experiment, .data[[var]], fill = condition)) +
  geom_boxplot(outlier.size = 0.3) + facet_grid(members ~ anchor_set, scales = "free", space = "free_x") +
  scale_fill_manual(values = c(`own clinical group` = "#4DB6AC", `other clinical group` = "grey80")) +
  labs(x = "ERP condition", y = ylab, fill = "complementary samples",
       title = "Members of the Bact2 component in each of the 500 fits of every ERP condition") +
  theme_bw() + theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "bottom")
pdf(file.path(out, "Bact2_component_richness.pdf"), width = 12, height = 13)
print(g("richness", "mean gene richness of the members (genes at 10 M reads)"))
print(g("bacteroides", "mean relative abundance of Bacteroides of the members"))
invisible(dev.off())

# Supplementary Figure S11B: all members of the Bact2 component, the two measures side by side
if (!requireNamespace("patchwork", quietly = TRUE)) stop("Package patchwork is needed for FigureS11B.pdf.")
sb <- pd[pd$members == lev_members[["bact2_all"]], ]
gb <- function(var, ylab, pct = FALSE) {
  p <- ggplot(sb, aes(experiment, .data[[var]], fill = condition)) +
    geom_boxplot(outlier.size = 0.3) + facet_grid(. ~ anchor_set, scales = "free_x", space = "free_x") +
    scale_fill_manual(values = c(`own clinical group` = "#4DB6AC", `other clinical group` = "grey80")) +
    labs(x = "ERP condition", y = ylab, fill = "complementary samples") +
    theme_bw() + theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "bottom")
  if (pct) p + scale_y_continuous(labels = function(v) paste0(round(100 * v), "%")) else p
}
fig_b <- patchwork::wrap_plots(gb("richness", "Bact2 component: mean gene richness (10 M reads)"),
                               gb("bacteroides", "Bact2 component: mean Bacteroides relative abundance", pct = TRUE),
                               nrow = 1) + patchwork::plot_layout(guides = "collect") &
  theme(legend.position = "bottom")
ggsave(file.path(out, "FigureS11B.pdf"), fig_b, width = 15, height = 5.5)

# ---- 4. Summary --------------------------------------------------------------------------
sink(file.path(out, "summary.txt"))
cat("13  Bact2 component per ERP condition, run", format(Sys.time()), "\n")
cat("Per condition: median [IQR] over the fits of the mean gene richness (10 M reads) of the members;\n",
    "diff = difference of medians with the own-group condition; P> = probability that a fit of the condition\n",
    "has a higher value than a fit of the own-group condition (0.5 = no difference). No p-values (see header).\n\n")
show <- function(m) {
  x <- sm[sm$members == m, ]
  print(data.frame(experiment = x$experiment, own = x$own_group, n = x$median_n,
                   richness = sprintf("%.0f [%.0f, %.0f]", x$richness_median, x$richness_q25, x$richness_q75),
                   diff = round(x$richness_diff_vs_own), `P>` = round(x$richness_p_greater_than_own, 2),
                   bacteroides = sprintf("%.3f", x$bacteroides_median), check.names = FALSE), row.names = FALSE)
}
for (m in names(lev_members)) { cat("==", lev_members[[m]], "\n"); show(m); cat("\n") }
cat("Session:\n"); print(sessionInfo())
sink()
cat(readLines(file.path(out, "summary.txt"), n = 90), sep = "\n")
