#!/usr/bin/env Rscript
# ------------------------------------------------------------------------------
# 01c  Figures 1 and 2, panels B/C/E/F, with the entropy marks taken from the
#      reference-condition stratification (Reviewer 1, round 2, minor points 5 and 6)
#
# Panels C and F: anchors grouped by their enterotype in the reference condition (own
# clinical group), so that every contrast compares the same individuals; brackets from
# the Friedman + Conover tests of script 01 (Supplementary Table S5), drawn with the
# graded star scale of plot_entropy(). Panels B and E: as in 01b section 6 (cell-level
# permutation post hoc marks of script 01).
#
# Reads only the existing outputs of script 01; does not rerun 01 and does not touch
# out/01_paired_tests or out/01b_mixed_models, so the 01b version stays available for
# comparison.
# Inputs : the saved figure objects (mirror), out/01_paired_tests/tableS4_paired.csv and
#          label_tests_chisqOnly_meltedFormat.csv (script 01).
# Outputs: out/01c_reference_stratified/  Figure1C.pdf Figure1F.pdf Figure2C.pdf
#          Figure2F.pdf, Figure1_BCEF.pdf, Figure2_BCEF.pdf, summary.txt
# ------------------------------------------------------------------------------
suppressMessages({ pkgload::load_all(".", quiet = TRUE); library(ggplot2); library(patchwork) })
mirror <- Sys.getenv("ENTEROTYPES_MIRROR")
if (!nzchar(mirror) || !dir.exists(mirror)) stop("Set ENTEROTYPES_MIRROR to the directory holding the 2022 analyses (private, not distributed).")
fig <- file.path(mirror, "analyses/9.analyses_mars2026")
s01 <- "out/01_paired_tests"
out <- "out/01c_reference_stratified"; dir.create(out, showWarnings = FALSE, recursive = TRUE)
f_pw <- file.path(s01, "tableS4_paired.csv"); f_cells <- file.path(s01, "label_tests_chisqOnly_meltedFormat.csv")
for (f in c(f_pw, f_cells)) if (!file.exists(f)) stop("Missing ", f, ": run script 01 first.")
ent_levels <- c("Bact2", "Prevotella", "Ruminococcus", "Bact1")

# ---- 1. The four anchor designs (as in 01b), with the reference-condition label ---------
load_frame <- function(file, object, reference, cond_levels) {
  e <- new.env(); load(file.path(fig, file), envir = e)
  d <- get(object, e)$data
  d <- data.frame(sample = d$Row.names, condition = as.character(d$Experiment), label = as.character(d$enterotype),
                  Bact1 = d$Bact1, Bact2 = d$Bact2, Prevotella = d$Prevotella, Ruminococcus = d$Ruminococcus,
                  stringsAsFactors = FALSE)
  d$entropy <- assignment_entropy(as.matrix(d[, enterotype_names()]))
  ref <- d[d$condition == reference, ]
  d$reference_label <- factor(ref$label[match(d$sample, ref$sample)], levels = ent_levels)
  d$condition <- factor(d$condition, levels = cond_levels)
  d$label <- factor(d$label, levels = ent_levels)
  attr(d, "reference") <- reference
  d
}
designs <- list(
  healthy3 = load_frame("Figure1/Figure1_objects.Rda", "plot.alluvial_3experiments", "Healthy-Healthy",
                        c("Healthy-Diabetes", "Healthy-Healthy", "Healthy-Obese")),
  healthy5 = load_frame("Figure1/Figure1_objects.Rda", "plot.alluvial_5experiments", "Healthy-Healthy",
                        c("Healthy-DiabetesT", "Healthy-DiabetesNT", "Healthy-Healthy", "Healthy-ObeseNT", "Healthy-ObeseT")),
  t2d4     = load_frame("Figure2/Figure2ABC_T2Dcore/Figure2t2dCore_plotObjects.rda", "plot.alluvial", "DiabeticsT-DiabeticsT",
                        c("DiabeticsT-DiabeticsNT", "DiabeticsT-DiabeticsT", "DiabeticsT-Healthy", "DiabeticsT-Obese")),
  obese4   = load_frame("Figure2/Figure2DEF_ObeseCore/Figure2_obeseCoreObjects.rda", "plot.alluvial_4experiments", "Obese-Obese",
                        c("Obese-DiabeticsNT", "Obese-DiabeticsT", "Obese-Healthy", "Obese-Obese")))
panel <- c(healthy3 = "Figure 1C", healthy5 = "Figure 1F", t2d4 = "Figure 2C", obese4 = "Figure 2F")
for (k in names(designs)) if (anyNA(designs[[k]]$reference_label)) stop(k, ": anchors missing from the reference condition")

pw_all <- utils::read.csv(f_pw, stringsAsFactors = FALSE)
cells <- utils::read.csv(f_cells, stringsAsFactors = FALSE)

# ---- 2. Entropy panels: reference stratification, Friedman/Conover brackets --------------
ent_plots <- list()
for (k in names(designs)) {
  d <- designs[[k]]
  pw <- pw_all[pw_all$design == k, c("stratum", "cond1", "cond2", "p", "p_adj")]
  if (!nrow(pw)) stop("no pairwise rows for ", k, " in ", f_pw)
  pe <- plot_entropy(d, stratum = "reference_label", pairwise = pw, condition_levels = levels(d$condition)) +
    ggplot2::labs(title = NULL)
  ent_plots[[k]] <- pe
  ggplot2::ggsave(file.path(out, paste0(gsub(" ", "", panel[[k]]), ".pdf")),
                  pe + ggplot2::labs(title = sprintf("%s: anchors stratified by their enterotype in %s", panel[[k]], attr(d, "reference")),
                                     subtitle = "Friedman + Conover, BH within stratum: * p < 0.05, ** p < 0.01, *** p < 0.001"),
                  width = 11, height = 4)
}

# ---- 3. Alluvial panels with the cell-level permutation marks (as in 01b section 6) -------
stack_order <- c("Ruminococcus", "Prevotella", "Bact1", "Bact2")          # bottom -> top
all_plots <- list()
for (k in names(designs)) {
  d <- designs[[k]]
  st <- cells[cells$ERPexperiment == k, ]
  st$condition <- factor(st$condition, levels = levels(d$condition))
  st$enterotype <- factor(st$enterotype, levels = stack_order)
  st <- st[order(st$condition, st$enterotype), ]
  st$y <- stats::ave(st$observed, st$condition, FUN = cumsum) - st$observed / 2
  st <- st[st$p_adj < 0.05, ]
  st$annotation <- paste0(ifelse(st$residual > 0, "+", "-"),
                          ifelse(st$p_adj < 0.001, "***", ifelse(st$p_adj < 0.01, "**", "*")))
  all_plots[[k]] <- plot_alluvial(d, label = "label", condition_levels = levels(d$condition),
                                  ylab = paste(length(unique(d$sample)), "anchor samples")) +
    ggplot2::geom_text(data = st, ggplot2::aes(x = condition, y = y, label = annotation),
                       inherit.aes = FALSE, size = 5, fontface = "bold")
}
fig1 <- plot_figure_panels(all_plots$healthy3, ent_plots$healthy3, all_plots$healthy5, ent_plots$healthy5)
fig2 <- plot_figure_panels(all_plots$t2d4, ent_plots$t2d4, all_plots$obese4, ent_plots$obese4)
ggplot2::ggsave(file.path(out, "Figure1_BCEF.pdf"), fig1, width = 13.6, height = 11)
ggplot2::ggsave(file.path(out, "Figure2_BCEF.pdf"), fig2, width = 13.6, height = 11)

# ---- 4. Summary --------------------------------------------------------------------
sink(file.path(out, "summary.txt"))
cat("01c  Entropy panels with the reference-condition stratification, run", format(Sys.time()), "\n")
cat("Brackets: Friedman + Conover of script 01 (", f_pw, ", modified ", format(file.info(f_pw)$mtime), ")\n", sep = "")
cat("Compare with out/01b_mixed_models/ (LMM, label per condition).\n\n")
for (k in names(designs)) {
  d <- designs[[k]]; pw <- pw_all[pw_all$design == k, ]
  cat("--", k, panel[[k]], "| reference", attr(d, "reference"), "| anchors per stratum:\n")
  print(table(d$reference_label[d$condition == attr(d, "reference")]))
  cat("   significant pairs (BH < 0.05):", sum(pw$p_adj < 0.05), "of", nrow(pw), "\n")
}
cat("\nSession:\n"); print(sessionInfo())
sink()
cat(readLines(file.path(out, "summary.txt"), n = 40), sep = "\n")
