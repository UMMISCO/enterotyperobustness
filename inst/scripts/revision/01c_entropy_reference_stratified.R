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
#
# Mode `concordant` (first argument): the linear mixed model is refitted with the
# enterotype fixed at the reference condition (entropy ~ condition x reference label +
# (1 | individual), emmeans contrasts, BH within stratum), and only the pairs significant
# under both analyses get a bracket; its stars follow the larger of the two adjusted p.
# Written to out/01c_reference_stratified_concordant/, with concordance.csv and
# tableS4_mixed_reference.tex (Supplementary Table S4 for this model, same layout as the
# tableS4_mixed.tex of 01b, which stays unchanged).
# Inputs : the saved figure objects (mirror), out/01_paired_tests/tableS4_paired.csv and
#          label_tests_chisqOnly_meltedFormat.csv (script 01).
# Outputs: out/01c_reference_stratified/  Figure1C.pdf Figure1F.pdf Figure2C.pdf
#          Figure2F.pdf, Figure1_BCEF.pdf, Figure2_BCEF.pdf, summary.txt
# Usage  : Rscript inst/scripts/revision/01c_entropy_reference_stratified.R [concordant]
# ------------------------------------------------------------------------------
suppressMessages({ pkgload::load_all(".", quiet = TRUE); library(ggplot2); library(patchwork) })
mirror <- Sys.getenv("ENTEROTYPES_MIRROR")
if (!nzchar(mirror) || !dir.exists(mirror)) stop("Set ENTEROTYPES_MIRROR to the directory holding the 2022 analyses (private, not distributed).")
fig <- file.path(mirror, "analyses/9.analyses_mars2026")
s01 <- "out/01_paired_tests"
args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args) && args[1] == "concordant") "concordant" else "rank"
out <- if (mode == "concordant") "out/01c_reference_stratified_concordant" else "out/01c_reference_stratified"
dir.create(out, showWarnings = FALSE, recursive = TRUE)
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
anchor_name <- c(healthy3 = "healthy", healthy5 = "healthy", t2d4 = "T2D", obese4 = "obese")
for (k in names(designs)) if (anyNA(designs[[k]]$reference_label)) stop(k, ": anchors missing from the reference condition")

pw_all <- utils::read.csv(f_pw, stringsAsFactors = FALSE)
cells <- utils::read.csv(f_cells, stringsAsFactors = FALSE)

# ---- 2. Entropy panels: reference stratification, Friedman/Conover brackets --------------
ent_plots <- list(); conc <- list(); lmm_ref <- list()
pair_key <- function(st, a, b) paste(st, pmin(a, b), pmax(a, b), sep = "|")
for (k in names(designs)) {
  d <- designs[[k]]
  pw <- pw_all[pw_all$design == k, c("stratum", "cond1", "cond2", "p", "p_adj")]
  if (!nrow(pw)) stop("no pairwise rows for ", k, " in ", f_pw)
  if (mode == "concordant") {
    lm <- mixed_entropy_model(d, label = "reference_label")$pairwise
    lmm_ref[[k]] <- cbind(design = k, lm)
    pw$p_adj_conover <- pw$p_adj
    pw$p_adj_lmm <- lm$p_adj[match(pair_key(pw$stratum, pw$cond1, pw$cond2), pair_key(lm$stratum, lm$cond1, lm$cond2))]
    if (anyNA(pw$p_adj_lmm)) stop(k, ": some Friedman/Conover pairs have no mixed-model contrast")
    pw$concordant <- pw$p_adj_conover < 0.05 & pw$p_adj_lmm < 0.05
    pw$p_adj <- ifelse(pw$concordant, pmax(pw$p_adj_conover, pw$p_adj_lmm), 1)   # bracket only if both; stars from the larger p
    conc[[k]] <- cbind(design = k, panel = panel[[k]], pw[, c("stratum", "cond1", "cond2", "p_adj_conover", "p_adj_lmm", "concordant")])
  }
  pe <- plot_entropy(d, stratum = "reference_label", pairwise = pw, condition_levels = levels(d$condition)) +
    ggplot2::labs(title = NULL)
  ent_plots[[k]] <- pe
  ggplot2::ggsave(file.path(out, paste0(gsub(" ", "", panel[[k]]), ".pdf")),
                  pe + ggplot2::labs(title = sprintf("%s: anchors stratified by their enterotype in %s", panel[[k]], attr(d, "reference")),
                                     subtitle = if (mode == "concordant")
                                       "Brackets: significant under Friedman + Conover and under the LMM with the reference label (BH); stars: larger adjusted p" else
                                       "Friedman + Conover, BH within stratum: * p < 0.05, ** p < 0.01, *** p < 0.001"),
                  width = 11, height = 4)
}

if (mode == "concordant") {
  conc <- do.call(rbind, conc); rownames(conc) <- NULL
  utils::write.csv(conc, file.path(out, "concordance.csv"), row.names = FALSE)
  # Supplementary Table S4 for the model with the reference-condition enterotype (layout of 01b)
  pw_ref <- do.call(rbind, lmm_ref); rownames(pw_ref) <- NULL
  utils::write.csv(pw_ref, file.path(out, "mixed_entropy_reference_pairwise.csv"), row.names = FALSE)
  fmt_p <- function(p) ifelse(is.na(p), "--", ifelse(p <= 0, "$<10^{-16}$", ifelse(p < 1e-3, sprintf("$%.2f \\times 10^{%d}$", p / 10^floor(log10(pmax(p, 1e-300))), floor(log10(pmax(p, 1e-300)))), sprintf("%.4f", p))))
  tex <- c("\\begin{longtable}{p{7.2cm}lrrrr}",
    "\\caption{\\textbf{Pairwise differences in anchor entropy between ERP conditions (linear mixed model).}",
    "For each anchor set, entropy was modelled as experiment $\\times$ enterotype with a random intercept per individual,",
    "the enterotype being that of each anchor in the reference condition (clustered with its own clinical group), so that every contrast",
    "compares the same individuals; contrasts between experiments within each enterotype are estimated marginal-mean differences with",
    "Satterthwaite degrees of freedom, adjusted with the Benjamini--Hochberg method within enterotype. Contrasts also significant in",
    "Supplementary Table~S5 are marked in Figures~1 and~2.",
    "T/NT: metformin-treated / not treated (T2D) or statin-treated / not treated (obese).}",
    "\\label{tab:mixed_entropy} \\\\", "\\toprule",
    "\\textbf{Comparison} & \\textbf{Enterotype} & \\textbf{Difference} & \\textbf{SE} & \\textbf{$p$} & \\textbf{FDR} \\\\", "\\midrule", "\\endfirsthead",
    "\\multicolumn{6}{l}{\\small\\textit{(continued from previous page)}} \\\\", "\\toprule",
    "\\textbf{Comparison} & \\textbf{Enterotype} & \\textbf{Difference} & \\textbf{SE} & \\textbf{$p$} & \\textbf{FDR} \\\\", "\\midrule", "\\endhead",
    "\\midrule", "\\multicolumn{6}{r}{\\small\\textit{Continued on next page}} \\\\", "\\endfoot", "\\bottomrule", "\\endlastfoot")
  for (k in names(designs)) {
    tex <- c(tex, sprintf("\\multicolumn{6}{l}{\\textbf{ERP %s anchors; %s}} \\\\[2pt]", anchor_name[[k]], panel[[k]]))
    tk <- pw_ref[pw_ref$design == k, ]
    tex <- c(tex, sprintf("  %s -- %s & %s & %.3f & %.3f & %s & %s \\\\", tk$cond1, tk$cond2, tk$stratum, tk$estimate, tk$se, fmt_p(tk$p), fmt_p(tk$p_adj)), "\\\\")
  }
  writeLines(c(tex, "\\end{longtable}"), file.path(out, "tableS4_mixed_reference.tex"))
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
cat("Mode:", mode, "\n")
cat("Compare with out/01b_mixed_models/ (LMM, label per condition).\n\n")
if (mode == "concordant") {
  cat("Pairs significant (BH < 0.05): Conover", sum(conc$p_adj_conover < 0.05), "| LMM with reference label", sum(conc$p_adj_lmm < 0.05),
      "| both (drawn)", sum(conc$concordant), "of", nrow(conc), "\n")
  print(table(conover = conc$p_adj_conover < 0.05, lmm = conc$p_adj_lmm < 0.05))
  cat("\n")
}
for (k in names(designs)) {
  d <- designs[[k]]; pw <- pw_all[pw_all$design == k, ]
  cat("--", k, panel[[k]], "| reference", attr(d, "reference"), "| anchors per stratum:\n")
  print(table(d$reference_label[d$condition == attr(d, "reference")]))
  cat("   significant pairs (BH < 0.05):", sum(pw$p_adj < 0.05), "of", nrow(pw), "\n")
}
cat("\nSession:\n"); print(sessionInfo())
sink()
cat(readLines(file.path(out, "summary.txt"), n = 40), sep = "\n")
