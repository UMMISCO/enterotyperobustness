#!/usr/bin/env Rscript
# ------------------------------------------------------------------------------
# 02c  Figure 3A under both namings of the ERPM fits, side by side
#
# Combines the Figure 3A results (mean robustness per enterotype and fraction,
# BCa 95 % bootstrap over samples) of
#   * script 02  : published Bacteroides-rank naming     (source = "rank")
#   * script 02m : naming matched to the full cohort      (source = "matched")
# into one page:
#   top    : one panel per naming, enterotypes coloured (plot_robustness());
#   bottom : one panel per enterotype, the two namings overlaid.
#
# Inputs : out/02_bootstrap_CI/fig3A_ci.csv (script 02),
#          out/02m_bootstrap_CI_matched/fig3A_ci.csv (script 02m)
# Output : out/02m_bootstrap_CI_matched/02m_bootstrap_CI_ERPM_matched_summaryPlot.pdf,
#          or the path given as an argument ending in .pdf
# Usage  : Rscript inst/scripts/revision/02c_plot_rank_vs_matched_ERPM.R [output.pdf]
# ------------------------------------------------------------------------------
suppressMessages({ pkgload::load_all(".", quiet = TRUE); library(ggplot2) })
if (!requireNamespace("patchwork", quietly = TRUE)) stop("Package patchwork is needed.")
library(patchwork)
args <- commandArgs(trailingOnly = TRUE)
pdf_arg <- grep("\\.pdf$", args, value = TRUE)    # run_all passes N_CORES as first argument: ignored
out_pdf <- if (length(pdf_arg)) pdf_arg[1] else "out/02m_bootstrap_CI_matched/02m_bootstrap_CI_ERPM_matched_summaryPlot.pdf"
dir.create(dirname(out_pdf), showWarnings = FALSE, recursive = TRUE)

files <- c(rank = "out/02_bootstrap_CI/fig3A_ci.csv", matched = "out/02m_bootstrap_CI_matched/fig3A_ci.csv")
miss <- files[!file.exists(files)]
if (length(miss)) stop("Missing ", paste(miss, collapse = ", "), ": run scripts 02 and 02m first.")
res <- lapply(names(files), function(s) { d <- utils::read.csv(files[[s]], stringsAsFactors = FALSE); d$source <- s; d })
cols <- Reduce(intersect, lapply(res, names))           # the matched table may lack columns the rank one has, or vice versa
res3A.all <- do.call(rbind, lapply(res, function(d) d[, cols]))
res3A.all$source <- factor(res3A.all$source, levels = c("rank", "matched"))   # published naming on the left
res3A.all$group <- factor(res3A.all$group, levels = intersect(enterotype_names(), unique(res3A.all$group)))
band <- function(d, lo, hi) { d$lower <- d[[lo]]; d$upper <- d[[hi]]; d }

# ---- combined visualisation 1: one panel per naming, ribbon by enterotype ----------------------
p1 <- plot_robustness(band(res3A.all, "bca_lower", "bca_upper")) + facet_grid(. ~ source)

# ---- combined visualisation 2: one panel per enterotype, ribbon by naming ----------------------
p2 <- ggplot(res3A.all, aes(x = fraction, y = mean, colour = source, fill = source)) +
  geom_ribbon(aes(ymin = bca_lower, ymax = bca_upper), alpha = 0.25, colour = NA) +
  geom_line() + geom_point(size = 1, alpha = .5) +
  geom_hline(yintercept = 0.95, linetype = "dashed", colour = "grey40") +
  coord_cartesian(ylim = c(min(res3A.all$bca_lower, na.rm = TRUE), 1)) +   # clip, never drop, ribbon pieces above 1
  labs(x = "fraction of the cohort", y = "mean robustness", colour = NULL, fill = NULL) +
  facet_grid(. ~ group) +
  theme_bw()

hlay <- "
#AA#
BBBB
"
pdf(file = out_pdf, height = 8, width = 18)
print(p1 + p2 + plot_layout(design = hlay))
invisible(dev.off())
cat("written", out_pdf, "(", nrow(res3A.all), "rows:", paste(table(res3A.all$source), names(table(res3A.all$source)), collapse = ", "), ")\n")
