# enterotyperobustness 1.1.0

Second revision of Creus-Martí *et al.* (*Scientific Reports*): the analyses added in
answer to the second report of Reviewer 1. Existing functions keep their default
behaviour.

* `erp()` gains `strata` and `strata_order`: the complementary samples can be drawn by
  stratified random sampling from the rest of the cohort.
* `stratified_subsample()` gains `size`: an exact draw size, with largest-remainder
  quotas per stratum.
* `plot_entropy()` marks significance on the graded scale (`*` p < 0.05, `**` p < 0.01,
  `***` p < 0.001), as the alluvial panels do; with `also_raw = TRUE`, pairs significant
  only before adjustment are marked `(*)`.
* New revision scripts under `inst/scripts/revision/`:
  - `02m_bootstrap_CI_ERPM_matched.R` and `02c_plot_rank_vs_matched_ERPM.R`: the stored
    ERPM fits named by matching to the full-cohort reference, and Figure 3A under both
    namings (Supplementary Figure S12);
  - `12_erp_stratified_complement.R`: ERP with a stratified random complement, compared
    with the own-group condition (Supplementary Figure S4);
  - `01c_entropy_reference_stratified.R`: entropy panels of Figures 1 and 2 with the
    enterotype fixed at the reference condition; with `concordant`, brackets only where
    the Friedman-Conover tests and the mixed model agree, and Supplementary Table S4;
  - `13_bact2_component_richness.R`: gene richness and Bacteroides abundance of core and
    variable Bact2 anchors and of the Bact2 component in each ERP condition
    (Supplementary Figure S11).
* `run_all.sh` also runs 02m and 02c; 01c, 12 and 13 are run separately.

# enterotyperobustness 1.0.0

First public release, archived at Zenodo with the revision of Creus-Martí *et al.*,
"A Sampling-Based Computational Framework for Evaluating Enterotype Assignment
Stability in Clinical Microbiome Studies" (*Scientific Reports*).

* ERP (composition perturbation) and ERPM (size perturbation) under DMM clustering,
  with rank and centroid-matching annotation of the enterotypes.
* Robustness, assignment entropy and core/variable classification; design-aware
  tests (Friedman/Conover, permutation chi-square, Cochran's Q, mixed models).
* Readers for the 2022 result files (`read_legacy_erp()`, `read_legacy_erpm()`).
* Scripts under `inst/scripts/` that produce the figures and tables of the paper
  from the private MetaCardis data (not distributed).
