# Scripts

None of these scripts is needed to use the package; they document how the
paper's numbers were, and will be, produced. They read data from paths given by
environment variables (`ENTEROTYPES_MIRROR`: the archive of the 2022 analyses;
`METACARDIS_DATA`: the master data object; both private, neither has a default)
and write under `out/` (git-ignored). Run them from the package root
(`Rscript inst/scripts/revision/01_paired_tests_ERP.R`): they call
`pkgload::load_all(".")` and use relative `out/` paths.

| Script | Purpose | Needs |
|---|---|---|
| `reproduce_check.R` | Re-runs the stored `Healthy-Healthy` ERP experiment with the legacy seeds and compares draws, labels, maps, posteriors and flags with the 2022 files. | `ENTEROTYPES_MIRROR` |
| `metacardis_data.R` | `load_metacardis_data()` reads the master object (abundance, gene richness, clinical groups) the way the 2022 orchestrators did; `load_published_core_variable()` reads the Figure 1/2 core/variable lists. Sourced by the revision scripts. | `METACARDIS_DATA` (never published) |
| `run_metacardis.R` | *Planned (todo E6):* derives the 2022 anchors and pools and runs the 15 ERP conditions and the ERPM fractions with the package. | `METACARDIS_DATA` |
| `reproduce_figures.R` | Figures 3 and 4 and Supplementary Figures S5, S7, S8 and S9 from the result objects, written to `out/figures/` and copied into the manuscript under the compiled numbers. Supplementary Figure S3 (Bacteroides gap) and S4 (size baseline) are the outputs of scripts 03 and 07; panels B to F of Figures 1 and 2 come from script 01b (the flower panels A and D are added in Inkscape). | outputs of the scripts below |
| `determinism_check.R`, `determinism_full.R`, `rerun_compare.R` | Run-to-run (non-)determinism of `dmn()` on the stored draws; see the note in `erp()`. | `ENTEROTYPES_MIRROR` |

## Archival re-run

`release_rerun.sh` clones the committed HEAD into an empty directory, runs
`R CMD check` with the private data visible and then `run_all.sh` with
`CACHE_STRICT=1`, and writes `audit_report.txt` (commit, versions, status,
warning counts, output file counts and checksums; no data):

```bash
bash inst/scripts/release_rerun.sh /path/to/ENTEROTYPES /path/to/mcdb.sub.26122022.Rda 12 ~/rerun_1.0.0
```

## Revision scripts (`revision/`)

One per reviewer point; see `Reviews/todo.md` section A of the manuscript
repository. Run them in this order, as the later ones read the outputs of the
earlier ones under `out/`:

| Script | Purpose | Needs |
|---|---|---|
| `00_cache_erpm.R` | Reads the 56 stored ERPM environments once into `out/cache/erpm_legacy.rds`. | mirror |
| `00b_cache_subcohorts.R` | Reads the stored ERPM sub-cohort environments into `out/cache/erpm_subcohorts.rds` (Supplementary Figure S5). Not run by `run_all.sh`. | mirror |
| `01_paired_tests_ERP.R` | Friedman/Conover, permutation Chi-square and Cochran's Q on the four ERP designs (R1 major 5). | mirror |
| `01b_mixed_models_ERP.R` | Linear mixed model of entropy and mixed multinomial logit of labels; regenerated panels 1C/1F/2C/2F and Table S4; alluvial panels B/E annotated with the cell-level permutation post hoc marks (`Figure1_BCEF_addStatsAlluvials.pdf`, `Figure2_BCEF_addStatsAlluvials.pdf`, from `label_tests_chisqOnly_meltedFormat.csv` written by 01). Needs dplyr and patchwork. | mirror, `out/01_paired_tests` |
| `01c_entropy_reference_stratified.R` | Round 2 (R1 minor 5 and 6): panels 1C/1F/2C/2F with the anchors grouped by their enterotype in the reference condition and the Friedman/Conover brackets of script 01 (Supplementary Table S5), graded stars; assembled `Figure1_BCEF.pdf` and `Figure2_BCEF.pdf` in `out/01c_reference_stratified/`. Reads the outputs of 01 only and leaves those of 01 and 01b untouched, for comparison. With the argument `concordant`, refits the LMM with the reference-condition label and draws only the brackets significant under both analyses (`out/01c_reference_stratified_concordant/`, with `concordance.csv` and `tableS4_mixed_reference.tex`, Supplementary Table S4 for that model). Not run by `run_all.sh`. | mirror, `out/01_paired_tests` |
| `02_bootstrap_CI_ERPM.R` | BCa bootstrap ribbons for Figures 3, 4 and S5, next to the submitted and the corrected normal intervals (R1 major 6). | `out/cache`, mirror figure objects |
| `02b_bootstrap_CI_subcohorts.R` | BCa ribbons and tests for the ERPM sub-cohorts (Supplementary Figure S5). Not run by `run_all.sh`. | `out/cache` (script 00b) |
| `03_cluster_matching.R` | Scripts 03 and 04: centroid matching against a reference fit, adjusted Rand index, Bacteroides gap (R1 major 1). | mirror, `METACARDIS_DATA` |
| `05_anomaly_tables.R` | Tables S1 to S3 from the raw flags; re-aggregation without flagged iterations. Set `SUPPLEMENTAL_TEX` to compare with the submitted tables. | mirror, `out/cache` |
| `06_core_variable_sensitivity.R` | Unanimity vs all-but-one vs SD thresholds for the core/variable rule (R1 minor 1). | mirror, `out/cache` |
| `07_size_baseline.R` | The anchors under their own-group ERP condition versus under ERPM at the matched cohort fraction: size baseline for the composition effect (R1 major 4; Supplementary Figure S4 = `Figure_size_baseline_simple_addAlluvial.pdf`); alluvial of each anchor's ERP versus ERPM label with the permutation test (`Figure_size_baseline_addAlluvial.pdf`, `Figure_size_baseline_simple_addAlluvial.pdf`). Needs dplyr, tidyr and patchwork. | `out/cache`, mirror figure objects |
| `08_erp_rerun_matched.R` | Every ERP condition refitted with the legacy draws and `annotate = "match"` (no Bacteroides rank), compared with the published labelling (R1 major 1, confirmatory). | `METACARDIS_DATA`, mirror, `out/cache/reference_fit.rds` |
| `09_alt_clustering_PAM_JSD.R` | ERPM repeated with PAM on Jensen-Shannon distance: are ERP-core individuals more robust than ERP-variable ones under a clustering independent of DMM (R1 major 2)? | `METACARDIS_DATA`, `out/cache`, mirror figure objects |
| `10_alt_K.R` | ERPM with K = 3 and K = 5 DMM components matched to full-cohort reference fits (R1 minor 4). | `METACARDIS_DATA`, `out/cache`, mirror figure objects |
| `11_erpm_tests.R` | Design-aware tests for Figures 3A, 3B, 4A and 4B (replace the per-fraction Kruskal-Wallis/Dunn tests). Not run by `run_all.sh`. | `out/cache`, mirror figure objects |
| `12_erp_stratified_complement.R` | Isolates composition: for each anchor set, an ERP condition whose complementary samples (86, 135 or 125) are drawn by stratified random sampling (clinical group proportions, exact size) from the rest of the cohort, compared with the own-group condition under the rank and the matched naming (permutation Chi-square, McNemar, paired Wilcoxon), with every published condition of the anchor set placed against it. | `METACARDIS_DATA`, mirror |
| `13_bact2_component_richness.R` | Round 2 (R1 minor 11): in each of the 500 stored fits of every ERP condition, mean gene richness (10 M reads) and mean Bacteroides abundance of the members of the Bact2 component (all, complementary samples only, anchors only) and of Bact1 as reference; compared with the own-group condition by difference of medians and P(fit > own-group fit), no p-values. Also draws Supplementary Figure S11A (gene richness and Bacteroides abundance of core vs variable Bact2 anchors, Wilcoxon tests) and the assembled `FigureS11.pdf`. Reads the fits without refitting. Not run by `run_all.sh`. | mirror, `METACARDIS_DATA`, published core/variable lists |

`run_all.sh` runs 00 to 10 and 12 in order (00b, 02b, 11 and `reproduce_figures.R` are run separately, after it) with one log per script under `out/logs/`
and an MD5 manifest of every output (`out/output_manifest.txt`):

```bash
ENTEROTYPES_MIRROR=... METACARDIS_DATA=... CACHE_STRICT=1 N_CORES=12 bash inst/scripts/revision/run_all.sh
```

Expensive intermediates are cached under `out/cache/` through `inst/scripts/cache_utils.R`
(scripts 00, 03, 08, 09, 10 write them; 02, 05, 06, 07, 09, 10 read the ERPM cache).
Each cache carries a manifest: parameters with an algorithm version string, an MD5
fingerprint of the actual inputs (the abundance matrix, sample sets and groups, or the
2022 files' names, sizes and modification times), the package, DirichletMultinomial
and R versions, the git commit and the date. A cache is reused only when the
parameters, the input fingerprint and the DirichletMultinomial version match; a
different package version or commit is reported and, with `CACHE_STRICT=1` (the
archival run), refused. A cache without manifest or with a differing one is
recomputed unless `CACHE_MIGRATE=1` is set, which rewrites its manifest (one-time
local migration only). The deposit must be produced from a clean clone without `out/`. Multiple Wilcoxon tests across fractions are
Benjamini-Hochberg adjusted within their family and counted only when the
direction is the expected one; each script also reports a curve-level test.
