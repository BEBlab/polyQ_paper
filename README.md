# Deep mutational scanning of the huntingtin N17 domain across polyQ lengths

Code that reproduces every figure and every calculation in the paper.

Every path here is relative: clone the repository, add the data, and the
scripts run unchanged on any machine.

## Quick start

```r
# from the repository root
source("analysis/run_all_analysis.R")   # raw data  -> data_required/   (once)
source("run_all.R")                     # data_required/ -> output/     (figures)
```

The two halves are independent. `analysis/` turns raw sequencing counts into
the processed tables; `figures/` turns those tables into panels. If the data
deposit already contains the processed tables — it does — the first line can
be skipped and the figures rebuilt on their own.

`run_all.R` checks the packages, rebuilds every figure script and writes the
panels and assembled composites to `output/`. One figure at a time:

```r
source("figures/figure_05_structure_aggregation/figure5_all.R")
```

Each script finds the repository root itself, so it works from the root, from
its own folder, or from RStudio's **Source** button. Opening
`polyQ_paper.Rproj` sets the working directory for you.

The processed data are in the repository, so nothing needs downloading. See
`data_required/README.md` for what each table is and where it comes from.

## What is where

```
run_all.R                 rebuild every figure
analysis/                 raw data -> data_required/, one folder per library
  01_single_substitutions/  centering and correction, synonymous variants
  02_nnk4_library/          variant filtering, helicity and PCs, motif tests
  run_all_analysis.R
R/                        shared code, sourced by the figure scripts
  00_setup.R                theme, palettes, sizes, saving, artwork placement
  01_collaborator_panels.R  FoldX / AGGRESCAN surfaces and regressions
  02_growth_helicity.R      helicity profiles and growth assays
  dependencies.R            what is installed, what each missing package costs
figures/                  one folder per figure, each with its own script
  figure_01_assay_overview/           figure1_all.R + schematic artwork
  figures_02_03_mutational_landscape/ figures23_all.R
  figure_04_predictors/               figure4_all.R
  figure_05_structure_aggregation/    figure5_all.R
  figure_06_nnk4_library/             figure6_all.R + schematic artwork
data_required/            inputs (not version-controlled)
output/                   figures, regenerated on every run
docs/                     notes on the figure code
```

The files in `R/` define functions and constants only; they draw nothing and
load nothing on their own. The `figures/.../*_all.R` scripts are the entry
points.

## What each figure script produces

| Script | Panels |
|---|---|
| `figure1_all.R` | Figure 1 and Supplementary Figure 1 — the assay, replicate correlations and the dispersion filter |
| `figure23_heatmaps.R` | Figure 2d,e and Figure 3d,e — the per-position heatmaps, plus the supplementary panels, one folder per polyQ length and condition |
| `figures23_all.R` | Figure 2f–h and Figure 3f–h — nucleation by residue class |
| `figure4_all.R` | Figure 4 and Supplementary Figure 4 — amino-acid properties against nucleation |
| `figure5_all.R` | Figure 5 a–d and Supplementary Figure 5 a–i — helicity, growth, and nucleation across the FoldX / AGGRESCAN plane |
| `figure6_all.R` | Figure 6 and Supplementary Figure 6 — the four-position NNK library |
| `figure_s1_validation.R` | the standalone version of panel 1f, kept because it writes the joined table |

`figure23_heatmaps.R` writes its panels one per file, by polyQ length and
condition, into `output/figures_02_03/heatmaps/`; the published figure is
assembled from them by hand, so its panels are not composited in R.

Every panel is also left in memory under `PANELS`, `PANELS5` or `PANELS56`,
so a single panel can be inspected or adjusted without rerunning the script:

```r
names(PANELS5)
PANELS5$fig5c
```

## Reproducing the figures as published

Sizes follow Nature's artwork specification: 89 mm single column, 120–136 mm
1.5 column, 183 mm double column, 170 mm maximum height; text between 5 and
7 pt; panel letters 8 pt bold lowercase; line weights 0.25–1 pt at final size.

One rule keeps the panels consistent: each is saved at the width it will
occupy on the page and is never rescaled afterwards. Rescaling a panel changes
the point size of every label in it and nothing else, which is how panels in
one figure drift out of step with each other. Every size for a figure lives in
that script's `LAYOUT` table and nowhere else — change a number there and
rerun; do not resize the exported file.

Composites are assembled in R with patchwork rather than by placing images by
hand. The panels then share a coordinate system, so the plot areas align and
each keeps the type size it was drawn with. For submission, change
`formats = "png"` in `save_fig()` to `"pdf"` for vector artwork.

Panel letters are added by the composite at 8 pt bold. To letter the panels by
hand instead, drop `plot_annotation(tag_levels = "a")` and use the individual
panel files in `output/`; `type_spec()` prints the exact type sizes to match.

## Statistics worth knowing about before reading the figures

**The surfaces are not fitted here.** The tensor-product smooths in Figure 5d,
Figure 6 and their supplements arrive pre-fitted and masked in
`htt_results_medianref/R_surface_grid.csv`: masked outside the convex hull of
the observed data, and wherever the standard error exceeds twice its median.
The scripts plot `fit_masked` as it comes. A blank region of a surface is a
region the fit does not support — not a region of low nucleation. Each
surface panel has a check version with the variants drawn on top, written
alongside it, which shows how much data sits behind each region.

**The helicity–growth correlation has two possible units.** `CORR_UNIT` in
`R/02_growth_helicity.R` is `"replicate"`, which correlates over every
replicate well of the three variants, as originally computed. The three
variants are what differ; the replicates are repeated measurements of the same
three helicity values, so they inflate *n*. `"variant"` collapses to variant
means first and reports *n* = 3. The panels state which was used.

**Correlations are weighted and bootstrapped.** The weighted Pearson
correlations use inverse-variance weights from Poisson sampling error and
replicate dispersion, with confidence intervals from 2000 variant-level
bootstrap resamples and HC3 standard errors in the weighted least squares.
*P* values across polyQ lengths are Benjamini–Hochberg corrected.

## Where the data come from

Each processed table is produced by one script and read by the figures:

| Table in `data_required/` | Produced by | Read by |
|---|---|---|
| `polyQ_dataset.RData` | `analysis/01_single_substitutions/01_centering_and_correction.R` | Figures 2, 3, 4 |
| `synonymous.RData` | `analysis/01_single_substitutions/02_get_synonymous.R` | Figures 2, 3 |
| `polyQ_DMS_14LKSF17.csv` | `analysis/02_nnk4_library/01_filter_quality_variants.R` | Figure 6 |
| `all_motif_results.csv`, `substantial_motifs.csv`, `motif_analysis_parameters.csv` | `analysis/02_nnk4_library/02_calculate_motifs.R` | Figure 6 |
| `helix_profiles_cterm.csv`, `amino_acid_properties_PCA_PCA.RData`, `polyQ_dataset_predictors.RData` | not produced here — see `analysis/README.md` | Figures 4, 6 |
| `htt_results_medianref/` | the FoldX / AGGRESCAN analysis described in the Methods | Figures 5, 6 |
| `Bernardo_polyQ_Growth.xlsx`, `MD_vs_agadir_processed.xlsx` | measured and computed as described in the Methods | Figure 5 |

## Requirements

R ≥ 4.1.

Required: ggplot2, dplyr, tidyr, purrr, tibble, stringr, readr, forcats,
patchwork, readxl.

Optional, each with a stated fallback: ggsignif, ggpubr, ggrepel, sandwich,
lmtest, rsvg, magick, png, jpeg, ggseqlogo. `R/dependencies.R` lists what is
missing and what it costs.

`run_all.R` prints `sessionInfo()` at the end; the versions the published
figures were made with are in `docs/sessionInfo.txt`.

## Licence and citation

Code: MIT (`LICENSE`). Data are released under the terms given in the deposit
listed in the paper's Data Availability statement. If you use this code,
please cite the paper; `CITATION.cff` has the details.
