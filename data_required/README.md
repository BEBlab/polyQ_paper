# data_required/

The processed tables the figure scripts read. They are in the repository, so
cloning it is all a reviewer needs: no separate download, no deposit to visit.

```r
source("run_all.R")
```

## What is here

| File | Produced by | Read by |
|---|---|---|
| `polyQ_dataset.RData`, `polyQ_dataset.csv` | `analysis/01_single_substitutions/01_centering_and_correction.R` | Figures 2, 3, 4 |
| `synonymous.RData` | `analysis/01_single_substitutions/02_get_synonymous.R` | Figures 2, 3 |
| `polyQ_DMS_14LKSF17.csv` | `analysis/02_nnk4_library/01_filter_quality_variants.R` | Figure 6 |
| `all_motif_results.csv`, `substantial_motifs.csv`, `motif_analysis_parameters.csv` | `analysis/02_nnk4_library/02_calculate_motifs.R` | Figure 6 |
| `25Q_fitness_replicates.RData`, `45Q_fitness_replicates.RData`, `N17_NNK4_L4_F17_fitness_replicates.RData` | variant counts from the sequencing, as described in the Methods | the pipeline in `analysis/` |
| `helix_profiles_cterm.csv.gz` | Agadir, as described in the Methods | `analysis/02_nnk4_library/01_filter_quality_variants.R` |
| `amino_acid_properties_PCA_PCA.RData` | the amino-acid property PCA, as described in the Methods | Figures 4, 6 |
| `polyQ_dataset_predictors.RData` | predictors joined to the single-substitution dataset, as described in the Methods | Figures 4, 6 |
| `htt_results_medianref/` | the FoldX and AGGRESCAN analysis, as described in the Methods | Figures 5, 6 |
| `Bernardo_polyQ_Growth.xlsx`, `MD_vs_agadir_processed.xlsx` | growth assays and MD helicity, as described in the Methods | Figure 5 |

The last six rows are inputs to the pipeline rather than products of it: they
are reproduced by following the Methods, not by running anything here.

Two sets of files are kept gzipped, and R decompresses them as it reads, so
nothing has to be unpacked: `helix_profiles_cterm.csv.gz` (6.7 MB rather than
56 MB) and the larger tables inside `htt_results_medianref/` (37 MB rather
than 86 MB).

`htt_results_medianref/` has one folder per FoldX model and dataset —
`tetramer_pointmutations`, `tetramer_last4mutations`, and the two monomer
equivalents. The figure scripts read `R_surface_grid.csv.gz` (the fitted and
masked surface), `regression_results.csv` (weighted r against polyQ length
with bootstrap intervals) and `variant_level.csv.gz` (one row per variant).
The rest — QC reports, specification curves, model comparisons, sensitivity
analyses — is the analysis behind those three, kept so the choices are
inspectable rather than asserted.

Two files here are not read by any script. `polyQ_validation_data.csv` holds
the individually measured variants behind the validation figure, and
`Table_Structural_Aggregation_Predictors.csv` is the supplementary table of
correlations between nucleation and each structural or aggregation predictor.



## Keeping the data somewhere else

To work from a copy outside the repository, point at it rather than editing a
path into the scripts:

```r
options(polyq.data_dir = "D:/polyQ_data/data_required")
source("run_all.R")
```

A missing file is reported and that panel is skipped, with a labelled slot
left in the composite, so an incomplete folder still produces the rest of the
figure.
