# analysis/

Raw sequencing counts through to the processed tables the figures read.
Run once, from the repository root:

```r
source("analysis/run_all_analysis.R")
```

Everything written here lands in `data_required/`, which is the only thing
the figure scripts ever read. The numbering is the dependency order.

## Stages

### `01_single_substitutions/` — the single-substitution library

| Script | Reads | Writes |
|---|---|---|
| `01_centering_and_correction.R` | `25Q_fitness_replicates.RData`, `45Q_fitness_replicates.RData` | `polyQ_dataset.RData`, `polyQ_dataset.csv` |
| `02_get_synonymous.R` | `polyQ_dataset.RData` | `synonymous.RData`, `synonymous.csv` |

`01` centres each replicate, corrects them against one another and drops
variants above the dispersion cutoff; its replicate-correlation and
dispersion diagnostics go to `output/analysis/01_centering_and_correction/`.
`02` extracts the synonymous variants, which set the null distribution the
nucleation scores are judged against.

### `02_nnk4_library/` — the four-position NNK library

| Script | Reads | Writes |
|---|---|---|
| `01_filter_quality_variants.R` | `N17_NNK4_L4_F17_fitness_replicates.RData`, `helix_profiles_cterm.csv`, `amino_acid_properties_PCA_PCA.RData` | `polyQ_DMS_14LKSF17.csv`, `polyQ_DMS_14LKSF17.RData` |
| `02_calculate_motifs.R` | `polyQ_DMS_14LKSF17.csv` | `all_motif_results.csv`, `substantial_motifs.csv`, `motif_analysis_parameters.csv` |

`01` keeps variants with at least 50 counts in every input, checks the N17 and
polyQ sequence, and joins the Agadir helicity profiles and the amino-acid
property principal components. `02` tests every motif in the library and
writes the ones that pass, with the thresholds used alongside them.

## Inputs with no script here

Three inputs enter the pipeline without being produced by it:

- `helix_profiles_cterm.csv` — Agadir helicity profiles
- `amino_acid_properties_PCA_PCA.RData` — the amino-acid property PCA
- `polyQ_dataset_predictors.RData` — predictors joined to the single-substitution dataset

They ship with the data deposit. Anyone wanting to regenerate them needs the
source given in the paper's Methods; they cannot be rebuilt from this
repository alone.
