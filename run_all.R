# =============================================================================
# run_all.R - rebuild every figure in the paper, from the repository root
#
#   Rscript run_all.R        from a terminal
#   source("run_all.R")      from R or RStudio
#
# Each figure script is self-contained: it finds the repository root itself,
# loads the shared code in R/, and writes its panels and composites to
# output/. Running them in any order gives the same result.
# =============================================================================

ROOT <- normalizePath(".", winslash = "/")
if (!file.exists(file.path(ROOT, "R", "00_setup.R")))
  stop("Run this from the repository root (the folder that holds R/).")

source(file.path(ROOT, "R", "dependencies.R"))

## Output format. PNG while you are checking the figures; switch to PDF for
## submission, since Nature does not accept PNG as final artwork. Setting it
## here reaches every figure script, because each one sources 00_setup.R and
## save_fig() takes its default from this value.
##   SAVE_FORMATS <- c("pdf")
SAVE_FORMATS <- c("png")

scripts <- c(
  "figures/figure_01_assay_overview/figure1_all.R",
  "figures/figures_02_03_mutational_landscape/figures23_all.R",
  "figures/figure_04_predictors/figure4_all.R",
  "figures/figure_05_structure_aggregation/figure5_all.R",
  "figures/figure_06_nnk4_library/figure6_all.R",
  "figures/figures_02_03_mutational_landscape/figure23_heatmaps.R",
  "figures/figure_s1_individual_validation/figure_s1_validation.R"
)

for (s in scripts) {
  message("\n==================================================================")
  message("== ", s)
  message("==================================================================")
  ## A new environment per script, so nothing one figure defines leaks into
  ## the next: the panels of one figure can then never be built from another
  ## figure's leftover objects.
  sys.source(file.path(ROOT, s), envir = new.env(parent = globalenv()))
}

message("\nAll figures rebuilt. Output in ", file.path(ROOT, "output"), "/")
message("Session used:")
print(utils::sessionInfo())

