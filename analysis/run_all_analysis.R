# =============================================================================
# run_all_analysis.R - raw data to the processed tables in data_required/
#
#   Rscript analysis/run_all_analysis.R      from a terminal
#   source("analysis/run_all_analysis.R")    from R or RStudio
#
# Run this once; the figure scripts then need nothing but data_required/. The
# order below is the dependency order and is not interchangeable: 02 reads
# what 01 writes.
#
# These scripts produce the numbers in the paper. They are kept as they were
# run, so a change here changes a published figure - treat them as a record,
# not as code to tidy.
# =============================================================================

ROOT <- normalizePath(".", winslash = "/")
if (!dir.exists(file.path(ROOT, "data_required")))
  stop("Run this from the repository root (the folder that holds ",
       "data_required/).")

stages <- c(
  "analysis/01_single_substitutions/01_centering_and_correction.R",
  "analysis/01_single_substitutions/02_get_synonymous.R",
  "analysis/02_nnk4_library/01_filter_quality_variants.R",
  "analysis/02_nnk4_library/02_calculate_motifs.R"
)

for (s in stages) {
  message("\n== ", s)
  ## A new environment per stage, so one stage can never quietly reuse an
  ## object another left behind - the failure mode that makes a pipeline
  ## work only when run in one particular order in one particular session.
  sys.source(file.path(ROOT, s), envir = new.env(parent = globalenv()))
}

message("\nProcessed tables written to ", file.path(ROOT, "data_required"), "/")
