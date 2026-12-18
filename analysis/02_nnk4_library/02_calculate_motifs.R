library(readr)
library(dplyr)
library(tidyr)
library(ggplot2)

############################################################
## SET DATA FOLDER
############################################################

## --------------------------------------------------------------- bootstrap --
## Find the repository root (the folder that holds data_required/) by walking
## up from wherever R happens to be, so this script runs from the root, from
## its own folder, or from RStudio's Source button, with no absolute path.
local({
  root <- "."
  for (i in 1:5) {
    if (dir.exists(file.path(root, "data_required"))) break
    root <- file.path(root, "..")
  }
  assign("ROOT", normalizePath(root, winslash = "/"), envir = globalenv())
})

data_dir <- file.path(ROOT, "data_required")

if (!dir.exists(data_dir)) {
  dir.create(data_dir, recursive = TRUE)
}

############################################################
## LOAD ORIGINAL DATA
############################################################

df <- read_csv(
  file.path(data_dir, "polyQ_DMS_14LKSF17.csv")
) %>%
  filter(polyQ_length != 9)

############################################################
## DEFINE SHORT / EXPANDED GROUPS
############################################################

df_grouped <- df %>%
  mutate(
    polyQ_group = case_when(
      polyQ_length <= 27 ~ "Short",
      polyQ_length > 27 ~ "Expanded",
      TRUE ~ NA_character_
    )
  ) %>%
  filter(!is.na(polyQ_group))

############################################################
## KEEP MOTIFS PRESENT IN BOTH GROUPS
############################################################

motifs_both <- df_grouped %>%
  group_by(ID) %>%
  filter(n_distinct(polyQ_group) == 2) %>%
  ungroup()

############################################################
## CALCULATE MOTIF MEANS
############################################################

motif_means <- motifs_both %>%
  group_by(ID, polyQ_group) %>%
  summarise(
    nucleation = mean(fitness_mean, na.rm = TRUE),
    .groups = "drop"
  )

############################################################
## CALCULATE RAW DELTA
############################################################

motif_change <- motif_means %>%
  pivot_wider(
    names_from = polyQ_group,
    values_from = nucleation
  ) %>%
  filter(
    !is.na(Short),
    !is.na(Expanded)
  ) %>%
  mutate(
    delta = Expanded - Short,
    abs_delta = abs(delta)
  )

############################################################
## BACKGROUND EFFECT + CORRECTED DELTA
############################################################

background_delta <- mean(
  motif_change$delta,
  na.rm = TRUE
)

motif_change <- motif_change %>%
  mutate(
    corrected_delta = delta - background_delta,
    abs_corrected_delta = abs(corrected_delta)
  )

############################################################
## DEFINE SUBSTANTIAL CORRECTED CHANGE
## TOP 30% BY ABSOLUTE CORRECTED DELTA
############################################################

substantial_cutoff <- quantile(
  motif_change$abs_corrected_delta[
    is.finite(motif_change$abs_corrected_delta)
  ],
  probs = 0.70,
  na.rm = TRUE
)

motif_change <- motif_change %>%
  mutate(
    substantial =
      is.finite(abs_corrected_delta) &
      abs_corrected_delta >= substantial_cutoff &
      corrected_delta != 0,
    
    direction = case_when(
      substantial & corrected_delta > 0 ~ "Increase",
      substantial & corrected_delta < 0 ~ "Decrease",
      TRUE ~ "Other"
    ),
    
    plot_class = factor(
      direction,
      levels = c("Decrease", "Increase", "Other")
    )
  )


############################################################
## SET OUTPUT FOLDER
############################################################

output_dir <- file.path(ROOT, "data_required")

if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
}

############################################################
## SAVE ALL MOTIFS
############################################################


substantial_motifs <- motif_change %>%
  filter(substantial) %>%
  arrange(desc(abs_corrected_delta))


analysis_parameters <- tibble(
  background_delta = background_delta,
  substantial_cutoff = substantial_cutoff,
  n_all_motifs = nrow(motif_change),
  n_substantial = nrow(substantial_motifs),
  n_increase = sum(motif_change$direction == "Increase"),
  n_decrease = sum(motif_change$direction == "Decrease")
)

write_csv(
  motif_change,
  file.path(output_dir, "all_motif_results.csv")
)

write_csv(
  substantial_motifs,
  file.path(output_dir, "substantial_motifs.csv")
)

write_csv(
  analysis_parameters,
  file.path(output_dir, "motif_analysis_parameters.csv")
)

