library(dplyr)
library(stringr)
library(ggplot2)
library(readr)

############################################################
# DATA DIRECTORY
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

############################################################
# LOAD MAIN DATASET
############################################################

dataset_path <- file.path(
  data_dir,
  "N17_NNK4_L4_F17_fitness_replicates.RData"
)

if (!file.exists(dataset_path)) {
  stop("Missing required file: ", dataset_path)
}

load(dataset_path)


###################################################################################################
# Keep only variants with at least 50 counts in each of the inputs and correct N17-polyQ sequence #
###################################################################################################

polyQ_DMS_14LKSF17 <- all_variants %>%
  filter(
    count_e1_s0 >= 50,
    count_e2_s0 >= 50,
    count_e3_s0 >= 50
  ) %>%
  mutate(
    polyQ = str_match(
      aa_seq,
      "^ATLEKLMKAFES.{4}(?:\\*)?(Q+)"
    )[,2],
    polyQ_length = str_length(polyQ)
  ) %>%
  filter(!is.na(polyQ)) %>%
  select(-polyQ)


############################################################
# Remove stop codons in positions 14-17
############################################################

polyQ_DMS_14LKSF17 <- polyQ_DMS_14LKSF17 %>%
  filter(
    !str_detect(substr(aa_seq, 13, 16), fixed("*"))
  )

############################################################
# Require output counts
############################################################

polyQ_DMS_14LKSF17 <- polyQ_DMS_14LKSF17 %>%
  filter(
    count_e1_s1 >= 1,
    count_e2_s1 >= 1,
    count_e3_s1 >= 1
  )


############################################################
# Keep polyQ lengths with sufficient coverage
############################################################

polyQ_DMS_14LKSF17 <- polyQ_DMS_14LKSF17 %>%
  group_by(polyQ_length) %>%
  filter(n() >= 150) %>%
  ungroup()


############################################################
# Calculate replicate fitness
############################################################

polyQ_DMS_14LKSF17 <- polyQ_DMS_14LKSF17 %>%
  mutate(
    fitness_e1 = log(count_e1_s1 / count_e1_s0),
    fitness_e2 = log(count_e2_s1 / count_e2_s0),
    fitness_e3 = log(count_e3_s1 / count_e3_s0)
  )

############################################################
# Mean fitness
############################################################

polyQ_DMS_14LKSF17 <- polyQ_DMS_14LKSF17 %>%
  mutate(
    fitness_mean = rowMeans(
      cbind(fitness_e1, fitness_e2, fitness_e3),
      na.rm = TRUE
    )
  )

# Create a normalized sigma column per polyQ/polyP group
polyQ_DMS_14LKSF17 <- polyQ_DMS_14LKSF17 %>%
  group_by(polyQ_length) %>%
  mutate(
    fitness_range_iqr = IQR(fitness, na.rm = TRUE),
    sigma_norm_iqr = sigma / fitness_range_iqr
  ) %>%
  ungroup()


polyQ_DMS_14LKSF17$input_mean_count <- rowMeans(polyQ_DMS_14LKSF17[, c("count_e1_s0", "count_e2_s0", "count_e3_s0")], na.rm = TRUE)

polyQ_DMS_14LKSF17$output_mean_count <- rowMeans(polyQ_DMS_14LKSF17[, c("count_e1_s1", "count_e2_s1", "count_e3_s1")], na.rm = TRUE)

polyQ_DMS_14LKSF17$mean_count <- NULL


# Overall histogram
p_sigma_all <- ggplot(polyQ_DMS_14LKSF17, aes(x = sigma_norm_iqr)) +
  geom_histogram(bins = 100, color = "black", fill = "grey70") +
  labs(
    title = "Sigma normalized to fitness IQR (all polyQ lengths)",
    x = "Normalized sigma",
    y = "Count"
  ) +
  scale_x_continuous(limits = c(0, 1)) +
  geom_vline(xintercept = 0.35, color = "red", linetype = "dashed") +
  theme_bw() +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_blank(),
    axis.line = element_line(color = "black", linewidth = 0.25),
    axis.title = element_text(size = 16),
    axis.text = element_text(size = 14)
  )

# Faceted by polyQ length
p_sigma_polyQ <- ggplot(polyQ_DMS_14LKSF17, aes(x = sigma_norm_iqr)) +
  geom_histogram(bins = 100, color = "black", fill = "grey70") +
  facet_wrap(~polyQ_length) +
  labs(
    title = "Sigma normalized to fitness IQR by polyQ length",
    x = "Normalized sigma",
    y = "Count"
  ) +
  scale_x_continuous(limits = c(0, 1)) +
  geom_vline(xintercept = 0.35, color = "red", linetype = "dashed") +
  theme_bw() +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_blank(),
    axis.line = element_line(color = "black", linewidth = 0.25),
    axis.title = element_text(size = 16),
    axis.text = element_text(size = 14)
  )

# Display
p_sigma_all
p_sigma_polyQ

polyQ_DMS_14LKSF17 <- polyQ_DMS_14LKSF17 %>%
  filter(sigma_norm_iqr < 0.35)

############################################################
# Add mean helicity and PC AA analysis
############################################################

library(dplyr)
library(stringr)
library(purrr)

# ================================
# DATA DIRECTORY
# ================================
data_dir <- "data_required"

# ================================
# LOAD HELICITY DATA
# ================================
## The Agadir profiles are 56 MB as plain text and 6.7 MB gzipped, so the
## repository carries the gzipped copy. read.csv() decompresses it on the fly,
## so nothing else changes; an uncompressed copy is used if one is there.
helix_path <- file.path(data_dir, "helix_profiles_cterm.csv")
if (!file.exists(helix_path)) {
  helix_path <- paste0(helix_path, ".gz")
}

if (!file.exists(helix_path)) {
  stop("Missing required file: ",
       file.path(data_dir, "helix_profiles_cterm.csv[.gz]"))
}

helix <- read.csv(helix_path)

helix_summary <- helix %>%
  mutate(
    ID = substr(aa_seq, 13, 16),
    helix_values = str_extract_all(helix_profile, "[0-9.]+"),
    helix_values = map(helix_values, as.numeric),
    mean_helicity = map_dbl(helix_values, mean)
  ) %>%
  select(ID, mean_helicity)

# ================================
# LOAD AMINO ACID PCA PROPERTIES
# ================================
pca_path <- file.path(
  data_dir,
  "amino_acid_properties_PCA_PCA.RData"
)

if (!file.exists(pca_path)) {
  stop("Missing required file: ", pca_path)
}

load(pca_path)

dfPCs <- as.data.frame(AAP_list$AAP_matrix)
colnames(dfPCs) <- paste0("PC", 1:20)
dfPCs$amino_acid <- rownames(dfPCs)

# -----------------------------
# Add motif and helicity
# -----------------------------
polyQ_DMS_14LKSF17 <- polyQ_DMS_14LKSF17 %>%
  mutate(
    ID = substr(aa_seq, 13, 16),
    aa1 = substr(ID, 1, 1),
    aa2 = substr(ID, 2, 2),
    aa3 = substr(ID, 3, 3),
    aa4 = substr(ID, 4, 4)
  ) %>%
  left_join(helix_summary, by = "ID")

# -----------------------------
# Add mean PC1-PC20 for each motif
# -----------------------------
for (pc in paste0("PC", 1:20)) {
  
  polyQ_DMS_14LKSF17[[pc]] <- apply(
    polyQ_DMS_14LKSF17[, c("aa1", "aa2", "aa3", "aa4")],
    1,
    function(x) {
      mean(
        sapply(x, function(aa)
          dfPCs[dfPCs$amino_acid == aa, pc]),
        na.rm = TRUE
      )
    }
  )
}

# Save as CSV
write.csv(
  polyQ_DMS_14LKSF17,
  file = file.path(data_dir, "polyQ_DMS_14LKSF17.csv"),
  row.names = FALSE
)

# Save as RData
save(
  polyQ_DMS_14LKSF17,
  file = file.path(data_dir, "polyQ_DMS_14LKSF17.RData")
)
