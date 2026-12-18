
# ================================
# LIBRARIES
# ================================
library(dplyr)
library(ggplot2)
library(stringr)
library(reshape2)
library(GGally)
library(ggpubr)

# ================================
# FILE PATHS
# ================================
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

## Outputs go to output/ at the repository root, not to whatever directory R
## happened to start in.
OUT_DIR <- file.path(ROOT, "output/analysis/01_centering_and_correction")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)


dataset_files <- c(
  "25Q_fitness_replicates.RData",
  "45Q_fitness_replicates.RData"
)

dataset_paths <- file.path(data_dir, dataset_files)

# Check that required files exist
missing_files <- dataset_paths[!file.exists(dataset_paths)]

if (length(missing_files) > 0) {
  stop(
    "Missing required input file(s):\n",
    paste(missing_files, collapse = "\n")
  )
}

# ================================
# COUNT MUTATIONS IN FIRST 16 POSITIONS
# ================================
count_mutations_safe <- function(seq, wt) {
  min_len <- min(nchar(seq), length(wt))
  
  seq_aa <- strsplit(substr(seq, 1, min_len), "")[[1]]
  wt_aa <- wt[1:min_len]
  
  sum(seq_aa != wt_aa)
}

# ================================
# GET SINGLE MUTATION IN FIRST 16 POSITIONS
# ================================
get_single_mutation_safe <- function(seq, wt) {
  min_len <- min(nchar(seq), length(wt))
  
  seq_aa <- strsplit(substr(seq, 1, min_len), "")[[1]]
  wt_aa <- wt[1:min_len]
  
  diff_pos <- which(seq_aa != wt_aa)
  
  if (length(diff_pos) == 1) {
    data.frame(
      Pos = diff_pos,
      WT_AA = wt_aa[diff_pos],
      Mut = seq_aa[diff_pos]
    )
  } else {
    data.frame(
      Pos = NA_integer_,
      WT_AA = NA_character_,
      Mut = NA_character_
    )
  }
}

# ================================
# LOAD AND COMBINE DATASETS
# ================================
all_variants_list <- lapply(dataset_paths, function(path) {
  
  # Load into a separate environment to avoid overwriting objects
  env <- new.env()
  loaded_objects <- load(path, envir = env)
  
  # Check that all_variants exists in the RData file
  if (!"all_variants" %in% loaded_objects) {
    stop(
      "Object 'all_variants' not found in file: ",
      path,
      "\nObjects found: ",
      paste(loaded_objects, collapse = ", ")
    )
  }
  
  # Extract the data
  df <- env$all_variants
  
  # Check that the extracted object is a data frame
  if (!is.data.frame(df)) {
    stop("'all_variants' is not a data frame in file: ", path)
  }
  
  # Add dataset label
  df$dataset <- if (grepl("25Q", basename(path))) {
    "25_dataset"
  } else {
    "45_dataset"
  }
  
  df
})

# Combine datasets
all_variants <- bind_rows(all_variants_list)


# ===============================
# WT sequence (first 16 AA)
# ================================
wt_seq <- unlist(strsplit("ATLEKLMKAFESLKSF",""))
positions <- 1:length(wt_seq)
total_possible_mut <- 21

# ================================
# Unified filtering and mutation info
# ================================
confident_variants <- all_variants %>%
  # initial read-count filter
  filter(count_e1_s0 >= 50, count_e2_s0 >= 50, count_e3_s0 >= 50,
         count_e1_s1 >= 1, count_e2_s1 >= 1, count_e3_s1 >= 1) %>%
  rowwise() %>%
  # compute mutation info
  mutate(
    n_mut_first16 = count_mutations_safe(aa_seq, wt_seq),
    mut_info = list(get_single_mutation_safe(aa_seq, wt_seq)),
    Pos = mut_info$Pos,
    WT_AA = mut_info$WT_AA,
    Mut = mut_info$Mut
  ) %>%
  ungroup() %>%
  select(-mut_info) %>%
  # polyQ and polyP processing
  mutate(
    seq_after16 = substr(aa_seq, 17, nchar(aa_seq)),
    n_Q = str_length(str_extract(seq_after16, "^Q+")),
    after_Q = str_remove(seq_after16, "^Q+"),
    polyP_status = case_when(
      str_detect(after_Q, "^P{11}") ~ "polyP",
      str_detect(after_Q, "^\\*P{11}") ~ "nopolyP",
      TRUE ~ NA_character_
    ),
    polyQ_length = n_Q
  ) %>%
  # basic filters
  filter(n_mut_first16 <= 1, n_Q >= 1, !is.na(polyP_status)) %>%
  # assign IDs
  mutate(
    ID = ifelse(is.na(Mut) | Mut == WT_AA, "WT",
                paste0(WT_AA, "-", Pos, "-", Mut))
  )

# ================================
# Determine valid polyQ lengths (≥150 variants for both polyP/nopolyP)
# ================================
valid_lengths <- confident_variants %>%
  group_by(polyQ_length, polyP_status) %>%
  summarise(n_variants = n(), .groups = "drop") %>%
  group_by(polyQ_length) %>%
  filter(n_distinct(polyP_status) == 2, all(n_variants >= 150)) %>%
  pull(polyQ_length)

# ================================
# Keep only valid polyQ lengths
# ================================
confident_variants <- confident_variants %>%
  filter(polyQ_length %in% valid_lengths)

### nucleation score centred to each own  polyQ length and polyP status WT

wt_per_group <- confident_variants %>%
  filter(ID == "WT") %>%
  group_by(polyQ_length, polyP_status) %>%
  summarise(Own_WT_fitness = mean(fitness, na.rm = TRUE), .groups = "drop")

# Join WT values back and normalize
confident_variants <- confident_variants %>%
  filter(!is.na(fitness)) %>%
  group_by(polyQ_length, polyP_status) %>%
  mutate(
    Own_WT_fitness = mean(fitness[ID == "WT"], na.rm = TRUE),
    fitness_norm_to_each_own = fitness - Own_WT_fitness
  ) %>%
  ungroup()

# fitness centred to each WT Q lenght with polyP

confident_variants <- confident_variants %>%
  filter(!is.na(fitness)) %>%
  group_by(polyQ_length) %>%
  mutate(
    Own_WT_Q_length_fitness = fitness[polyP_status == "polyP" & ID == "WT"][1]
  ) %>%
  ungroup() %>%
  mutate(
    fitness_norm_polyQ = fitness - Own_WT_Q_length_fitness
  )

cor_summary <- confident_variants %>%
  filter(!is.na(fitness1_uncorr),
         !is.na(fitness2_uncorr),
         !is.na(fitness3_uncorr)) %>%
  group_by(polyQ_length, polyP_status) %>%
  summarise(
    cor_1_2 = cor(fitness1_uncorr, fitness2_uncorr),
    cor_1_3 = cor(fitness1_uncorr, fitness3_uncorr),
    cor_2_3 = cor(fitness2_uncorr, fitness3_uncorr),
    .groups = "drop"
  )



good_groups <- cor_summary %>%
  filter(cor_1_2 > 0.7 |
           cor_1_3 > 0.7 |
           cor_2_3 > 0.7)

good_groups <- cor_summary %>%
  filter(cor_1_2 > 0.7 &
           cor_1_3 > 0.7 &
           cor_2_3 > 0.7)


confident_variants_filtered <- confident_variants %>%
  semi_join(good_groups,
            by = c("polyQ_length", "polyP_status"))



wt_per_group <- confident_variants_filtered %>%
  filter(ID == "WT") %>%
  group_by(polyQ_length) %>%
  summarise(
    WT_f1 = mean(fitness1_uncorr, na.rm = TRUE),
    WT_f2 = mean(fitness2_uncorr, na.rm = TRUE),
    WT_f3 = mean(fitness3_uncorr, na.rm = TRUE),
    .groups = "drop"
  )

confident_variants_filtered <- confident_variants_filtered %>%
  select(-starts_with("WT_f")) %>%   #remove old WT columns
  left_join(wt_per_group, by = "polyQ_length") %>%
  mutate(
    fitness1_norm = fitness1_uncorr - WT_f1,
    fitness2_norm = fitness2_uncorr - WT_f2,
    fitness3_norm = fitness3_uncorr - WT_f3
  )

confident_variants_filtered$input_mean_count <- rowMeans(confident_variants_filtered[, c("count_e1_s0", "count_e2_s0", "count_e3_s0")], na.rm = TRUE)

confident_variants_filtered$output_mean_count <- rowMeans(confident_variants_filtered[, c("count_e1_s1", "count_e2_s1", "count_e3_s1")], na.rm = TRUE)

confident_variants_filtered$mean_count <- NULL

# Prepare data
df_reps <- confident_variants_filtered %>%
  select(fitness1_norm, fitness2_norm, fitness3_norm, polyQ_length, polyP_status)

df_reps$polyQ_length <- factor(df_reps$polyQ_length)

# Calculate correlation per polyQ_length REP1 VS REP2 
cor_labels <- df_reps %>%
  group_by(polyQ_length) %>%
  summarise(
    R = cor(fitness1_norm, fitness2_norm, use = "complete.obs"),
    p_value = cor.test(fitness1_norm, fitness2_norm)$p.value,
    x_pos = min(fitness1_norm, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    label = paste0("R = ", round(R, 2), "\n", "p = ", signif(p_value, 3))
  )

ggplot(df_reps, aes(x = fitness1_norm, y = fitness2_norm)) +
  
  geom_point(
    size = 2,
    alpha = 0.5,
    color = "grey50"
  ) +
  
  geom_smooth(
    method = "lm",
    se = FALSE,
    color = "black"
  ) +
  
  # Horizontal dashed WT reference line
  geom_hline(
    aes(
      yintercept = 0,
      linetype = ""
    ),
    color = "black",
    show.legend = F
  ) +
  
  # Correlation labels
  geom_text(
    data = cor_labels,
    aes(x = x_pos, y = Inf, label = label),
    inherit.aes = FALSE,
    hjust = 0,
    vjust = 1.2,
    size = 4
  ) +
  
  # Facets
  facet_wrap(
    ~ polyQ_length,
    nrow = 1,
    labeller = labeller(polyQ_length = function(x) paste0(x, "Q"))
  ) +
  
  # Dashed-line legend
  scale_linetype_manual(
    name = "",
    values = "dashed"
  ) +
  
  # Labels
  labs(
    x = "Nucleation Score Replicate 1",
    y = "Nucleation Score Replicate 2",
    title = ""
  ) +
  
  # Theme
  theme_minimal(base_size = 14) +
  
  theme(
    panel.grid = element_blank(),
    
    strip.text = element_text(
      hjust = 0,
      face = "bold",
      size = 14,
      margin = margin(l = 0)
    ),
    
    legend.position = "bottom",
    
    axis.line = element_line(color = "black"),
    axis.ticks = element_line(color = "black"),
    
    panel.border = element_rect(
      color = "black",
      fill = NA
    )
  )

# Save
ggsave(
  filename = file.path(OUT_DIR, "fitness1_vs_fitness2_all_polyQ.png"),
  width = 14,   # wider since now 5 panels
  height = 3.5,
  dpi = 300
)

# Calculate correlation per polyQ_length REP1 VS REP3 
cor_labels <- df_reps %>%
  group_by(polyQ_length) %>%
  summarise(
    R = cor(fitness1_norm, fitness3_norm, use = "complete.obs"),
    p_value = cor.test(fitness1_norm, fitness3_norm)$p.value,
    x_pos = min(fitness1_norm, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    label = paste0("R = ", round(R, 2), "\n", "p = ", signif(p_value, 3))
  )

ggplot(df_reps, aes(x = fitness1_norm, y = fitness3_norm)) +
  
  geom_point(
    size = 2,
    alpha = 0.5,
    color = "grey50"
  ) +
  
  geom_smooth(
    method = "lm",
    se = FALSE,
    color = "black"
  ) +
  
  # Horizontal dashed WT reference line
  geom_hline(
    aes(
      yintercept = 0,
      linetype = ""
    ),
    color = "black",
    show.legend = F
  ) +
  
  # Correlation labels
  geom_text(
    data = cor_labels,
    aes(x = x_pos, y = Inf, label = label),
    inherit.aes = FALSE,
    hjust = 0,
    vjust = 1.2,
    size = 4
  ) +
  
  # Facets
  facet_wrap(
    ~ polyQ_length,
    nrow = 1,
    labeller = labeller(polyQ_length = function(x) paste0(x, "Q"))
  ) +
  
  # Dashed-line legend
  scale_linetype_manual(
    name = "",
    values = "dashed"
  ) +
  
  # Labels
  labs(
    x = "Nucleation Score Replicate 1",
    y = "Nucleation Score Replicate 3",
    title = ""
  ) +
  
  # Theme
  theme_minimal(base_size = 14) +
  
  theme(
    panel.grid = element_blank(),
    
    strip.text = element_text(
      hjust = 0,
      face = "bold",
      size = 14,
      margin = margin(l = 0)
    ),
    
    legend.position = "bottom",
    
    axis.line = element_line(color = "black"),
    axis.ticks = element_line(color = "black"),
    
    panel.border = element_rect(
      color = "black",
      fill = NA
    )
  )

# Save
ggsave(
  filename = file.path(OUT_DIR, "fitness1_vs_fitness3_all_polyQ.png"),
  width = 14,   # wider since now 5 panels
  height = 3.5,
  dpi = 300
)


# Calculate correlation per polyQ_length REP2 VS REP3 
cor_labels <- df_reps %>%
  group_by(polyQ_length) %>%
  summarise(
    R = cor(fitness2_norm, fitness3_norm, use = "complete.obs"),
    p_value = cor.test(fitness2_norm, fitness3_norm)$p.value,
    x_pos = min(fitness2_norm, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    label = paste0("R = ", round(R, 2), "\n", "p = ", signif(p_value, 3))
  )

ggplot(df_reps, aes(x = fitness2_norm, y = fitness3_norm)) +
  
  geom_point(
    size = 2,
    alpha = 0.5,
    color = "grey50"
  ) +
  
  geom_smooth(
    method = "lm",
    se = FALSE,
    color = "black"
  ) +
  
  # Horizontal dashed WT reference line
  geom_hline(
    aes(
      yintercept = 0,
      linetype = ""
    ),
    color = "black",
    show.legend = F
  ) +
  
  # Correlation labels
  geom_text(
    data = cor_labels,
    aes(x = x_pos, y = Inf, label = label),
    inherit.aes = FALSE,
    hjust = 0,
    vjust = 1.2,
    size = 4
  ) +
  
  # Facets
  facet_wrap(
    ~ polyQ_length,
    nrow = 1,
    labeller = labeller(polyQ_length = function(x) paste0(x, "Q"))
  ) +
  
  # Dashed-line legend
  scale_linetype_manual(
    name = "",
    values = "dashed"
  ) +
  
  # Labels
  labs(
    x = "Nucleation Score Replicate 2",
    y = "Nucleation Score Replicate 3",
    title = ""
  ) +
  
  # Theme
  theme_minimal(base_size = 14) +
  
  theme(
    panel.grid = element_blank(),
    
    strip.text = element_text(
      hjust = 0,
      face = "bold",
      size = 14,
      margin = margin(l = 0)
    ),
    
    legend.position = "bottom",
    
    axis.line = element_line(color = "black"),
    axis.ticks = element_line(color = "black"),
    
    panel.border = element_rect(
      color = "black",
      fill = NA
    )
  )

# Save
ggsave(
  filename = file.path(OUT_DIR, "fitness2_vs_fitness3_all_polyQ.png"),
  width = 14,   # wider since now 5 panels
  height = 3.5,
  dpi = 300
)


confident_variants_filtered <- confident_variants_filtered %>%
  group_by(polyQ_length, polyP_status) %>%
  mutate(
    # Compute fitness ranges per group
    fitness_range_iqr = abs(IQR(fitness_norm_to_each_own, na.rm = TRUE)),
    fitness_range_first_toWT = abs(summary(fitness_norm_to_each_own)[[2]]),
    
    # Normalize sigma
    sigma_norm_iqr = sigma / fitness_range_iqr,
    sigma_norm_first_toWT = sigma / fitness_range_first_toWT
  ) %>%
  ungroup()  # remove grouping for downstream plotting


# Compute z-scores, p-values (two-sided), FDR correction, and category assignment
confident_variants_filtered <- confident_variants_filtered %>%
  mutate(
    zscore = fitness_norm_to_each_own / sigma,
    p.adjust = p.adjust(2 * pnorm(-abs(zscore)), method = "BH"),
    sig_10 = p.adjust < 0.1,
    category_10 = case_when(
      sig_10 & fitness_norm_to_each_own < 0 ~ "NS_dec",
      sig_10 & fitness_norm_to_each_own > 0 ~ "NS_inc",
      TRUE ~ "WT-like"
    )
  )

# Create a normalized sigma column per polyQ/polyP group
confident_variants_filtered <- confident_variants_filtered %>%
  group_by(polyQ_length, polyP_status) %>%
  mutate(
    fitness_range_iqr = abs(IQR(fitness_norm_to_each_own, na.rm=TRUE)),
    fitness_range_first_toWT = abs(summary(fitness_norm_to_each_own)[[2]]),
    
    sigma_norm_iqr = as.numeric(sigma / fitness_range_iqr),
    sigma_norm_first_toWT = as.numeric(sigma / fitness_range_first_toWT)
  ) %>%
  ungroup()

confident_variants_filtered_plot <- confident_variants_filtered %>%
  mutate(
    polyP_status = factor(
      polyP_status,
      levels = c("polyP", "nopolyP"),
      labels = c("polyP", "ΔP")
    ),
    polyQ_length = factor(
      paste0(polyQ_length, "Q"),
      levels = paste0(sort(unique(as.numeric(as.character(polyQ_length)))), "Q")
    )
  )

# sigma_norm_iqr
p_sigma_iqr <- ggplot(confident_variants_filtered_plot, aes(x=sigma_norm_iqr)) +
  geom_histogram(
    bins=100,
    aes(fill=factor(category_10, levels=c("NS_inc", "NS_dec", "WT-like", "Bri2_stops22")))
  ) +
  scale_fill_manual(values=c("#7979BE", "#DF9292", "#F2F2F2", "black")) +
  facet_grid(polyQ_length ~ polyP_status) +
  labs(
    title="Sigma normalized to fitness range (IQR per polyQ/polyP)",
    fill="Category_FDR"
  ) +
  scale_x_continuous(limits=c(0,1)) +
  geom_vline(xintercept = 0.35, color="red", linetype="dashed") +
  theme_bw() +
  theme(
    legend.title=element_text(size=14, face="bold"),
    legend.text=element_text(size=14),
    panel.grid.major = element_blank(), 
    panel.grid.minor = element_blank(),
    panel.border = element_blank(), 
    axis.line = element_line(color='black', size=0.25),
    axis.title = element_text(size=16),
    axis.text = element_text(size=14),
    plot.margin = unit(c(0,0,0,0), 'cm')
  )

p_sigma_iqr

ggsave(filename=file.path(OUT_DIR, "p_sigma_iqr.png"),
       plot=p_sigma_iqr, width=7, height=5, dpi=300)

polyQ_dataset <- confident_variants_filtered
polyQ_dataset$Pos <- polyQ_dataset$Pos +1

save(
  polyQ_dataset,
  file = file.path(data_dir, "polyQ_dataset.RData")
)

write.csv(
  polyQ_dataset,
  file = file.path(data_dir, "polyQ_dataset.csv"),
  row.names = FALSE
)







