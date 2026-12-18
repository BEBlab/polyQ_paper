library(dplyr)
library(readr)

# ================================
# DATA DIRECTORY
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
OUT_DIR <- file.path(ROOT, "output/figure_s1")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)


# ================================
# 1. LOAD POLYQ VALIDATION DATA
# ================================
validation_path <- file.path(
  data_dir,
  "polyQ_validation_data.csv"
)

if (!file.exists(validation_path)) {
  stop("Missing required file: ", validation_path)
}

individual_variants <- read_csv(validation_path)

# ================================
# 2. LOAD POLYQ DATASET
# ================================
polyQ_path <- file.path(
  data_dir,
  "polyQ_dataset.csv"
)

if (!file.exists(polyQ_path)) {
  stop("Missing required file: ", polyQ_path)
}

polyQ_dataset <- read_csv(polyQ_path)



polyQ_dataset <- polyQ_dataset %>%
 filter(sigma_norm_iqr < 0.35)


fitness_cols <- c("fitness1_uncorr", "fitness2_uncorr", "fitness3_uncorr")


# -----------------------------
# 4️⃣ Join normalized fitness into polyQ_df
# -----------------------------
polyQ_individual_dataset <- individual_variants %>%
  left_join(
    polyQ_dataset %>%
      select(polyQ_length, polyP_status, ID,
             fitness1_uncorr, fitness2_uncorr, fitness3_uncorr,
             fitness1_uncorr, fitness2_uncorr, fitness3_uncorr),
    by = c("polyQ_length", "polyP_status", "ID")
  )

# -----------------------------
# 5️⃣ Save updated CSV
# -----------------------------
write_csv(polyQ_individual_dataset, file.path(OUT_DIR, "polyQ_individual_dataset.csv"))


# Load your CSV
df <- read.csv(file.path(OUT_DIR, "polyQ_individual_dataset.csv"))


# Calculate mean and standard error
df <- df %>%
  rowwise() %>%
  mutate(
    growth_mean = mean(c(growth_rep1, growth_rep2, growth_rep3), na.rm = TRUE),
    growth_se   = sd(c(growth_rep1, growth_rep2, growth_rep3), na.rm = TRUE) / sqrt(3),
    fitness_mean = mean(c(fitness1_uncorr, fitness2_uncorr, fitness3_uncorr), na.rm = TRUE),  # keep fitness2_uncorr as is
    fitness_se   = sd(c(fitness1_uncorr, fitness2_uncorr, fitness3_uncorr), na.rm = TRUE) / sqrt(3)
  )

# Prepare correlation labels per facet with proper positioning
cor_labels <- df %>%
  group_by(polyQ_length) %>%
  summarise(
    R = cor(fitness_mean, growth_mean, use = "complete.obs"),
    p_value = cor.test(fitness_mean, growth_mean)$p.value,
    x_pos = max(fitness_mean, na.rm = TRUE),  # max per polyQ
    y_pos = max(growth_mean, na.rm = TRUE),   # max per polyQ
    .groups = "drop"
  ) %>%
  mutate(
    label = paste0("R = ", round(R, 2), "\n", "p = ", signif(p_value, 3)),
    polyQ_label = case_when(
      polyQ_length == 25 ~ "25Q",
      polyQ_length == 45 ~ "45Q",
      TRUE ~ as.character(polyQ_length)
    )
  )


# -----------------------
# 25Q plot (inverted axes)
# -----------------------


df_25Q <- df %>% filter(polyQ_length == 25)

plot_25Q <- ggplot(df_25Q, aes(x = growth_mean, y = fitness_mean)) +
  
  geom_point(
    size = 2,
    alpha = 0.5,
    color = "grey50"
  ) +
  
  geom_errorbar(
    aes(
      ymin = fitness_mean - fitness_se,
      ymax = fitness_mean + fitness_se
    ),
    width = 0.1,
    color = "grey50",
    alpha = 0.5
  ) +
  
  geom_errorbarh(
    aes(
      xmin = growth_mean - growth_se,
      xmax = growth_mean + growth_se
    ),
    height = 0.1,
    color = "grey50",
    alpha = 0.5
  ) +
  
  geom_smooth(
    method = "lm",
    se = FALSE,
    color = "black"
  ) +
  
  geom_hline(
    aes(
      yintercept = 10,
      linetype = ""
    ),
    color = "white",
    size = 0,
    show.legend = F
  ) +
  
  geom_text(
    aes(
      x = min(growth_mean, na.rm = TRUE),
      y = Inf,
      label = paste0(
        "R = ",
        round(cor(growth_mean, fitness_mean,
                  use = "complete.obs"), 2),
        "\n",
        "p = ",
        format(
          cor.test(growth_mean, fitness_mean)$p.value,
          scientific = TRUE,
          digits = 2
        )
      )
    )
  ,
    hjust = 0,
    vjust = 1.2,
    size = 4
  ) +
  
  scale_linetype_manual(
    name = "",
    values = "dashed"
  ) +
  ylim(-3,0.8)+
  xlim(0,3)+
  
  labs(
    x = "Relative Growth (%)\n(-URA-ADE/-URA)",
    y = "Nucleation Score",
    title = "25Q"
  ) +
  
  theme_minimal(base_size = 14) +
  
  theme(
    panel.grid = element_blank(),
    axis.title.x = element_text(size = 16),
    axis.title.y = element_text(size = 16),
    
    plot.title = element_text(
      hjust = 0,
      face = "bold",
      size = 16
    ),
    
    legend.position = "bottom",
    
    axis.line = element_line(color = "black"),
    axis.ticks = element_line(color = "black"),
    
    panel.border = element_rect(
      color = "black",
      fill = NA
    )
  )


plot_25Q

ggsave(
  filename = file.path(OUT_DIR, "plot_25Q.png"),
  plot = plot_25Q,
  width = 3.5,
  height = 3.5,
  dpi = 300
)

# -----------------------
# 45Q plot (inverted axes)
# -----------------------

df_45Q <- df %>% filter(polyQ_length == 45)

plot_45Q <- ggplot(df_45Q, aes(x = growth_mean, y = fitness_mean)) +
  
  geom_point(
    size = 2,
    alpha = 0.5,
    color = "grey50"
  ) +
  
  geom_errorbar(
    aes(
      ymin = fitness_mean - fitness_se,
      ymax = fitness_mean + fitness_se
    ),
    width = 0.1,
    color = "grey50",
    alpha = 0.5
  ) +
  
  geom_errorbarh(
    aes(
      xmin = growth_mean - growth_se,
      xmax = growth_mean + growth_se
    ),
    height = 0.1,
    color = "grey50",
    alpha = 0.5
  ) +
  
  geom_smooth(
    method = "lm",
    se = FALSE,
    color = "black"
  ) +
  
  geom_hline(
    aes(
      yintercept = 10,
      linetype = ""
    ),
    color = "white",
    size = 0,
    show.legend = F
  ) +
  
  geom_text(
    aes(
      x = min(growth_mean, na.rm = TRUE),
      y = Inf,
      label = paste0(
        "R = ",
        round(cor(growth_mean, fitness_mean,
                  use = "complete.obs"), 2),
        "\n",
        "p = ",
        format(
          cor.test(growth_mean, fitness_mean)$p.value,
          scientific = TRUE,
          digits = 2
        )
      )
    )
  ,
    hjust = 0,
    vjust = 1.2,
    size = 4
  ) +
  
  scale_linetype_manual(
    name = "",
    values = "dashed"
  ) +
  ylim(-3.9,0.8)+
  
  labs(
    x = "Relative Growth (%)\n(-URA-ADE/-URA)",
    y = "Nucleation Score",
    title = "45Q"
  ) +
  
  theme_minimal(base_size = 14) +
  
  theme(
    panel.grid = element_blank(),
    axis.title.x = element_text(size = 16),
    axis.title.y = element_text(size = 16),
    
    plot.title = element_text(
      hjust = 0,
      face = "bold",
      size = 16
    ),
    
    legend.position = "bottom",
    
    axis.line = element_line(color = "black"),
    axis.ticks = element_line(color = "black"),
    
    panel.border = element_rect(
      color = "black",
      fill = NA
    )
  ) +
  scale_x_continuous(
    labels = scales::label_number(accuracy = 0.5)
  )


plot_45Q

ggsave(
  filename = file.path(OUT_DIR, "plot_45Q.png"),
  plot = plot_45Q,
  width = 3.5,
  height = 3.5,
  dpi = 300
)
