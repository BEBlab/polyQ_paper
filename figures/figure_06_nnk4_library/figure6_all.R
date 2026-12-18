# =============================================================================
# figure6_all.R - every panel of Figure 6 and Supplementary Figure 6
#
# Run this file from the directory that holds 00_setup.R and data_required/.
# It loads the data once, builds each panel as a named object, saves them all
# at their final printed size, and optionally assembles the composite figures.
#
#   source("figure6_all.R")                  # everything
#   PANELS$fig6b                             # one panel, to look at
#
# Structure:
#   1   setup and data
#   2   Figure 6 panels
#   3   Supplementary Figure 6 panels
#   4   save every panel
#   5   assemble the composite figures
#
# To change a size, edit the layout table in section 4 - the sizes live in one
# place, not scattered through the plotting code.
# =============================================================================

## =============================================================== 1. setup ==

suppressPackageStartupMessages({
  library(readr); library(dplyr); library(tidyr); library(purrr)
  library(stringr); library(ggplot2); library(ggpubr); library(ggrepel)
  library(scales)
})

## --------------------------------------------------------------- bootstrap --
## Find the repository root (the folder that holds R/00_setup.R) by walking
## up from wherever R happens to be, then load the shared code. This is what
## lets the script run from the repository root, from its own folder, or from
## RStudio's "Source" button, without a single absolute path.
local({
  root <- "."
  for (i in 1:5) {
    if (file.exists(file.path(root, "R", "00_setup.R"))) break
    root <- file.path(root, "..")
  }
  if (!file.exists(file.path(root, "R", "00_setup.R")))
    stop("R/00_setup.R not found - run this from inside the repository.")
  assign("ROOT", normalizePath(root, winslash = "/"), envir = globalenv())
})

source(file.path(ROOT, "R", "00_setup.R"))
source(file.path(ROOT, "R", "01_collaborator_panels.R"))

FIG_DIR <- file.path(ROOT, "output/figure_06")
## Created here, not left to save_fig(): this script writes csv files while
## it builds the panels, before anything is saved.
dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)

PANELS <- list()   # every panel lands here, by name

## ------------------------------------------------------------ input files --

variants_path <- file.path(DATA_DIR, "polyQ_DMS_14LKSF17.csv")
motif_results_file  <- file.path(DATA_DIR, "all_motif_results.csv")
substantial_file    <- file.path(DATA_DIR, "substantial_motifs.csv")
parameters_file     <- file.path(DATA_DIR, "motif_analysis_parameters.csv")
## Panel 6A is made outside R (BioRender) and comes in as an image. Put it in
## data_required/ under this name, or change the name here.
## 6A is drawn as vector art. The SVG is preferred: it is placed at whatever
## size the layout asks for without pixelating. The PNG is the fallback for
## machines without the rsvg or magick packages.
## The artwork is version-controlled with the script, in schematic/; a copy in
## data_required/ still wins if one is there, so a newer export does not need
## to be committed to be used.
schematic_dir <- file.path(ROOT, "figures/figure_06_nnk4_library/schematic")
schematic_svg <- local({
  in_data <- file.path(DATA_DIR, "Figure_6A_library_design.svg")
  if (file.exists(in_data)) in_data
  else file.path(schematic_dir, "Figure_6A_library_design.svg")
})
schematic_file <- sub("\\.svg$", ".png", schematic_svg)

## The collaborator's panels (the ddG / AGGRESCAN surfaces and the regression)
## read from htt_results_medianref/; the paths live in
## 01_collaborator_panels.R, so there is nothing to set here.

required <- c(variants_path, motif_results_file, substantial_file,
              parameters_file)
missing  <- required[!file.exists(required)]
if (length(missing)) {
  stop("Missing required files:\n", paste(missing, collapse = "\n"))
}

## ------------------------------------------------------------------ data --
## Loaded and prepared once. Every panel reads from these objects, so a change
## to the filtering or normalisation propagates to the whole figure.

EXCLUDED_LENGTH <- 9      # 9Q dropped throughout
SHORT_MAX       <- 27     # boundary between short and expanded

df <- read_csv(variants_path, show_col_types = FALSE) %>%
  filter(polyQ_length != EXCLUDED_LENGTH)

variants <- df %>%
  filter(count_e1_s1 >= 1, count_e2_s1 >= 1, count_e3_s1 >= 1) %>%
  group_by(polyQ_length) %>%
  mutate(fitness_norm = (fitness_mean - mean(fitness_mean, na.rm = TRUE)) /
           sd(fitness_mean, na.rm = TRUE)) %>%
  ungroup() %>%
  mutate(AA1 = substr(aa_seq, 13, 13),   # L14
         AA2 = substr(aa_seq, 14, 14),   # K15
         AA3 = substr(aa_seq, 15, 15),   # S16
         AA4 = substr(aa_seq, 16, 16))   # F17

POS_LEVELS <- c("L14", "K15", "S16", "F17")
POS_LABELS <- c(L14 = "Pos 14", K15 = "Pos 15",
                S16 = "Pos 16", F17 = "Pos 17")

AA_ORDER <- rev(c("A","V","L","I","M","F","W","Y",
                  "S","T","N","Q","C",
                  "K","R","H", "D","E", "G","P"))

aa_effects <- variants %>%
  pivot_longer(AA1:AA4, names_to = "Position", values_to = "AA") %>%
  group_by(polyQ_length, Position, AA) %>%
  summarise(mean_effect = mean(fitness_norm, na.rm = TRUE),
            n  = n(),
            se = sd(fitness_norm, na.rm = TRUE) / sqrt(n()),
            .groups = "drop") %>%
  mutate(
    Position = factor(recode(Position, AA1 = "L14", AA2 = "K15",
                             AA3 = "S16", AA4 = "F17"), levels = POS_LEVELS),
    polyQ_length = factor(polyQ_length, levels = sort(unique(polyQ_length))),
    AA_class = case_when(
      AA %in% c("A","V","L","I","M","F","W","Y") ~ "Hydrophobic",
      AA %in% c("S","T","N","Q","C")             ~ "Polar",
      AA %in% c("K","R","H","D","E")             ~ "Charged",
      AA == "G" ~ "Glycine",
      AA == "P" ~ "Proline",
      TRUE ~ NA_character_)
  )

## motif-level tables
motif_change        <- read_csv(motif_results_file, show_col_types = FALSE)
substantial_motifs  <- read_csv(substantial_file,   show_col_types = FALSE)
analysis_parameters <- read_csv(parameters_file,    show_col_types = FALSE)
background_delta    <- analysis_parameters$background_delta[1]

motif_classes <- motif_change %>%
  distinct(ID, .keep_all = TRUE) %>%
  mutate(class = case_when(substantial & direction == "Increase" ~ "Gain",
                           substantial & direction == "Decrease" ~ "Loss",
                           TRUE ~ "Neutral"),
         class = factor(class, levels = CLASS_ORDER)) %>%
  select(ID, class, delta, direction, substantial)

motif_properties <- df %>%
  filter(!is.na(ID), nchar(ID) == 4) %>%
  distinct(ID, .keep_all = TRUE) %>%
  select(-any_of(c("class", "delta", "direction", "substantial"))) %>%
  inner_join(motif_classes, by = "ID") %>%
  mutate(class = factor(class, levels = CLASS_ORDER))

class_counts <- motif_properties %>% distinct(ID, class) %>%
  count(class, .drop = FALSE)
class_labels <- setNames(paste0(class_counts$class,
                                " (n = ", class_counts$n, ")"),
                         as.character(class_counts$class))
class_comparisons <- list(c("Gain", "Loss"), c("Gain", "Neutral"),
                          c("Loss", "Neutral"))

write_csv(motif_properties,
          file.path(DATA_DIR, "classified_motif_properties.csv"))

## ==================================================== 2. Figure 6 panels ==

## ---- images made outside R -------------------------------------------------
## Some panels are produced elsewhere (BioRender, Python). They are brought in
## as images so the whole figure can be assembled in one place. They are placed,
## not redrawn: export each at the width it will occupy and at 600 dpi or
## better, because a raster is the one element that cannot be enlarged later
## without losing quality.

## ---- 6A  library design schematic -----------------------------------------
## Vector if available, raster otherwise.

if (file.exists(schematic_svg) && file.exists(schematic_file) &&
    file.mtime(schematic_file) < file.mtime(schematic_svg)) {
  message("panel 6A: the PNG in data_required/ is older than the SVG - ",
          "if the SVG cannot be read, the stale PNG is what you will get.")
}

PANELS$fig6a <- if (file.exists(schematic_svg)) {
  image_panel(schematic_svg, "6A")
} else {
  image_panel(schematic_file, "6A")
}

## ---- the collaborator's rows: ddG / AGGRESCAN ------------------------------
## These come after the user's own panels in the figure, as in the text: the
## library and the motifs first, then the structural and aggregation
## predictors.
##
## The surface arrives already fitted and masked in the collaborator's
## R_surface_grid.csv, so nothing is refitted here: fit_masked is plotted as it
## comes. Blank cells are regions the fit does not support, not regions of low
## nucleation - say so in the legend. Loader and panel builder live in
## 01_collaborator_panels.R, shared with Figure 5, so both figures' surfaces
## are drawn by exactly the same code.

surf6 <- load_surface(MAIN_STRUCTURE, "last4mutations")
reg6  <- load_regression(MAIN_STRUCTURE, "last4mutations")
var6  <- load_variants(MAIN_STRUCTURE, "last4mutations")

if (!is.null(surf6)) {
  message("surfaces: polyQ panels found - ",
          paste(levels(surf6$polyQ), collapse = ", "))
  PANELS$fig6_surf <- surface_panel(surf6, "row",
                                    title = STRUCTURE_LABELS[[MAIN_STRUCTURE]])
}
if (!is.null(reg6)) {
  PANELS$fig6_reg <- regression_panel(
    reg6, title = STRUCTURE_LABELS[[MAIN_STRUCTURE]])
}

## A check version with the real variants on top: not for publication, it is
## there to show how much data sits behind each region of the surface before
## anything about it goes into the text.
if (!is.null(PANELS$fig6_surf) && !is.null(var6)) {
  PANELS$fig6_surf_check <- PANELS$fig6_surf +
    geom_point(data = var6, aes(ddg, agg), inherit.aes = FALSE,
               size = 0.2, colour = "black", alpha = 0.5)
}

## The monomer equivalents, and the AGGRESCAN-class stratification, go in the
## supplementary figure.
surf6_mon <- load_surface(SUPP_STRUCTURE, "last4mutations")
reg6_mon  <- load_regression(SUPP_STRUCTURE, "last4mutations")

if (!is.null(surf6_mon)) {
  PANELS$supp6_surf <- surface_panel(surf6_mon, "row",
                                     title = STRUCTURE_LABELS[[SUPP_STRUCTURE]])
}
if (!is.null(reg6_mon)) {
  PANELS$supp6_reg <- regression_panel(
    reg6_mon, title = STRUCTURE_LABELS[[SUPP_STRUCTURE]])
}

if (!is.null(var6)) {
  message("stratifying the tetramer variants by AGGRESCAN class")
  strat6 <- stratified_r(var6, AAP_BREAKS_LAST4)
  PANELS$supp6_strat <- stratified_panel(
    strat6, title = STRUCTURE_LABELS[[MAIN_STRUCTURE]])
  if (!is.null(strat6)) {
    write_csv(strat6, file.path(FIG_DIR, "Figure_6_stratified_r_tetramer.csv"))
  }
}

## ---- 6B  amino-acid class distribution, by position ------------------------

class_effects <- aa_effects %>%
  filter(AA_class %in% c("Hydrophobic", "Polar", "Charged")) %>%
  mutate(AA_class = factor(AA_class,
                           levels = c("Hydrophobic", "Polar", "Charged")))

kw_results <- class_effects %>%
  group_by(Position) %>%
  summarise(p_value = kruskal.test(mean_effect ~ AA_class)$p.value,
            .groups = "drop") %>%
  mutate(label = case_when(p_value < 0.001 ~ "***",
                           p_value < 0.01  ~ "**",
                           p_value < 0.05  ~ "*",
                           TRUE            ~ "ns"))

PANELS$fig6b <- ggplot(class_effects, aes(AA_class, mean_effect)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_violin(fill = "grey85", colour = "black", trim = FALSE) +
  geom_jitter(width = 0.08, height = 0, alpha = 0.65) +
  geom_text(data = kw_results, aes(x = 2, y = Inf, label = label),
            inherit.aes = FALSE, vjust = 1.4, size = STAT_SIZE) +
  facet_wrap(~ Position, nrow = 1,
             labeller = as_labeller(POS_LABELS)) +
  labs(x = NULL, y = "Mean normalized nucleation") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

## ---- 6D  correlation of properties with nucleation, across polyQ ----------

corr_df <- df %>%
  group_by(polyQ_length) %>%
  summarise(Helicity       = cor(mean_helicity, fitness_mean,
                                 method = "pearson", use = "complete.obs"),
            Hydrophobicity = cor(PC1, fitness_mean,
                                 method = "pearson", use = "complete.obs"),
            .groups = "drop") %>%
  pivot_longer(c(Helicity, Hydrophobicity),
               names_to = "Property", values_to = "Correlation") %>%
  mutate(polyQ_length = factor(polyQ_length,
                               levels = sort(unique(polyQ_length))))

q_boundary <- which(levels(corr_df$polyQ_length) == as.character(SHORT_MAX))

PANELS$fig6d <- ggplot(corr_df, aes(polyQ_length, Correlation,
                                    colour = Property, group = Property)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey60") +
  geom_vline(xintercept = q_boundary, linetype = "dashed", colour = "black") +
  geom_line() +
  geom_point() +
  scale_colour_manual(values = PROPERTY_COLS) +
  labs(x = "PolyQ length", y = "Pearson correlation (r)", colour = NULL) +
  legend_inside(0.05, 0.95, c(0, 1))

## ---- 6E  distribution of motif changes ------------------------------------

histogram_data <- motif_change %>%
  filter(is.finite(delta)) %>%
  mutate(plot_class = case_when(
            substantial & direction == "Decrease" ~ "Decrease",
            substantial & direction == "Increase" ~ "Increase",
            TRUE ~ "Other"),
         plot_class = factor(plot_class,
                             levels = c("Decrease", "Increase", "Other")))

hist_counts <- count(histogram_data, plot_class, .drop = FALSE)
n_of <- function(cl) hist_counts$n[hist_counts$plot_class == cl]

PANELS$fig6e <- ggplot(histogram_data, aes(delta, fill = plot_class)) +
  geom_histogram(bins = 35, colour = "black",
                 linewidth = pt_line(LINE_PT)) +
  geom_vline(xintercept = background_delta, colour = "black") +
  geom_vline(xintercept = 0, colour = "black", linetype = "dotted") +
  scale_fill_manual(
    values = c(Decrease = unname(CLASS_COLS["Loss"]),
               Increase = unname(CLASS_COLS["Gain"]),
               Other    = unname(CLASS_COLS["Neutral"])),
    breaks = c("Decrease", "Increase", "Other"),
    labels = c(paste0("Loss (n = ", n_of("Decrease"), ")"),
               paste0("Gain (n = ", n_of("Increase"), ")"),
               "Other motifs"),
    drop = FALSE) +
  labs(x = expression(Delta * "NS = expanded - short"),
       y = "Number of motifs", fill = NULL) +
  legend_inside(0.03, 0.97, c(0, 1))

## ---- 6F  PC1 (hydrophobicity) by motif class ------------------------------

PANELS$fig6f <- motif_properties %>%
  filter(is.finite(PC1)) %>%
  ggplot(aes(class, PC1, fill = class)) +
  geom_violin(trim = TRUE, alpha = 0.65, colour = "black") +
  geom_boxplot(width = 0.15, outlier.shape = NA, fill = "white") +
  geom_jitter(width = 0.12, alpha = 0.25) +
  stat_compare_means(comparisons = class_comparisons, method = "wilcox.test",
                     label = "p.signif", size = STAT_SIZE,
                     tip.length = 0.01, vjust = 0.4) +
  scale_fill_manual(values = CLASS_COLS, labels = class_labels, drop = FALSE) +
  coord_cartesian(ylim = c(-10, 25)) +
  labs(x = NULL, y = "PC1 (hydrophobicity)") +
  theme(legend.position = "none")

## ---- 6G  amino-acid frequency by motif class ------------------------------

motif_amino_acids <- function(data) {
  data %>%
    distinct(ID, .keep_all = TRUE) %>%
    filter(!is.na(ID), nchar(ID) == 4) %>%
    mutate(amino_acid = strsplit(ID, "")) %>%
    unnest(amino_acid)
}

aa_by_class <- motif_amino_acids(motif_properties) %>%
  count(class, amino_acid, name = "count") %>%
  group_by(class) %>%
  mutate(frequency = count / sum(count)) %>%
  ungroup()

PANELS$fig6g <- ggplot(aa_by_class,
                       aes(amino_acid, frequency, fill = class)) +
  geom_col(position = position_dodge(width = 0.8), colour = "black",
           linewidth = pt_line(LINE_PT)) +
  scale_fill_manual(values = CLASS_COLS, labels = class_labels, drop = FALSE) +
  labs(x = "Amino acid", y = "Frequency", fill = NULL) +
  legend_inside(0.02, 0.97, c(0, 1))

## ---- 6H  sequence logos, Gain versus Loss ---------------------------------
## Two logos side by side, built with patchwork rather than ggarrange so the
## plot areas align with the rest of the figure and the y axis is shared.

if (requireNamespace("ggseqlogo", quietly = TRUE)) {
  library(ggseqlogo)

  gain_motifs <- motif_classes %>%
    filter(class == "Gain", !is.na(ID), nchar(ID) == 4) %>%
    pull(ID) %>% unique()

  loss_motifs <- motif_classes %>%
    filter(class == "Loss", !is.na(ID), nchar(ID) == 4) %>%
    pull(ID) %>% unique()

  if (length(gain_motifs) == 0 || length(loss_motifs) == 0) {
    stop("No Gain or no Loss motifs available for the sequence logos.")
  }

  message("logos: ", length(gain_motifs), " Gain, ",
          length(loss_motifs), " Loss motifs")

  logo_panel <- function(motifs, title, show_y = TRUE) {
    p <- ggseqlogo(motifs, method = "probability") +
      scale_x_continuous(breaks = 1:4, labels = c("14", "15", "16", "17")) +
      scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
      labs(x = "Position",
           y = if (show_y) "Amino-acid frequency" else NULL,
           title = paste0(title, " (n = ", length(motifs), ")")) +
      theme_nature() +
      theme(plot.title = element_text(hjust = 0.5, size = BASE_PT),
            legend.position = "none")
    if (!show_y) {
      p <- p + theme(axis.text.y = element_blank(),
                     axis.ticks.y = element_blank())
    }
    p
  }

  p_gain_logo <- logo_panel(gain_motifs, "Gain", show_y = TRUE)
  p_loss_logo <- logo_panel(loss_motifs, "Loss", show_y = FALSE)

  if (requireNamespace("patchwork", quietly = TRUE)) {
    PANELS$fig6h <- patchwork::wrap_plots(p_gain_logo, p_loss_logo, ncol = 2)
  } else {
    PANELS$fig6h <- p_gain_logo       # fallback: the two saved separately
    PANELS$fig6h_loss <- p_loss_logo
  }

} else {
  message("ggseqlogo not installed - sequence logo panel skipped. ",
          "install.packages(\"ggseqlogo\")")
}

## ======================================= 3. Supplementary Figure 6 panels ==

## ---- S6A  amino-acid effect heatmap ---------------------------------------

PANELS$supp6a <- aa_effects %>%
  mutate(AA = factor(AA, levels = AA_ORDER)) %>%
  ggplot(aes(polyQ_length, AA, fill = mean_effect)) +
  geom_tile(colour = "white", linewidth = pt_line(0.25)) +
  facet_wrap(~ Position, nrow = 1, labeller = as_labeller(POS_LABELS)) +
  scale_fill_gradient2(low = "#B2182B", mid = "white", high = "#2166AC",
                       midpoint = 0, limits = c(-2.5, 2.5),
                       oob = scales::squish,
                       name = "Normalized\nnucleation") +
  labs(x = "PolyQ length", y = "Amino acid") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "right")

## ---- S6B  correlation of each principal component with nucleation ---------

PCs <- paste0("PC", 1:20)

PANELS$supp6b <- df %>%
  group_by(polyQ_length) %>%
  summarise(across(all_of(PCs),
                   ~ cor(.x, fitness_mean, method = "pearson",
                         use = "complete.obs")), .groups = "drop") %>%
  pivot_longer(all_of(PCs), names_to = "PC", values_to = "Correlation") %>%
  mutate(PC = factor(PC, levels = PCs),
         polyQ_length = factor(polyQ_length,
                               levels = sort(unique(polyQ_length)))) %>%
  ggplot(aes(PC, polyQ_length, fill = Correlation)) +
  geom_tile(colour = "white", linewidth = pt_line(0.25)) +
  scale_x_discrete(labels = 1:20) +
  scale_fill_gradient2(low = "#B2182B", mid = "white", high = "#2166AC",
                       midpoint = 0, limits = c(-1, 1),
                       name = "Pearson r") +
  labs(x = "Principal component", y = "PolyQ length") +
  theme(legend.position = "right")

## ---- S6C / S6D  nucleation against PC1 and against helicity ---------------

corr_label <- function(data, xvar) {
  data %>%
    group_by(polyQ_length) %>%
    summarise(r = cor(.data[[xvar]], fitness_mean, method = "pearson",
                      use = "complete.obs"),
              p = cor.test(.data[[xvar]], fitness_mean,
                           method = "pearson")$p.value,
              label = sprintf("r = %.2f\nP = %.2g", r, p),
              .groups = "drop")
}

scatter_panel <- function(xvar, xlab, line_colour) {
  ggplot(df, aes(.data[[xvar]], fitness_mean)) +
    geom_point(alpha = 0.4) +
    geom_smooth(method = "lm", formula = y ~ x, se = FALSE,
                colour = line_colour) +
    geom_text(data = corr_label(df, xvar),
              aes(x = Inf, y = Inf, label = label), inherit.aes = FALSE,
              hjust = 1.1, vjust = 1.2, size = STAT_SIZE) +
    facet_wrap(~ polyQ_length) +
    ## Three x breaks: nine facets in three columns leave each one narrow
    ## enough that the default breaks overlap. The y scale gets headroom at
    ## the top so the r and P label does not land on the points.
    scale_x_continuous(breaks = scales::breaks_pretty(n = 3)) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.22))) +
    labs(x = xlab, y = "Nucleation score")
}

PANELS$supp6c <- scatter_panel("PC1", "PC1 (hydrophobicity)", "black")
PANELS$supp6d <- scatter_panel("mean_helicity", "Mean helicity", "grey50")

## ---- S6E  mean helicity by motif class ------------------------------------

PANELS$supp6e <- motif_properties %>%
  filter(is.finite(mean_helicity)) %>%
  ggplot(aes(class, mean_helicity, fill = class)) +
  geom_violin(trim = TRUE, alpha = 0.65, colour = "black") +
  geom_boxplot(width = 0.15, outlier.shape = NA, fill = "white") +
  geom_jitter(width = 0.12, alpha = 0.25) +
  stat_compare_means(comparisons = class_comparisons, method = "wilcox.test",
                     label = "p.signif", size = STAT_SIZE,
                     label.y = c(6.5, 7.8, 9), tip.length = 0.01) +
  scale_fill_manual(values = CLASS_COLS, labels = class_labels, drop = FALSE) +
  coord_cartesian(ylim = c(0, 10)) +
  labs(x = NULL, y = "Mean helicity") +
  theme(legend.position = "none")

## ============================================= 4. save every panel, sized ==
## All the sizes live in this table. Widths are fractions of the Nature
## column widths; heights are in mm. Edit here, nowhere else.

LAYOUT <- tribble(
  ~panel,     ~file,                              ~width,     ~height,
  "fig6a",    "Figure_6A_library_design",         W2 / 2,     79,
  "fig6b",    "Figure_6B_AA_class_distribution",  W2 * 2/3,   45,
  "fig6d",    "Figure_6D_property_correlations",  W2 / 3,     45,
  "fig6e",    "Figure_6E_delta_histogram",        W2 / 3,     45,
  "fig6f",    "Figure_6F_PC1_by_class",           W2 / 4,     45,
  "fig6g",    "Figure_6G_AA_frequency",           W2 / 2,     45,
  "fig6h",    "Figure_6H_sequence_logos",         W2 / 2,     45,
  "fig6_surf", "Figure_6_surfaces_tetramer",       W2 * 0.62,  48,
  "fig6_reg",  "Figure_6_regression_tetramer",     W2 * 0.38,  48,
  "fig6_surf_check", "Figure_6_surfaces_with_variants", W2 * 0.62, 48,
  "supp6a",   "Supp_6A_AA_effects_heatmap",       W2,         70,
  "supp6b",   "Supp_6B_PC_correlation_heatmap",   W1_5,       65,
  "supp6c",   "Supp_6C_nucleation_vs_PC1",        W1_5,       85,
  "supp6d",   "Supp_6D_nucleation_vs_helicity",   W1_5,       85,
  "supp6e",   "Supp_6E_helicity_by_class",        W2 / 4,     45,
  "supp6_surf",  "Supp_6_surfaces_monomer",       W2 * 0.62,  48,
  "supp6_reg",   "Supp_6_regression_monomer",     W2 * 0.38,  48,
  "supp6_strat", "Supp_6_stratified_tetramer",    W2 * 0.45,  48
)

walk(seq_len(nrow(LAYOUT)), function(i) {
  row <- LAYOUT[i, ]
  if (is.null(PANELS[[row$panel]])) {
    message("skipped (not built): ", row$panel)
    return(invisible(NULL))
  }
  save_fig(PANELS[[row$panel]], row$file, row$width, row$height)
})

## ======================================== 5. assemble the composite figure ==
## Assembling in R rather than placing PNGs by hand is what actually makes the
## panels align: patchwork gives them a shared coordinate system, so axes line
## up and every panel keeps the type size it was drawn with. Panel letters are
## added here, at 8 pt bold, instead of in each panel.

if (requireNamespace("patchwork", quietly = TRUE)) {
  library(patchwork)

  ## Figure 6, general to specific, as in the text:
  ## Row 1: the library schematic beside the per-position panel.
  ## Row 2: the ddG / AGGRESCAN surfaces and the weighted regression.
  ## Row 3: the three motif property panels.
  ## Row 4: the sequence logos.
  ##
  ## A missing panel becomes a labelled placeholder rather than plot_spacer(),
  ## for two reasons: the slot keeps its height, so the layout you are looking
  ## at is the final one, and it still takes a panel letter, so the lettering
  ## does not shift when the panel arrives.
  ## One flat layout rather than four rows nested inside it. Nesting is what
  ## lets a row carry its own widths, but patchwork treats a nested patchwork
  ## as a single element when it letters the figure, so four nested rows get
  ## four letters between them instead of one per panel. A design string gives
  ## each panel its own columns and keeps the figure flat, so every panel
  ## still takes a letter of its own.
  ##
  ## Twelve columns. Row 1: schematic, per-position distribution. Row 2: the
  ## surfaces and the weighted regression. Row 3: the three motif panels.
  ## Row 4: the sequence logos.
  design6 <- "
    AAAAAABBBBBB
    CCCCCCCCDDDD
    EEEEEFFFFGGG
    HHHHHHIIIIII
  "

  fig6 <- wrap_plots(
    slot(PANELS$fig6a, "6a schematic"),
    slot(PANELS$fig6b),
    slot(PANELS$fig6_surf, "ddG / AGGRESCAN surfaces"),
    slot(PANELS$fig6_reg, "weighted regression"),
    slot(PANELS$fig6d),
    slot(PANELS$fig6e),
    slot(PANELS$fig6f),
    slot(PANELS$fig6g),
    slot(PANELS$fig6h),
    design = design6,
    heights = c(1.35, 1.05, 0.95, 0.95)) +
    plot_annotation(tag_levels = "a") &
    theme(plot.tag = element_text(size = PANEL_PT, face = "bold"))

  save_fig(fig6, "Figure_6_composite", width = W2, height = 185)

  ## Supplementary 6, ending on the helicity-by-class panel. Ten columns.
  designS6 <- "
    AAAAAAAAAA
    BBBBCCCDDD
    EEEEEEFFFF
    GGGGGGHHHH
  "

  supp6 <- wrap_plots(
    slot(PANELS$supp6a),
    slot(PANELS$supp6b),
    slot(PANELS$supp6c),
    slot(PANELS$supp6d),
    slot(PANELS$supp6_surf, "monomer surfaces"),
    slot(PANELS$supp6_reg, "monomer regression"),
    slot(PANELS$supp6_strat, "r by AGGRESCAN class"),
    slot(PANELS$supp6e),
    design = designS6,
    heights = c(1.3, 1.1, 1, 0.95)) +
    plot_annotation(tag_levels = "a") &
    theme(plot.tag = element_text(size = PANEL_PT, face = "bold"))

  save_fig(supp6, "Supp_Figure_6_composite", width = W2, height = 215)

} else {
  message("patchwork not installed - composite figures skipped. ",
          "install.packages(\"patchwork\") to build them.")
}

message("\nDone. Panels in ", normalizePath(FIG_DIR), "/")
