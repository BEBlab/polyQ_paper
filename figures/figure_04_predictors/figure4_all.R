# =============================================================================
# figure4_all.R - every panel of Figure 4 and Supplementary Figure 4
#
# Run from the directory holding 00_setup.R and data_required/:
#   source("figure4_all.R")
#
# Panels stay in memory afterwards:  PANELS4$fig4a ; names(PANELS4)
#
# Changes from the original five scripts, and why:
#
#  - 4A keeps two scatters (25Q and 45Q) plus a small panel of r against polyQ
#    length. Five scatters is a lot of page for one trend; the summary panel
#    shows it at a glance and the two extremes show what the points look like.
#    Set SHOW_ALL_SCATTERS <- TRUE to get all five back.
#
#  - 4C merges the PC heatmap and the predictor heatmap into one panel with
#    two row blocks, one legend and one x axis.
#    IMPORTANT: to make that merge legitimate, the PC correlations are now
#    computed the same way as the predictor ones - a single correlation per
#    polyQ length and background across all variants. The original PC heatmap
#    averaged per-position correlations, which is a different quantity and
#    cannot share a colour scale with a global correlation.
#    Set MERGE_C_D <- FALSE to keep them as two panels (still with the fix).
#
#  - Every correlation heatmap now marks the cells that survive BH correction.
#    The p values were already being computed and exported to Excel; this puts
#    them in the figure, where the reader needs them.
#
#  - The colour limits of the heatmaps follow the data instead of being pinned
#    at -1 to 1, which washed every panel out. Set FULL_SCALE <- TRUE to go
#    back to the fixed range.
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(purrr); library(ggplot2)
  library(ggrepel); library(tibble)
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

## Output folder for this figure only. 00_setup.R sets FIG_DIR to "figures";
## overriding it here keeps each figure's panels in their own folder, and
## save_fig() reads the value at call time so nothing else needs changing.
FIG_DIR <- file.path(ROOT, "output/figure_04")
dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)

PANELS4 <- list()

SHOW_ALL_SCATTERS <- TRUE
MERGE_C_D         <- TRUE
FULL_SCALE        <- FALSE
SIG_CUTOFF        <- 0.05     # BH-adjusted
SIG_CAPTION       <- paste0("\u2022  BH-adjusted P < ", SIG_CUTOFF)
SCATTER_LENGTHS   <- c(25, 45)

## Positions labelled in 4A. All sixteen collide once five facets share the
## row, so only the ones discussed in the text are named. NULL labels all.
LABEL_POSITIONS   <- c("K15", "S16", "F17", "L4", "E5", "F11", "L14")

HEAT_LOW  <- "#762A83"   # negative correlation
HEAT_HIGH <- "#1B7837"   # positive correlation

## ================================================================== data ==

polyQ_path <- file.path(DATA_DIR, "polyQ_dataset.RData")
pca_path   <- file.path(DATA_DIR, "amino_acid_properties_PCA_PCA.RData")
pred_path  <- file.path(DATA_DIR, "polyQ_dataset_predictors.RData")

for (p in c(polyQ_path, pca_path, pred_path)) {
  if (!file.exists(p)) stop("Missing required file: ", p)
}
load(polyQ_path)
load(pca_path)      # AAP_list
e_pred <- new.env(); load(pred_path, envir = e_pred)
pred_df <- e_pred[[ls(e_pred)[vapply(ls(e_pred),
                                     function(n) is.data.frame(e_pred[[n]]),
                                     logical(1))][1]]]

POLYQ_LEVELS <- c("25", "27", "33", "39", "45")
QLAB <- setNames(paste0(POLYQ_LEVELS, "Q"), POLYQ_LEVELS)

dat <- polyQ_dataset %>%
  filter(ID != "WT", sigma_norm_iqr < 0.35, Mut != "*") %>%
  mutate(polyQ_length = factor(polyQ_length, levels = POLYQ_LEVELS),
         polyP_status = factor(polyP_status, levels = c("polyP", "nopolyP"),
                               labels = c("polyP", "ΔP")))

## ------------------------------------------------- 4A  polyP vs dP by position

AA_GROUPS <- c(A = "Aliphatic", V = "Aliphatic", L = "Aliphatic",
               I = "Aliphatic", M = "Aliphatic",
               F = "Aromatic",  Y = "Aromatic",  W = "Aromatic",
               S = "Polar", T = "Polar", N = "Polar", Q = "Polar",
               C = "Polar", G = "Polar", P = "Polar",
               D = "Charged", E = "Charged", K = "Charged",
               R = "Charged", H = "Charged")

## A categorical palette that cannot be confused with the green/purple used
## for correlations in panel C: blue, amber, teal and crimson, all saturated.
## The muted set this replaces read as four shades of brown once printed at
## 0.96 mm per point. Teal rather than a leaf green keeps it clear of the
## forest green in the heatmaps, and the four hues stay apart in deuteranopia.
AA_COLS <- c(Aliphatic = "#0072B2", Aromatic = "#E69F00",
             Polar = "#00A6A6", Charged = "#D7263D")

wide_pos <- dat %>%
  group_by(polyQ_length, Pos, WT_AA, polyP_status) %>%
  summarise(mean_fit = mean(fitness_norm_to_each_own, na.rm = TRUE),
            .groups = "drop") %>%
  pivot_wider(names_from = polyP_status, values_from = mean_fit) %>%
  filter(!is.na(polyP), !is.na(`ΔP`)) %>%
  mutate(AA_type = factor(AA_GROUPS[WT_AA],
                          levels = names(AA_COLS)),
         label = paste0(WT_AA, Pos))

cor_pos <- wide_pos %>%
  group_by(polyQ_length) %>%
  summarise(r = cor(`ΔP`, polyP),
            p = cor.test(`ΔP`, polyP)$p.value,
            .groups = "drop") %>%
  mutate(p_adj = p.adjust(p, method = "BH"),
         label = sprintf("r = %.2f\nP = %.1e", r, p_adj))

scatter_lengths <- if (SHOW_ALL_SCATTERS) POLYQ_LEVELS else
  as.character(SCATTER_LENGTHS)

PANELS4$fig4a <- wide_pos %>%
  filter(polyQ_length %in% scatter_lengths) %>%
  ggplot(aes(`ΔP`, polyP, colour = AA_type)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dotted",
              colour = "grey70") +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE,
              linetype = "dashed", colour = "black") +
  geom_point(size = POINT_MM * 2.6, alpha = 0.9) +
  ## With five facets there is no room to label all sixteen positions.
  ## LABEL_POSITIONS picks which ones carry a label; set it to NULL to try
  ## them all and let ggrepel drop whatever does not fit.
  geom_text_repel(aes(label = if (is.null(LABEL_POSITIONS)) label else
                        ifelse(label %in% LABEL_POSITIONS, label, "")),
                  size = pt_text(BASE_PT), fontface = "bold",
                  max.overlaps = Inf, min.segment.length = 0.1,
                  box.padding = 0.3, point.padding = 0.15,
                  segment.size = pt_line(0.3), show.legend = FALSE) +
  geom_text(data = filter(cor_pos, polyQ_length %in% scatter_lengths),
            aes(x = -Inf, y = Inf, label = label), inherit.aes = FALSE,
            hjust = -0.15, vjust = 1.2, size = STAT_SIZE) +
  scale_colour_manual(values = AA_COLS, name = "WT residue") +
  scale_x_continuous(limits = c(-1.5, 0.6)) +
  scale_y_continuous(limits = c(-1.5, 0.6)) +
  coord_fixed() +
  facet_wrap(~ polyQ_length, nrow = 1,
             labeller = as_labeller(QLAB)) +
  labs(x = "Mean NS (ΔP)", y = "Mean NS (polyP)") +
  theme(legend.position = "right")

## the trend the five scatters were carrying
PANELS4$fig4a_summary <- ggplot(cor_pos, aes(polyQ_length, r, group = 1)) +
  geom_line() +
  geom_point(size = POINT_MM * 1.6) +
  scale_x_discrete(labels = QLAB) +
  ## The axis runs a little past 0 and 1 so that neither the 45Q point, which
  ## sits at r = 0.98, nor the 1.00 label is flush against the edge of the
  ## panel, where the axis reads as cut off.
  scale_y_continuous(limits = c(-0.03, 1.07), breaks = seq(0, 1, 0.25)) +
  labs(x = "PolyQ length", y = "r (polyP vs ΔP)")

## ------------------------------------------------------- 4B  delta NS spread

delta_df <- dat %>%
  select(polyQ_length, polyP_status, Pos, WT_AA, Mut,
         fitness_norm_to_each_own) %>%
  pivot_wider(names_from = polyP_status,
              values_from = fitness_norm_to_each_own) %>%
  mutate(delta_NS = polyP - `ΔP`) %>%
  filter(!is.na(delta_NS))

## the point of this panel is that the distribution narrows, so state it
delta_sd <- delta_df %>%
  group_by(polyQ_length) %>%
  summarise(sd = sd(delta_NS), .groups = "drop") %>%
  mutate(label = sprintf("SD = %.2f", sd))

BLUES <- c(`25` = "#D9DCE5", `27` = "#BFD0DC", `33` = "#8DB6D1",
           `39` = "#5F9ED6", `45` = "#3F7FBF")

PANELS4$fig4b <- ggplot(delta_df, aes(delta_NS, fill = polyQ_length)) +
  geom_density(colour = "black", linewidth = pt_line(LINE_PT),
               adjust = 1, trim = FALSE) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_text(data = delta_sd, aes(x = Inf, y = Inf, label = label),
            inherit.aes = FALSE, hjust = 1.1, vjust = 1.3,
            size = STAT_SIZE) +
  facet_wrap(~ polyQ_length, nrow = 1, labeller = as_labeller(QLAB)) +
  scale_fill_manual(values = BLUES, guide = "none") +
  scale_x_continuous(limits = c(-3, 3), breaks = c(-2, 0, 2),
                     expand = c(0, 0)) +
  ## Headroom at the top: at 45Q the distribution is narrow enough that its
  ## peak reaches the top of the panel and is clipped, and the SD label sits
  ## on top of it. The bottom keeps no expansion, so the curves sit on the
  ## axis instead of floating above it.
  scale_y_continuous(expand = expansion(mult = c(0, 0.22))) +
  labs(x = expression(Delta * " NS (polyP - " * Delta * "P)"), y = "Density")

## =================================== 4C  correlations with sequence features ==
## Both blocks are computed identically: one Pearson correlation per polyQ
## length and background, across all variants, with BH correction applied
## within each length x background.

## amino-acid property PCs, as the change caused by the substitution
dfPCs <- as.data.frame(AAP_list$AAP_matrix)
colnames(dfPCs) <- paste0("PC", seq_len(ncol(dfPCs)))
dfPCs$amino_acid <- rownames(dfPCs)

pc_map <- setNames(colnames(AAP_list$AAP_matrix),
                   paste0("PC", seq_len(ncol(AAP_list$AAP_matrix))))

pc_dat <- dat %>% filter(!is.na(Mut), Mut != WT_AA)
for (j in names(pc_map)) {
  pc_dat[[j]] <- dfPCs[match(pc_dat$Mut, dfPCs$amino_acid), j] -
                 dfPCs[match(pc_dat$WT_AA, dfPCs$amino_acid), j]
}

cor_block <- function(d, vars, block) {
  d %>%
    pivot_longer(all_of(vars), names_to = "feature",
                 values_to = "value") %>%
    group_by(polyP_status, polyQ_length, feature) %>%
    summarise(n = sum(complete.cases(value, fitness_norm_to_each_own)),
              r = cor(value, fitness_norm_to_each_own,
                      use = "complete.obs"),
              p = cor.test(value, fitness_norm_to_each_own)$p.value,
              .groups = "drop") %>%
    mutate(block = block)
}

PCS_SHOWN <- paste0("PC", 1:5)

pc_block <- cor_block(pc_dat, PCS_SHOWN, "Amino-acid properties") %>%
  mutate(feature = pc_map[feature])

PRED_VARS <- c("agadir", "Helix", "Beta", "Turn", "Aggregation",
               "Aggrescan_Na4VSS", "canya_score", "amylo_pred",
               "camsol_mean")
PRED_LABELS <- c(agadir = "Helicity (AGADIR)", Helix = "Helicity (TANGO)",
                 Beta = "Beta (TANGO)", Turn = "Turn (TANGO)",
                 Aggregation = "Aggregation (TANGO)",
                 Aggrescan_Na4VSS = "AGGRESCAN Na4VSS",
                 canya_score = "CANYA", amylo_pred = "AmyloGram",
                 camsol_mean = "CAMSOL (solubility)")

pred_ready <- pred_df %>%
  mutate(polyQ_length = factor(polyQ_length, levels = POLYQ_LEVELS),
         polyP_status = factor(polyP_status,
                               levels = c("polyP", "nopolyP"),
                               labels = c("polyP", "ΔP")))

pred_block <- cor_block(pred_ready, PRED_VARS, "Sequence predictors") %>%
  mutate(feature = PRED_LABELS[feature])

heat_df <- bind_rows(pc_block, pred_block) %>%
  group_by(polyP_status, polyQ_length) %>%
  mutate(p_adj = p.adjust(p, method = "BH")) %>%
  ungroup() %>%
  mutate(block = factor(block, levels = c("Amino-acid properties",
                                          "Sequence predictors")),
         feature = factor(feature,
                          levels = rev(c(unname(pc_map[PCS_SHOWN]),
                                         unname(PRED_LABELS[PRED_VARS])))),
         sig = ifelse(p_adj < SIG_CUTOFF, "•", ""))

readr::write_csv(heat_df, file.path(FIG_DIR, "Figure_4D_correlations.csv"))

heat_lim <- if (FULL_SCALE) c(-1, 1) else
  c(-1, 1) * ceiling(max(abs(heat_df$r), na.rm = TRUE) * 10) / 10

heat_panel <- function(d, show_legend = TRUE) {
  ggplot(d, aes(polyQ_length, feature, fill = r)) +
    geom_tile(colour = "white", linewidth = pt_line(0.25)) +
    geom_text(aes(label = sig), size = pt_text(BASE_PT), colour = "black",
              vjust = 0.72) +
    scale_fill_gradient2(low = HEAT_LOW, mid = "white", high = HEAT_HIGH,
                         midpoint = 0, limits = heat_lim,
                         oob = scales::squish,
                         name = "Pearson r") +
    scale_x_discrete(labels = QLAB) +
    facet_grid(block ~ polyP_status, scales = "free_y", space = "free_y",
               switch = "y") +
    labs(x = NULL, y = NULL, caption = SIG_CAPTION) +
    theme(legend.position = if (show_legend) "right" else "none",
          strip.placement = "outside",
          strip.text.y.left = element_text(angle = 90),
          ## 45 degrees: the polyQ labels collide at this panel width
          axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
          plot.caption = element_text(size = SMALL_PT, hjust = 0))
}

if (MERGE_C_D) {
  PANELS4$fig4c <- heat_panel(heat_df)
} else {
  PANELS4$fig4c <- heat_panel(filter(heat_df,
                                     block == "Amino-acid properties"))
  PANELS4$fig4d <- heat_panel(filter(heat_df,
                                     block == "Sequence predictors"))
}

## ============================================== Supplementary Figure 4 ==

WT_SEQ    <- strsplit("ATLEKLMKAFESLKSF", "")[[1]]
POSITIONS <- seq_along(WT_SEQ) + 1
AA_ORDER  <- c("G","A","V","L","M","I","F","Y","W","K","R","D","E",
               "S","T","C","N","Q","H","P")

## Tick size for the two violin panels, a point below the rest of the figure.
VIOLIN_TICK_PT <- BASE_PT - 1

delta_df <- delta_df %>%
  mutate(polyQ_label = factor(QLAB[as.character(polyQ_length)],
                              levels = QLAB))

## ---- S4A  delta NS per position and per mutant residue --------------------

violin_panel <- function(d, xvar, xlevels, xlabels, ylab) {
  med <- d %>%
    group_by(.data[[xvar]], polyQ_label) %>%
    summarise(median_delta = median(delta_NS, na.rm = TRUE), .groups = "drop")

  d %>%
    left_join(med, by = c(xvar, "polyQ_label")) %>%
    ggplot(aes(factor(.data[[xvar]], levels = xlevels), delta_NS)) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    geom_violin(aes(fill = median_delta, group = .data[[xvar]]),
                scale = "width", colour = "black",
                linewidth = pt_line(0.25)) +
    geom_boxplot(aes(group = .data[[xvar]]), width = 0.12,
                 outlier.shape = NA, linewidth = pt_line(0.25)) +
    facet_wrap(~ polyQ_label, nrow = 1) +
    scale_fill_gradient2(low = HEAT_LOW, mid = "white", high = HEAT_HIGH,
                         midpoint = 0, limits = c(-1, 1),
                         oob = scales::squish,
                         name = expression(Delta * " NS")) +
    scale_x_discrete(labels = xlabels) +
    coord_cartesian(ylim = c(-3, 3)) +
    labs(x = NULL, y = ylab) +
    ## Sixteen or twenty ticks across five facets: the residue letters need to
    ## be smaller than the rest of the text to stay legible.
    theme(legend.position = "right",
          axis.text.x = element_text(size = VIOLIN_TICK_PT))
}

## Residue letters only: the positions run 2 to 17 in order, and the numbers
## crowd the axis without adding anything. Panel b carries them.
PANELS4$supp4a <- violin_panel(
  delta_df, "Pos", POSITIONS, WT_SEQ,
  expression(Delta * " NS (polyP - " * Delta * "P)"))

PANELS4$supp4b <- violin_panel(
  delta_df, "Mut", AA_ORDER, AA_ORDER,
  expression(Delta * " NS (polyP - " * Delta * "P)"))

## ---- S4C  median delta NS, position and residue ---------------------------

median_heat <- function(d, xvar, xlevels, xlabels, xtitle) {
  d %>%
    group_by(polyQ_label, .data[[xvar]]) %>%
    summarise(median_delta = median(delta_NS, na.rm = TRUE),
              .groups = "drop") %>%
    ggplot(aes(factor(.data[[xvar]], levels = xlevels),
               factor(polyQ_label, levels = rev(QLAB)),
               fill = median_delta)) +
    geom_tile(colour = "white", linewidth = pt_line(0.25)) +
    scale_fill_gradient2(low = HEAT_LOW, mid = "white", high = HEAT_HIGH,
                         midpoint = 0, limits = c(-1, 1),
                         oob = scales::squish,
                         name = expression(atop(Delta * " median",
                                                "(polyP - " * Delta * "P)"))) +
    scale_x_discrete(labels = xlabels) +
    labs(x = xtitle, y = NULL) +
    theme(legend.position = "right")
}

PANELS4$supp4c <- median_heat(delta_df, "Pos", POSITIONS,
                              paste0(WT_SEQ, "\n", POSITIONS), NULL)
PANELS4$supp4d <- median_heat(delta_df, "Mut", AA_ORDER, AA_ORDER,
                              "Mutant amino acid")

## ---- S4E  all 20 PCs ------------------------------------------------------

pc_all <- cor_block(pc_dat, names(pc_map), "all") %>%
  group_by(polyP_status, polyQ_length) %>%
  mutate(p_adj = p.adjust(p, method = "BH")) %>%
  ungroup() %>%
  mutate(feature = factor(pc_map[feature], levels = rev(unname(pc_map))),
         sig = ifelse(p_adj < SIG_CUTOFF, "•", ""))

## Laid out with the PCs along x: 20 rows by 10 columns is a tall, narrow
## panel that forces everything else into a corner, while 20 columns by 5 rows
## fills a row of the figure.
## PC_PANEL_SKIP drops the PCs already shown in Figure 4D, so the two figures
## do not repeat the same five rows. Set it to NULL to show all twenty.
PC_PANEL_SKIP <- PCS_SHOWN

pc_supp <- pc_all
if (!is.null(PC_PANEL_SKIP)) {
  pc_supp <- filter(pc_supp, !feature %in% unname(pc_map[PC_PANEL_SKIP]))
}

PANELS4$supp4e <- ggplot(
    pc_supp,
    aes(factor(feature, levels = unname(pc_map)),
        factor(polyQ_length, levels = rev(POLYQ_LEVELS)),
        fill = r)) +
  geom_tile(colour = "white", linewidth = pt_line(0.25)) +
  geom_text(aes(label = sig), size = pt_text(BASE_PT), vjust = 0.72) +
  scale_fill_gradient2(low = HEAT_LOW, mid = "white", high = HEAT_HIGH,
                       midpoint = 0, limits = heat_lim,
                       oob = scales::squish, name = "Pearson r") +
  scale_y_discrete(labels = QLAB) +
  facet_wrap(~ polyP_status, ncol = 1) +
  labs(x = NULL, y = NULL, caption = SIG_CAPTION) +
  theme(legend.position = "right",
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
        plot.caption = element_text(size = SMALL_PT, hjust = 0))

## ---- S4F  variance explained by the amino-acid PCA ------------------------

scores <- as.matrix(AAP_list$AAP_matrix)
variance_df <- tibble(PC = colnames(scores),
                      PC_number = seq_len(ncol(scores)),
                      variance = apply(scores, 2, var)) %>%
  mutate(variance_percent = 100 * variance / sum(variance),
         cumulative_percent = cumsum(variance_percent))

PANELS4$supp4f <- ggplot(variance_df, aes(PC_number)) +
  geom_col(aes(y = variance_percent), fill = "grey25",
           width = 0.7) +
  geom_line(aes(y = cumulative_percent), colour = "grey60") +
  geom_point(aes(y = cumulative_percent), colour = "grey60",
             size = POINT_MM) +
  scale_x_continuous(breaks = seq(1, ncol(scores), by = 2)) +
  scale_y_continuous(sec.axis = sec_axis(~ ., name = "Cumulative (%)")) +
  labs(x = "Principal component", y = "Variance explained (%)")

## ---- S4G  what loads on PC1 ----------------------------------------------

pc1 <- AAP_list$AAP_matrix_loadings[, "PC1 (Hydrophobicity)"]

PANELS4$supp4g <- tibble(property = names(pc1),
                         loading = as.numeric(pc1)) %>%
  mutate(contribution = 100 * loading^2 / sum(loading^2),
         property = sub("^PC[0-9]+ \\((.*)\\)$", "\\1", property)) %>%
  slice_max(contribution, n = 12) %>%
  ggplot(aes(reorder(property, contribution), contribution,
             fill = loading > 0)) +
  geom_col(width = 0.7) +
  coord_flip() +
  scale_fill_manual(values = c(`TRUE` = "grey25", `FALSE` = "grey65"),
                    labels = c(`TRUE` = "Positive", `FALSE` = "Negative"),
                    name = "Loading") +
  labs(x = NULL, y = "Contribution to PC1 (%)") +
  theme(legend.position = "right")

## ======================================================= save every panel ==
## Widths are fractions of the Nature column widths; heights in mm.

LAYOUT4 <- tribble(
  ~panel,          ~file,                            ~width,     ~height,
  "fig4a",         "Figure_4A_polyP_vs_dP",          W2,         48,
  "fig4a_summary", "Figure_4B_r_vs_polyQ",           W2 * 0.55,  36,
  "fig4b",         "Figure_4C_delta_density",        W2 * 0.55,  44,
  "fig4c",         "Figure_4D_feature_correlations", W2 * 0.42,  80,
  "fig4d",         "Figure_4E_predictors",           W2 * 0.55,  55,
  "supp4a",        "Supp_4A_delta_by_position",      W2 * 0.6,   42,
  "supp4b",        "Supp_4C_delta_by_residue",       W2 * 0.6,   42,
  "supp4c",        "Supp_4B_median_by_position",     W2 * 0.4,   42,
  "supp4d",        "Supp_4D_median_by_residue",      W2 * 0.4,   42,
  "supp4e",        "Supp_4E_remaining_PCs",          W2,         55,
  "supp4f",        "Supp_4F_PCA_variance",           W2 * 0.45,  55,
  "supp4g",        "Supp_4G_PC1_loadings",           W2 * 0.55,  55
)

walk(seq_len(nrow(LAYOUT4)), function(i) {
  row <- LAYOUT4[i, ]
  if (is.null(PANELS4[[row$panel]])) {
    message("skipped (not built): ", row$panel); return(invisible(NULL))
  }
  save_fig(PANELS4[[row$panel]], row$file, row$width, row$height)
})

## ====================================================== assemble Figure 4 ==
## Panel lettering: A = scatters, B = r against polyQ length,
## C = delta NS density, D = feature correlations.
##
## Row 1: A, full width.
## Row 2: C above B on the left, D on the right spanning the height of both.
##
## Assembled in R so the panels share a baseline and the plot areas align.
##
## The letters are given explicitly rather than left to run in layout order:
## the left column stacks the density panel above the r-against-length panel,
## so reading order and lettering order differ by one swap.

if (requireNamespace("patchwork", quietly = TRUE)) {
  library(patchwork)

  ## A design string rather than a nested column. Adding plot_layout() to a
  ## sub-expression fixes it as a nested patchwork, and patchwork letters a
  ## nested patchwork as one element - so the two panels stacked on the left
  ## would share a single letter between them.
  ##
  ## The arrangement: the scatters across the top, then r against polyQ
  ## length above the density panel on the left, with the correlation
  ## heatmap beside them on the right. Reading order and lettering agree.
  ##
  ## The left column is wrapped with wrap_elements(). That is the point of
  ## this layout: patchwork normally puts everything below the panels of one
  ## row - ticks, labels, axis titles, captions - into a single shared cell,
  ## sizes that cell by the tallest plot in the row, and centres the shorter
  ## plot's block inside it. The heatmap's block is the taller one, so the r
  ## panel's x axis was being centred in that cell and ended up floating well
  ## below its own panel, detached from the end of the y axis. wrap_elements()
  ## hands patchwork a finished grob instead of a plot, so there is nothing
  ## left to align and the r panel's axes meet at the origin, whatever the
  ## heatmap carries underneath it.
  ##
  ## full = rather than the default panel = : with panel =, the grob is put
  ## in the panel area of an empty plot and padded as if it had titles and
  ## axes around it, which is what left the column sitting lower than the
  ## heatmap. With full = it occupies the whole cell, so the two line up.
  ##
  ## The remaining cost is that the tag theme has to be set on each plot
  ## rather than with "&", which does not reach inside a wrapped element.
  tagged <- function(p, tag) {
    p + labs(tag = tag) +
      theme(plot.tag = element_text(size = PANEL_PT, face = "bold"))
  }

  left <- tagged(PANELS4$fig4a_summary, "b") /
          tagged(PANELS4$fig4b, "c") +
          plot_layout(heights = c(0.85, 1))

  fig4 <- tagged(PANELS4$fig4a, "a") /
          (wrap_elements(full = left) | tagged(PANELS4$fig4c, "d")) +
          plot_layout(heights = c(1, 1.75))

  save_fig(fig4, "Figure_4_composite", width = W2, height = 135)

  ## Supplementary 4
  ## Panel lettering follows the reading order:
  ##   a violins by position   b median heatmap by position
  ##   c violins by residue    d median heatmap by residue
  ##   e remaining PCs         f PCA variance   g PC1 loadings
  ##
  ## Rows 3 and 4 carry the same height, so f and g stand as tall as e.
  supp4 <- (PANELS4$supp4a | PANELS4$supp4c) /
           (PANELS4$supp4b | PANELS4$supp4d) /
           PANELS4$supp4e /
           (PANELS4$supp4f | PANELS4$supp4g) +
    plot_layout(heights = c(1, 1, 1.3, 1.3)) +
    ## Same swap as the main figure: rows 1 and 2 pair each violin panel with
    ## the heatmap of the same quantity, which is not the lettering order.
    plot_annotation(tag_levels = list(c("a", "c", "b", "d", "e", "f", "g"))) &
    theme(plot.tag = element_text(size = PANEL_PT, face = "bold"))

  save_fig(supp4, "Supp_Figure_4_composite", width = W2, height = 170)
} else {
  message("patchwork not installed - the composite was skipped.")
}

message("\nDone. Panels in ", normalizePath(FIG_DIR), "/")

## type_spec() was added to 00_setup.R later than the first scripts; guard the
## call so an older copy of the setup file does not stop the run.
if (exists("type_spec", mode = "function")) type_spec()

