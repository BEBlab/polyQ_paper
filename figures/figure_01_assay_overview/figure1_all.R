# =============================================================================
# figure1_all.R - Figure 1 and Supplementary Figure 1
#
#   source("figures/figure_01_assay_overview/figure1_all.R")
#   PANELS1$fig1e ; names(PANELS1)
#
# Figure 1         a-d  the assay, as vector artwork from schematic/
#                  e    nucleation score, replicate 1 against replicate 2
#                  f    individually measured variants against their scores
#
# Supplementary 1  a    replicate 1 against replicate 3
#                  b    replicate 2 against replicate 3
#                  c    sigma normalised to the fitness range, per polyQ
#                       length and background, with the cutoff marked
#
# Panels e, a and b are the replicate correlations computed in
# analysis/01_single_substitutions/01_centering_and_correction.R, and panel c
# is its dispersion diagnostic. They are rebuilt here from polyQ_dataset.RData
# rather than re-run: that file is what the pipeline wrote, so the figure and
# the filtering cannot drift apart.
# =============================================================================

## --------------------------------------------------------------- bootstrap --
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

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(purrr); library(readr)
  library(tibble)
})

FIG_DIR <- file.path(ROOT, "output/figure_01")
dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)

PANELS1 <- list()

SIGMA_CUTOFF <- 0.35   # the dispersion filter, marked in Supp 1c

## ====================================================== 1. the schematic ===
## Panels a-d are drawn outside R. The SVG is preferred: it is placed at
## whatever width the layout asks for without pixelating.

ART_1AD <- local({
  in_data <- file.path(DATA_DIR, "Figure_1_complete.svg")
  if (file.exists(in_data)) in_data
  else file.path(ROOT, "figures/figure_01_assay_overview", "schematic",
                 "Figure_1_complete.svg")
})
## The schematic is 180 x 101 mm and already carries its own a-d letters.
## fill = TRUE makes it span the row edge to edge rather than sitting
## centred with white margins at the sides; SCHEMATIC_H is the row height
## that keeps its aspect ratio at full width, so nothing is stretched.
SCHEMATIC_H <- W2 * 101 / 180      # 102.7 mm at 183 mm wide
PANELS1$fig1ad <- image_panel(ART_1AD, "1a-d", fill = TRUE)

## ============================================================= 2. data ====

dataset_path <- file.path(DATA_DIR, "polyQ_dataset.RData")
if (!file.exists(dataset_path)) {
  stop("Missing required file: ", dataset_path)
}
e <- new.env(); load(dataset_path, envir = e)
polyQ_dataset <- get(ls(e)[1], envir = e)

message("polyQ_dataset: ", nrow(polyQ_dataset), " rows, ",
        ncol(polyQ_dataset), " columns")

QLAB <- function(x) paste0(x, "Q")

## ======================================= 3. replicate correlation panels ===

#' One scatter per polyQ length, with r and p in the corner.
#'
#' The correlation is annotated from the data rather than typed in, so it
#' cannot fall out of step with the points. The label is placed at the left
#' edge of each facet's own x range: a single fixed x would sit off-panel in
#' the facets with a narrower range.
replicate_panel <- function(d, xvar, yvar, xlab, ylab) {
  need <- c(xvar, yvar, "polyQ_length")
  if (!all(need %in% names(d))) {
    message("replicate panel skipped - missing column(s): ",
            paste(setdiff(need, names(d)), collapse = ", "))
    return(NULL)
  }

  d <- d %>%
    select(polyQ_length, x = all_of(xvar), y = all_of(yvar)) %>%
    filter(!is.na(x), !is.na(y))

  labs_df <- d %>%
    group_by(polyQ_length) %>%
    summarise(
      R = cor(x, y, use = "complete.obs"),
      p = tryCatch(cor.test(x, y)$p.value, error = function(e) NA_real_),
      x_pos = min(x, na.rm = TRUE),
      .groups = "drop") %>%
    mutate(label = sprintf("r = %.2f\nP = %s", R, format(p, digits = 2,
                                                         scientific = TRUE)))

  ggplot(d, aes(x, y)) +
    geom_hline(yintercept = 0, linetype = "dashed",
               linewidth = pt_line(0.3), colour = "grey40") +
    ## Bigger than the default dot: each facet is only about 34 mm wide and a
    ## 0.36 mm point leaves the panel reading as empty white. stroke = 0 keeps
    ## the marker a solid disc rather than a ring once it is this size.
    geom_point(size = POINT_MM * 2, colour = "grey50", alpha = 0.5,
               stroke = 0) +
    geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = "black",
                linewidth = pt_line(DATA_PT)) +
    geom_text(data = labs_df, aes(x = x_pos, y = Inf, label = label),
              inherit.aes = FALSE, hjust = 0, vjust = 1.15,
              size = pt_text(SMALL_PT), lineheight = 1.1) +
    facet_wrap(~ polyQ_length, nrow = 1,
               labeller = labeller(polyQ_length = QLAB)) +
    labs(x = xlab, y = ylab) +
    theme_nature(border = TRUE) +
    theme(strip.text = element_text(face = "bold", hjust = 0))
}

PANELS1$fig1e <- replicate_panel(polyQ_dataset, "fitness1_norm",
                                 "fitness2_norm",
                                 "Nucleation score, replicate 1",
                                 "Nucleation score, replicate 2")

PANELS1$supp1a <- replicate_panel(polyQ_dataset, "fitness1_norm",
                                  "fitness3_norm",
                                  "Nucleation score, replicate 1",
                                  "Nucleation score, replicate 3")

PANELS1$supp1b <- replicate_panel(polyQ_dataset, "fitness2_norm",
                                  "fitness3_norm",
                                  "Nucleation score, replicate 2",
                                  "Nucleation score, replicate 3")

## ================================= 4. individually validated variants, 1f ===
## Variants measured one at a time, against the score the pooled assay gave
## them. The growth values come with their own replicates, so both axes carry
## error bars: a correlation drawn without them overstates how tight it is.

validation_path <- file.path(DATA_DIR, "polyQ_validation_data.csv")

#' The variants measured one at a time, paired with their pooled score.
validation_data <- function(q_len, dataset, validation) {
  sub <- validation %>% filter(polyQ_length == q_len)
  if (!nrow(sub)) {
    message("1f: no validation rows for ", q_len, "Q - skipped.")
    return(NULL)
  }

  d <- sub %>%
    left_join(dataset %>%
                select(polyQ_length, polyP_status, ID,
                       fitness1_uncorr, fitness2_uncorr, fitness3_uncorr),
              by = c("polyQ_length", "polyP_status", "ID")) %>%
    rowwise() %>%
    mutate(
      growth_mean  = mean(c(growth_rep1, growth_rep2, growth_rep3),
                          na.rm = TRUE),
      growth_se    = sd(c(growth_rep1, growth_rep2, growth_rep3),
                        na.rm = TRUE) / sqrt(3),
      fitness_mean = mean(c(fitness1_uncorr, fitness2_uncorr,
                            fitness3_uncorr), na.rm = TRUE),
      fitness_se   = sd(c(fitness1_uncorr, fitness2_uncorr,
                          fitness3_uncorr), na.rm = TRUE) / sqrt(3)) %>%
    ungroup() %>%
    filter(!is.na(growth_mean), !is.na(fitness_mean))

  if (nrow(d) < 3) {
    message("1f: ", q_len, "Q has ", nrow(d),
            " variants with both measurements - skipped.")
    return(NULL)
  }
  d
}


#' r, P and n for one polyQ length, formatted as they are drawn in e.
validation_label <- function(d) {
  ct <- tryCatch(cor.test(d$growth_mean, d$fitness_mean),
                 error = function(e) NULL)
  if (is.null(ct)) return("")
  sprintf("r = %.2f\nP = %s\nn = %d", unname(ct$estimate),
          format(ct$p.value, digits = 2, scientific = TRUE), nrow(d))
}


#' A single plot per polyQ length, for the standalone panel files.
validation_panel <- function(q_len, dataset, validation) {
  d <- validation_data(q_len, dataset, validation)
  if (is.null(d)) return(NULL)
  lab <- validation_label(d)

  ggplot(d, aes(growth_mean, fitness_mean)) +
    geom_errorbar(aes(ymin = fitness_mean - fitness_se,
                      ymax = fitness_mean + fitness_se),
                  width = 0, colour = "grey60",
                  linewidth = pt_line(0.3)) +
    geom_errorbarh(aes(xmin = growth_mean - growth_se,
                       xmax = growth_mean + growth_se),
                   height = 0, colour = "grey60",
                   linewidth = pt_line(0.3)) +
    geom_point(size = POINT_MM * 1.8, colour = "grey30") +
    geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = "black",
                linewidth = pt_line(DATA_PT)) +
    annotate("text", x = -Inf, y = Inf, label = lab, hjust = -0.1,
             vjust = 1.15, size = pt_text(SMALL_PT), lineheight = 1.1) +
    ## One line of x title, not two: the second line cost about 4 mm of panel
    ## height, which is why f printed shorter than a facet of e. What it said
    ## (-URA-ADE / -URA) belongs in the legend.
    labs(title = QLAB(q_len),
         x = "Relative growth (%)",
         y = "Nucleation score") +
    theme_nature(border = TRUE) +
    theme(plot.title = element_text(size = BASE_PT, face = "bold", hjust = 0))
}

#' The version that goes in the composite: one faceted strip, built exactly
#' like e.
#'
#' Two plots placed side by side each carry their own axis titles, so their
#' panels end up a different size from a facet of e however the row is sized.
#' Facetting gives f the same anatomy as e - one y title, one x title, a strip
#' label per panel - so the panels line up with e's by construction rather
#' than by a width that has to be tuned. The x ranges differ between the two
#' lengths, so the x scale is free; facet_wrap still gives every facet the
#' same width.
validation_facet_panel <- function(dataset, validation, q_lens = c(25, 45)) {
  parts <- lapply(q_lens, validation_data,
                  dataset = dataset, validation = validation)
  keep <- !vapply(parts, is.null, logical(1))
  if (!any(keep)) return(NULL)
  parts <- parts[keep]

  d <- bind_rows(parts)
  labs_df <- bind_rows(lapply(parts, function(p) tibble(
    polyQ_length = p$polyQ_length[1],
    label = validation_label(p),
    x_pos = min(p$growth_mean - p$growth_se, na.rm = TRUE))))

  ggplot(d, aes(growth_mean, fitness_mean)) +
    geom_errorbar(aes(ymin = fitness_mean - fitness_se,
                      ymax = fitness_mean + fitness_se),
                  width = 0, colour = "grey60",
                  linewidth = pt_line(0.3)) +
    geom_errorbarh(aes(xmin = growth_mean - growth_se,
                       xmax = growth_mean + growth_se),
                   height = 0, colour = "grey60",
                   linewidth = pt_line(0.3)) +
    geom_point(size = POINT_MM * 1.8, colour = "grey30") +
    geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = "black",
                linewidth = pt_line(DATA_PT)) +
    geom_text(data = labs_df, aes(x = x_pos, y = Inf, label = label),
              inherit.aes = FALSE, hjust = 0, vjust = 1.15,
              size = pt_text(SMALL_PT), lineheight = 1.1) +
    facet_wrap(~ polyQ_length, nrow = 1, scales = "free_x",
               labeller = labeller(polyQ_length = QLAB)) +
    labs(x = "Relative growth (%)", y = "Nucleation score") +
    theme_nature(border = TRUE) +
    theme(strip.text = element_text(face = "bold", hjust = 0))
}

if (file.exists(validation_path)) {
  validation <- read_csv(validation_path, show_col_types = FALSE) %>%
    mutate(across(where(is.character), trimws))

  PANELS1$fig1f_25Q <- validation_panel(25, polyQ_dataset, validation)
  PANELS1$fig1f_45Q <- validation_panel(45, polyQ_dataset, validation)
  PANELS1$fig1f <- validation_facet_panel(polyQ_dataset, validation)
} else {
  message("1f skipped - ", validation_path, " not found.")
}

## ==================================== 5. dispersion diagnostic, Supp 1c ====
## Every variant's sigma divided by the interquartile range of the fitness
## values in its own polyQ length and background, so the cutoff means the same
## thing across conditions. The dashed line is where variants are dropped.

CAT_COLS <- c(NS_inc = "#7979BE", NS_dec = "#DF9292", `WT-like` = "#F2F2F2")

cat_col <- intersect(c("category_10", "Category_FDR"), names(polyQ_dataset))

if ("sigma_norm_iqr" %in% names(polyQ_dataset) && length(cat_col)) {
  d_sigma <- polyQ_dataset %>%
    mutate(category = factor(.data[[cat_col[1]]],
                             levels = names(CAT_COLS)),
           ## The dataset stores the background as "nopolyP"; the paper
           ## writes it dP, so it is relabelled here as everywhere else.
           polyP_status = polyp_factor(polyP_status))

  PANELS1$supp1c <- ggplot(d_sigma, aes(sigma_norm_iqr, fill = category)) +
    geom_histogram(bins = 100, linewidth = 0) +
    geom_vline(xintercept = SIGMA_CUTOFF, colour = "red",
               linetype = "dashed", linewidth = pt_line(0.4)) +
    scale_fill_manual(values = CAT_COLS, name = NULL, na.translate = FALSE) +
    scale_x_continuous(limits = c(0, 1)) +
    facet_grid(polyQ_length ~ polyP_status,
               labeller = labeller(polyQ_length = QLAB)) +
    labs(x = expression(sigma ~ "/ IQR of the fitness range"),
         y = "Variants") +
    theme_nature() +
    theme(legend.position = "right",
          legend.key.size = unit(2.2, "mm"),
          legend.text = element_text(size = SMALL_PT))
} else {
  message("Supp 1c skipped - polyQ_dataset has no sigma_norm_iqr or ",
          "category column.")
}

## ============================================= 6. save every panel, sized ==

LAYOUT1 <- tribble(
  ~panel,        ~file,                                ~width,     ~height,
  "fig1ad",      "Figure_1AD_assay_schematic",         W2,         SCHEMATIC_H,
  "fig1e",       "Figure_1E_replicate_1_vs_2",         W2,         42,
  "fig1f",       "Figure_1F_individual_validation",    W2 * 0.45,  42,
  "fig1f_25Q",   "Figure_1F_validation_25Q",           W2 * 0.22,  42,
  "fig1f_45Q",   "Figure_1F_validation_45Q",           W2 * 0.22,  42,
  "supp1a",      "Supp_1A_replicate_1_vs_3",           W2,         45,
  "supp1b",      "Supp_1B_replicate_2_vs_3",           W2,         45,
  "supp1c",      "Supp_1C_sigma_normalised",           W2 * 0.6,   85
)

walk(seq_len(nrow(LAYOUT1)), function(i) {
  row <- LAYOUT1[i, ]
  if (is.null(PANELS1[[row$panel]])) {
    message("skipped (not built): ", row$panel)
    return(invisible(NULL))
  }
  save_fig(PANELS1[[row$panel]], row$file, row$width, row$height)
})

## ======================================= 7. assemble the composite figures ==

if (requireNamespace("patchwork", quietly = TRUE)) {
  library(patchwork)

  ## The schematic carries its own a-d lettering, so the composite letters
  ## start at e. patchwork tags in layout order, so the schematic is given a
  ## blank tag and the two plotted rows take e and f.
  ##
  ## The heights are the real printed heights in mm, not ratios: the
  ## schematic row has to be exactly SCHEMATIC_H for the artwork to fill the
  ## width without being stretched, and the figure is saved at their sum.
  ## The schematic needs SCHEMATIC_H (about 103 mm) to keep its aspect ratio
  ## at full width, so the two plotted rows get what is left under the 170 mm
  ## a main figure can use once its legend is allowed for.
  ## f is given more row height than e, not the same: e is a faceted strip, so
  ## the x axis and its title are drawn once for all five facets, whereas each
  ## plot in f carries its own title and axis. Equal rows therefore print a
  ## shorter panel in f. Measured on the composite, f's panel came out at 86 px
  ## against 146 px for a facet of e, so f needs roughly 1.3x the row once its
  ## x title is down to one line.
  ## f is now a faceted strip like e, with one y title and one x title, so the
  ## two rows have the same anatomy and the same height gives the same panel.
  H_E <- 32
  H_F <- 32

  ## The f strip gets the width its two facets need at e's facet size. Measured
  ## on the rendered composite (4322 px wide): e's facets are 776 px and f's
  ## came out 784, so the strip loses 2 x 8 px, which is 0.004 of the row.
  ##
  ## Written as wrap_plots() calls rather than with | and /: in R `+` binds
  ## tighter than `|`, so (x | spacer) + plot_layout(widths =) parses as
  ## x | (spacer + plot_layout(widths =)) and the widths land on the spacer.
  row_f <- wrap_plots(slot(PANELS1$fig1f, "individual validation"),
                      plot_spacer(),
                      nrow = 1, widths = c(0.398, 0.602))

  fig1 <- wrap_plots(slot(PANELS1$fig1ad, "1a-d schematic"),
                     slot(PANELS1$fig1e, "replicate 1 vs 2"),
                     row_f,
                     ncol = 1,
                     heights = c(SCHEMATIC_H, H_E, H_F)) +
    plot_annotation(tag_levels = list(c("", "e", "f"))) &
    ## The letter is drawn in the plot margin, which by default leaves it
    ## sitting on top of the strip label. The bottom margin pushes the plot
    ## down away from it; both rows get the same one, so they stay equal.
    theme(plot.tag = element_text(size = PANEL_PT, face = "bold",
                                  margin = margin(b = 1.5, unit = "mm")))

  save_fig(fig1, "Figure_1_composite", width = W2,
           height = SCHEMATIC_H + H_E + H_F)

  supp1 <- slot(PANELS1$supp1a, "replicate 1 vs 3") /
           slot(PANELS1$supp1b, "replicate 2 vs 3") /
           (slot(PANELS1$supp1c, "sigma / IQR") | plot_spacer()) +
    plot_layout(heights = c(1, 1, 1.9)) +
    plot_annotation(tag_levels = "a") &
    theme(plot.tag = element_text(size = PANEL_PT, face = "bold"))

  save_fig(supp1, "Supp_Figure_1_composite", width = W2, height = 190)

} else {
  message("patchwork not installed - composite figures skipped. ",
          "install.packages(\"patchwork\") to build them.")
}

message("\nDone. Panels in ", normalizePath(FIG_DIR), "/")

if (exists("type_spec", mode = "function")) type_spec()

