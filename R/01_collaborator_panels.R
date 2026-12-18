# =============================================================================
# 01_collaborator_panels.R - shared loaders and panel builders for the
#                            collaborator's exported tables
#
# Functions and configuration only: sourcing this file draws nothing and writes
# nothing. It is sourced by figure5_all.R, figure6_all.R and figure56_all.R, so
# the surfaces in Figure 5 and Figure 6 are built by the same code.
#
#   pointmutations  = the single-substitution dataset   -> Figure 5
#   last4mutations  = the NNK four-position library     -> Figure 6
#
# Expected input tree, under DATA_DIR:
#
#   htt_results_medianref/
#     tetramer_pointmutations/   R_surface_grid.csv  regression_results.csv
#                                variant_level.csv
#     monomer_pointmutations/    (same three)
#     tetramer_last4mutations/   (same three)
#     monomer_last4mutations/    (same three)
#   Htt_polyQ_complete_dataset_with_foldx_and_aggrescan.csv
#
# The "group" column differs between the two datasets, which is why
# parse_group() splits it conditionally:
#   pointmutations  "39|nopolyP"   -> polyQ length and polyP status
#   last4mutations  "39"           -> polyQ length only (the library is dP)
#
# Differences from the collaborator's notebooks, all reversible:
#
#  - Colour. The notebooks use coolwarm, which runs blue-low to red-high. The
#    paper's nucleation scale runs the other way, so nucleation_fill() is used.
#    The viridis variant is dropped: a diverging quantity centred on zero
#    should not be drawn on a sequential ramp.
#
#  - The "ALL" group. In the notebooks it is kept and mapped to polyQ length 0,
#    which is what produces the stray point at x = 0. It is a pooled fit across
#    every length, not a length of zero. Dropped unless SHOW_POOLED is TRUE.
#
#  - The confidence intervals in regression_results.csv were not drawn. They
#    are drawn here.
# =============================================================================

## 00_setup.R defines DATA_DIR, the theme and the sizing helpers. Source it
## here if it has not been sourced yet, so this file works on its own and
## sourcing it twice costs nothing.
if (!exists("DATA_DIR")) {
  if (file.exists("00_setup.R")) {
    source("00_setup.R")
  } else {
    stop("00_setup.R not found. Run this from the folder that holds it, or ",
         "source(\"00_setup.R\") first - it defines DATA_DIR, theme_nature() ",
         "and the pt_text() / pt_line() helpers used throughout this file.")
  }
}

suppressPackageStartupMessages({
  library(readr); library(dplyr); library(tidyr); library(purrr)
  library(stringr); library(ggplot2); library(forcats)
})

if (!exists("theme_nature", mode = "function")) {
  stop("source(\"00_setup.R\") before this file.")
}

## ========================================================== configuration ==

RESULTS_DIR  <- file.path(DATA_DIR, "htt_results_medianref")
COMPLETE_CSV <- file.path(DATA_DIR,
                          "Htt_polyQ_complete_dataset_with_foldx_and_aggrescan.csv")

SHOW_POOLED <- FALSE          # keep the pooled "ALL" fit as its own point
NS_LIMITS   <- c(-2.0, 1.5)   # nucleation colour range, shared by all surfaces
SIG_CUTOFF  <- 0.05           # BH-adjusted, for the stratified panels

## Structure shown in the main figures; the other one goes to supplementary.
## polyQ lengths left out of every figure. 9Q is too short to nucleate in this
## assay, so it carries no information and compresses the colour scale.
EXCLUDED_LENGTHS <- 9

## The FoldX model each figure is built on. The main figures use the 6N8C
## tetramer, the supplements the single chain, which is the control: if the
## correlation were carried by chain stability rather than by the oligomer
## interface, it would survive there. STRUCTURE_LABELS is what the panels
## print, in the paper's wording rather than FoldX's.
MAIN_STRUCTURE <- "tetramer"
SUPP_STRUCTURE <- "monomer"

STRUCTURE_LABELS <- c(tetramer = "Oligomer", monomer = "Monomer")

## AGGRESCAN classes. These differ between the two datasets because the two
## libraries span different ranges - taken from the notebooks as they stand.
AAP_BREAKS_POINT <- c(low = -0.15, medium = -0.05, high = 0.05,
                      `very high` = 0.15, .max = 0.25)
AAP_BREAKS_LAST4 <- c(`very low` = -0.35, low = -0.20, medium = -0.05,
                      high = 0.05, `very high` = 0.20, .max = 0.35)

## One palette for the classes, ordered low to high, colour-blind safe.
AAP_COLS <- c(`very low` = "#2166AC", low = "#67A9CF", medium = "#BDBDBD",
              high = "#EF8A62", `very high` = "#B2182B")

## ============================================================== loaders ==

#' Split the group column into polyQ length and polyP status.
#'
#' pointmutations groups look like "39|nopolyP"; last4mutations groups are just
#' "39". Both arrive here and are normalised to the same two columns.
parse_group <- function(d) {
  has_polyp <- any(str_detect(d$group, "\\|"), na.rm = TRUE)

  if (has_polyp) {
    d <- d %>%
      separate(group, into = c("polyq_raw", "polyp_raw"), sep = "\\|",
               remove = FALSE, fill = "right") %>%
      mutate(across(c(polyq_raw, polyp_raw), str_trim))
  } else {
    d <- d %>% mutate(polyq_raw = str_trim(group), polyp_raw = NA_character_)
  }

  d %>%
    mutate(
      pooled = polyq_raw == "ALL",
      polyq_length = suppressWarnings(as.integer(polyq_raw)),
      polyP = factor(recode(polyp_raw, polyP = "polyP",
                            nopolyP = "ΔP", .missing = "ΔP"),
                     levels = c("polyP", "ΔP"))
    )
}

#' Order polyQ length as a factor with "25Q" style labels.
#' Drop the excluded lengths and turn polyq_length into an ordered factor.
#' EXCLUDED_LENGTHS is applied here rather than in each loader, so every panel
#' built from these tables - Figure 5, Figure 6 and their supplements - sees
#' the same set of polyQ lengths. 9Q is excluded throughout the paper.
add_q_factor <- function(d) {
  if (length(EXCLUDED_LENGTHS)) {
    drop <- d$polyq_length %in% EXCLUDED_LENGTHS
    if (any(drop, na.rm = TRUE)) {
      message("  dropping ",
              paste0(sort(unique(d$polyq_length[drop])), "Q", collapse = ", "))
      d <- d[!drop | is.na(d$polyq_length), , drop = FALSE]
    }
  }
  lv <- sort(unique(d$polyq_length[!is.na(d$polyq_length)]))
  d %>% mutate(polyQ = factor(polyq_length, levels = lv,
                              labels = paste0(lv, "Q")))
}

read_part <- function(structure, dataset, file) {
  path <- file.path(RESULTS_DIR, paste0(structure, "_", dataset), file)
  ## The larger tables are stored gzipped, which read_csv() handles on its
  ## own; an uncompressed copy wins if one is there.
  if (!file.exists(path) && file.exists(paste0(path, ".gz"))) {
    path <- paste0(path, ".gz")
  }
  if (!file.exists(path)) {
    message("missing: ", normalizePath(path, mustWork = FALSE))
    return(NULL)
  }
  read_csv(path, show_col_types = FALSE, progress = FALSE)
}

load_surface <- function(structure, dataset) {
  d <- read_part(structure, dataset, "R_surface_grid.csv")
  if (is.null(d)) return(NULL)
  d %>%
    select(ddg_model, agg_model, fit_masked, group) %>%
    parse_group() %>%
    filter(!pooled) %>%
    add_q_factor() %>%
    mutate(across(c(ddg_model, agg_model, fit_masked), as.numeric))
}

load_regression <- function(structure, dataset) {
  d <- read_part(structure, dataset, "regression_results.csv")
  if (is.null(d)) return(NULL)
  d %>%
    parse_group() %>%
    { if (SHOW_POOLED) . else filter(., !pooled) } %>%
    add_q_factor() %>%
    mutate(predictor = recode(predictor,
                              aggregation   = "AGGRESCAN score",
                              stability_ddG = "FoldX ΔΔG"),
           predictor = factor(predictor,
                              levels = c("AGGRESCAN score",
                                         "FoldX ΔΔG")))
}

load_variants <- function(structure, dataset) {
  d <- read_part(structure, dataset, "variant_level.csv")
  if (is.null(d)) return(NULL)
  d %>%
    select(group, ID, fitness, fitness_se, weight, ddg, ddg_sd, agg) %>%
    distinct(group, ID, .keep_all = TRUE) %>%
    parse_group() %>%
    filter(!pooled) %>%
    add_q_factor()
}

## =========================================================== statistics ==
## Recomputed here only for the class-stratified panels: the notebooks compute
## them but never write them out. Same definitions as theirs.

weighted_pearson <- function(x, y, w = NULL) {
  x <- as.numeric(x); y <- as.numeric(y)
  w <- if (is.null(w)) rep(1, length(x)) else as.numeric(w)
  ok <- is.finite(x) & is.finite(y) & is.finite(w)
  x <- x[ok]; y <- y[ok]; w <- w[ok]
  if (length(x) < 3) return(NA_real_)
  W  <- sum(w)
  mx <- sum(w * x) / W; my <- sum(w * y) / W
  cov <- sum(w * (x - mx) * (y - my)) / W
  vx  <- sum(w * (x - mx)^2) / W
  vy  <- sum(w * (y - my)^2) / W
  den <- sqrt(vx * vy)
  if (den > 0) cov / den else NA_real_
}

#' WLS slope and p value, with HC3 standard errors when sandwich is installed.
wls_fit <- function(d) {
  if (nrow(d) < 4) return(tibble(slope = NA_real_, p_value = NA_real_))
  m <- lm(fitness ~ ddg, data = d, weights = d$weight)
  p <- tryCatch({
    if (requireNamespace("sandwich", quietly = TRUE) &&
        requireNamespace("lmtest", quietly = TRUE)) {
      ct <- lmtest::coeftest(m, vcov. = sandwich::vcovHC(m, type = "HC3"))
      ct["ddg", 4]
    } else {
      summary(m)$coefficients["ddg", 4]
    }
  }, error = function(e) NA_real_)
  tibble(slope = unname(coef(m)["ddg"]), p_value = unname(p))
}

#' Assign each variant to an AGGRESCAN class, reporting what falls outside.
classify_aap <- function(d, breaks) {
  edges  <- unname(breaks)
  labels <- names(breaks)[-length(breaks)]
  out <- sum(d$agg < edges[1] | d$agg >= edges[length(edges)], na.rm = TRUE)
  if (out > 0) {
    message("  ", out, " of ", nrow(d),
            " variants fall outside the AGGRESCAN class range (",
            edges[1], " to ", edges[length(edges)], ") and are dropped")
  }
  d %>%
    mutate(aap_class = cut(agg, breaks = edges, labels = labels,
                           right = FALSE),
           aap_class = factor(as.character(aap_class), levels = labels)) %>%
    filter(!is.na(aap_class))
}

stratified_r <- function(variants, breaks) {
  if (is.null(variants)) return(NULL)
  variants %>%
    classify_aap(breaks) %>%
    group_by(polyP, polyQ, polyq_length, aap_class) %>%
    filter(n() >= 3) %>%
    group_modify(~ bind_cols(
      tibble(n = nrow(.x),
             r = weighted_pearson(.x$ddg, .x$fitness, .x$weight)),
      wls_fit(.x))) %>%
    ungroup() %>%
    group_by(polyP, polyQ) %>%
    mutate(p_adj = p.adjust(p_value, method = "BH")) %>%
    ungroup()
}

## ======================================================= panel builders ==

#' The fitted nucleation surface over ddG and AGGRESCAN score.
#'
#' fit_masked is already masked by the collaborator, so the blank cells are
#' regions the fit does not support, not regions of low nucleation. That is
#' worth a sentence in the legend.
#' @param title small heading above the panel, naming the FoldX model the
#'   surface was computed from. The main figures use the tetramer and the
#'   supplements the single chain, and the two are impossible to tell apart
#'   by eye, so each panel says which it is.
surface_panel <- function(d, facet = c("grid", "row"), limits = NS_LIMITS,
                          title = NULL) {
  facet <- match.arg(facet)
  if (is.null(d)) return(NULL)

  rng <- range(d$fit_masked, na.rm = TRUE)
  if (rng[1] < limits[1] || rng[2] > limits[2]) {
    message("  fitted values span ", sprintf("%.2f to %.2f", rng[1], rng[2]),
            " - clamped to ", limits[1], " / ", limits[2])
  }

  p <- ggplot(d, aes(ddg_model, agg_model, fill = fit_masked)) +
    geom_raster(interpolate = TRUE) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "red",
               linewidth = pt_line(0.4)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "red",
               linewidth = pt_line(0.4)) +
    nucleation_fill(limits = limits) +
    ## Three breaks, not the default seven: with nine polyQ panels in one
    ## row each is about 18 mm wide, and a full set of tick labels at 5 pt
    ## overlaps into an unreadable band.
    scale_x_continuous(expand = c(0, 0),
                       breaks = scales::breaks_pretty(n = 3)) +
    scale_y_continuous(expand = c(0, 0)) +
    labs(x = expression(paste("FoldX ", Delta, Delta, "G")),
         y = "AGGRESCAN score", title = title) +
    theme_nature(border = TRUE) +
    theme(legend.position = "right",
          legend.key.width = unit(2, "mm"),
          plot.title = element_text(size = BASE_PT, face = "bold", hjust = 0),
          axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1))

  if (facet == "grid" && dplyr::n_distinct(d$polyP) > 1) {
    p + facet_grid(polyP ~ polyQ)
  } else {
    p + facet_wrap(~ polyQ, nrow = 1)
  }
}

#' Weighted r against polyQ length, one column per predictor, with its CI.
#' @param title as in surface_panel(): which FoldX model these correlations
#'   were computed from.
regression_panel <- function(d, title = NULL) {
  if (is.null(d)) return(NULL)

  rows <- dplyr::n_distinct(d$polyP) > 1

  p <- ggplot(d, aes(polyQ, r_weighted)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "red",
               linewidth = pt_line(0.4)) +
    geom_errorbar(aes(ymin = r_ci_lo, ymax = r_ci_hi), width = 0.18,
                  linewidth = pt_line(LINE_PT)) +
    geom_point(size = POINT_MM * 1.6) +
    scale_y_continuous(limits = c(-1, 1)) +
    labs(x = "PolyQ length", y = "Weighted Pearson r", title = title) +
    ## Nine polyQ lengths across two facets in a third of the page: upright
    ## labels run into each other, so they are turned and set a point
    ## smaller. With five lengths it costs nothing.
    theme(plot.title = element_text(size = BASE_PT, face = "bold",
                                    hjust = 0),
          axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1,
                                     size = BASE_PT - 1))

  if (rows) p + facet_grid(polyP ~ predictor)
  else      p + facet_wrap(~ predictor, nrow = 1)
}

#' r between ddG and nucleation within each AGGRESCAN class.
#' @param title as in surface_panel(): which FoldX model the ddG came from.
stratified_panel <- function(d, show_sig = TRUE, title = NULL) {
  if (is.null(d) || nrow(d) == 0) return(NULL)

  present <- intersect(names(AAP_COLS), levels(d$aap_class))
  d <- d %>% mutate(aap_class = factor(as.character(aap_class),
                                       levels = present))

  p <- ggplot(d, aes(polyQ, r, colour = aap_class, group = aap_class)) +
    geom_hline(yintercept = 0, linetype = "dotted") +
    geom_line(linewidth = pt_line(DATA_PT)) +
    geom_point(size = POINT_MM * 1.4)

  ## Hollow marks the points that do not survive BH correction, so a filled
  ## point always means significant. Doing it the other way round reads as
  ## holes in the line.
  if (show_sig && "p_adj" %in% names(d)) {
    ns <- filter(d, is.na(p_adj) | p_adj >= SIG_CUTOFF)
    if (nrow(ns) > 0) {
      p <- p + geom_point(data = ns, shape = 21, fill = "white",
                          stroke = pt_line(0.5), size = POINT_MM * 1.4,
                          show.legend = FALSE)
    }
  }

  p <- p +
    scale_colour_manual(values = AAP_COLS[present], name = "AGGRESCAN\nclass",
                        drop = FALSE) +
    scale_y_continuous(limits = c(-1, 1)) +
    labs(x = "PolyQ length",
         y = expression(paste("r (", Delta, Delta, "G vs nucleation)")),
         title = title,
         caption = paste0("hollow: BH-adjusted P \u2265 ", SIG_CUTOFF)) +
    theme(legend.position = "right",
          plot.title = element_text(size = BASE_PT, face = "bold", hjust = 0),
          plot.caption = element_text(size = SMALL_PT, hjust = 0))

  if (dplyr::n_distinct(d$polyP) > 1) p + facet_wrap(~ polyP, nrow = 1) else p
}

#' How much each position's ddG moves when mutated, with its coverage.
#' Two stacked panels sharing one x axis, as in the notebook.
ddg_position_panel <- function(csv = COMPLETE_CSV,
                               structure = MAIN_STRUCTURE) {
  if (!file.exists(csv)) {
    message("missing: ", normalizePath(csv, mustWork = FALSE))
    return(NULL)
  }
  col <- paste0("foldx_stability_avg_", structure)
  d <- read_csv(csv, show_col_types = FALSE, progress = FALSE)
  if (!all(c("mut_position", col) %in% names(d))) {
    message("  ", basename(csv), " lacks mut_position or ", col)
    return(NULL)
  }

  WT_SEQ <- strsplit("ATLEKLMKAFESLKSF", "")[[1]]

  d <- d %>%
    filter(!is.na(mut_position)) %>%
    mutate(mut_position = as.integer(mut_position),
           ddg = .data[[col]]) %>%
    filter(mut_position >= 1, mut_position <= length(WT_SEQ))

  top <- ggplot(d, aes(factor(mut_position, levels = seq_along(WT_SEQ)), ddg)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "red",
               linewidth = pt_line(0.4)) +
    geom_violin(fill = "#C6DBEF", colour = "black",
                linewidth = pt_line(LINE_PT), scale = "width") +
    geom_boxplot(width = 0.12, outlier.shape = NA,
                 linewidth = pt_line(LINE_PT)) +
    scale_x_discrete(labels = WT_SEQ) +
    labs(x = NULL,
         y = expression(paste("FoldX ", Delta, Delta, "G")))

  bottom <- d %>%
    count(mut_position) %>%
    ggplot(aes(factor(mut_position, levels = seq_along(WT_SEQ)), n)) +
    geom_col(fill = "#C6DBEF", colour = "black",
             linewidth = pt_line(LINE_PT), width = 0.7) +
    scale_x_discrete(labels = WT_SEQ) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
    labs(x = "N17 position", y = "Variants")

  if (requireNamespace("patchwork", quietly = TRUE)) {
    patchwork::wrap_plots(top, bottom, ncol = 1,
                          heights = c(3, 1))
  } else {
    message("  patchwork not installed - only the violin half is returned")
    top
  }
}

