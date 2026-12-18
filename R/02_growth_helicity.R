# =============================================================================
# 02_growth_helicity.R - the helicity and growth panels of Figure 5
#
# Functions and configuration only; nothing here draws or saves. Sourced by
# figure5_all.R after 00_setup.R.
#
# This is the three original scripts (Figure_5A.R, Figure_5B.R and
# figure_5C_and_supplementary.R) brought into the Nature sizing system:
#   - theme_nature() everywhere, so type sizes match the plotted panels
#   - every geom that carries its own text size (geom_signif, ggrepel,
#     annotate) goes through pt_text(), since those ignore the theme and are
#     the usual reason one panel's labels come out bigger than its neighbour's
#   - no ggsave() calls: the sizes live in the LAYOUT table in figure5_all.R
#   - theme_bw(base_size = 14) and the 5 x 4.5 inch saves are gone; a panel
#     saved at 5 inches and then placed at 60 mm has its text shrunk by half
#
# Two things about the statistics, flagged rather than silently changed:
#
#  1. CORR_UNIT. The original correlation is computed over every replicate
#     measurement of three variants (WT, LLLF, LKGG). The three variants are
#     what differ; the replicates are repeated measurements of the same three
#     helicity values, so they inflate n and give p-values like 1e-132 for
#     what is really an n = 3 relationship. "replicate" reproduces the
#     original numbers exactly; "variant" collapses to variant means first
#     and reports an honest n. The panels say which was used.
#  2. CORR_Y_LABEL. The summary panel's y-axis in the original script reads
#     "Helicity % vs nucleation score", but the quantity correlated is
#     relative growth, not the nucleation score. The default label says
#     growth. Change it here if the growth values are in fact scores.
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
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(stringr)
  library(tibble)
})

## -------------------------------------------------------------- inputs ----

## Both workbooks live in data_required/, like every other input. The
## originals read them from the working directory; find_input() looks in
## data_required/ first and falls back to the working directory, so a copy
## still sitting beside the script keeps working. The match ignores case and
## accepts .xlsx or .xls.
find_input <- function(stem, dirs = c(DATA_DIR, "."),
                       exts = c("xlsx", "xls")) {
  for (d in dirs) {
    exact <- file.path(d, paste0(stem, ".", exts))
    hit   <- exact[file.exists(exact)]
    if (length(hit)) return(hit[1])
    ## case-insensitive fallback: Windows is forgiving about this, Linux is not
    if (dir.exists(d)) {
      cand <- list.files(d, pattern = paste0("^", stem, "\\.(", 
                                             paste(exts, collapse = "|"), ")$"),
                         ignore.case = TRUE, full.names = TRUE)
      if (length(cand)) return(cand[1])
    }
  }
  file.path(dirs[1], paste0(stem, ".", exts[1]))   # for the error message
}

GROWTH_XLSX   <- find_input("Bernardo_polyQ_Growth")
HELICITY_XLSX <- find_input("MD_vs_agadir_processed")

## The N17 + polyQ stretch the MD helicity profile is computed over. Position
## labels run from 2, as in the original script.
WT_SEQ     <- "ATLEKLMKAFESLKSFQQQQQQQQQQQQQQQQ"
FIRST_POS  <- 2

## ------------------------------------------------------------- settings ---

CORR_UNIT    <- "replicate"   # "replicate" (as published) or "variant"
CORR_Y_LABEL <- "Pearson r\nhelicity vs relative growth"
GROWTH_LABEL <- "Relative growth (%)\n(-URA-ADE / -URA)"

## ------------------------------------------------------------- palettes ---

## The pale 25Q fill is nearly invisible at 5 pt on white, so every marker
## that uses it is drawn as shape 21 with a black outline.
Q_COLS <- c("25Q" = "#d9e6f5", "45Q" = "#08519c")

## WT grey, LLLF blue, LKGG red, as in the original.
VARIANT_COLS  <- c(WT = "grey40", LLLF = "#0000CD", LKGG = "red3")
VARIANT_ORDER <- c("LLLF", "WT", "LKGG")   # low to high helicity

## =========================================================== loading =======

#' The helicity column arrives as a stringified list in some rows and as a
#' numeric in others; parse both without guessing.
safe_parse_list <- function(x) {
  if (is.numeric(x)) return(x)
  if (is.list(x))    return(unlist(x))
  if (all(is.na(x))) return(numeric(0))
  as.numeric(str_extract_all(as.character(x), "-?\\d+\\.?\\d*")[[1]])
}

#' Growth measurements, with the grouping variables the panels need.
load_growth <- function(path = GROWTH_XLSX) {
  if (!file.exists(path)) {
    message("growth data not found at ", path, " - the helicity and growth ",
            "panels are skipped.")
    return(NULL)
  }
  if (!requireNamespace("readxl", quietly = TRUE)) {
    message("install.packages(\"readxl\") to read ", basename(path))
    return(NULL)
  }

  message("growth data: ", normalizePath(path))
  readxl::read_excel(path) %>%
    mutate(
      polyP   = factor(ifelse(grepl("QP_", lib), "polyP", "ΔP"),
                       levels = c("polyP", "ΔP")),
      polyQ   = factor(ifelse(grepl("^25", lib), "25Q", "45Q"),
                       levels = c("25Q", "45Q")),
      variant = factor(sub(".*_", "", lib), levels = VARIANT_ORDER),
      ## polyQ length kept in the x value so the significance comparisons
      ## cannot straddle two backgrounds
      x = factor(paste(polyQ, variant, sep = "_"),
                 levels = as.vector(outer(VARIANT_ORDER, c("25Q", "45Q"),
                                          function(v, q) paste(q, v, sep = "_")))),
      condition = factor(paste0(polyQ, ifelse(polyP == "polyP", "11P", "ΔP")),
                         levels = c("25Q11P", "25QΔP",
                                    "45Q11P", "45QΔP"))
    )
}

#' Per-residue MD helicity profiles for the three variants.
load_helicity_profiles <- function(path = HELICITY_XLSX) {
  if (!file.exists(path)) {
    message("helicity data not found at ", path, " - skipped.")
    return(NULL)
  }
  if (!requireNamespace("readxl", quietly = TRUE)) {
    message("install.packages(\"readxl\") to read ", basename(path))
    return(NULL)
  }

  message("helicity data: ", normalizePath(path))
  d <- readxl::read_excel(path)
  d$helicity <- lapply(d$helicity, safe_parse_list)

  aa  <- strsplit(WT_SEQ, "")[[1]]
  lab <- sprintf("%s%d", aa, seq(FIRST_POS, FIRST_POS + length(aa) - 1))

  md_ids <- c(WT = "WT_MD", LLLF = "LLLF_MD", LKGG = "LKGG_MD")

  out <- imap_dfr(md_ids, function(id, nm) {
    row <- d %>% filter(ID == id)
    if (!nrow(row)) return(NULL)
    h <- row$helicity[[1]]
    if (!length(h)) return(NULL)
    if (length(h) != length(lab)) {
      message("  ", id, ": ", length(h), " helicity values for ",
              length(lab), " residues - plotted against the first ",
              min(length(h), length(lab)), ".")
    }
    n <- min(length(h), length(lab))
    tibble(variant = nm, pos = seq_len(n), label = lab[seq_len(n)],
           helicity = h[seq_len(n)])
  })

  if (!nrow(out)) return(NULL)
  out %>% mutate(variant = factor(variant, levels = c("WT", "LLLF", "LKGG")))
}

#' Mean helicity per variant, for the growth correlations.
load_helicity_means <- function(path = HELICITY_XLSX) {
  prof <- load_helicity_profiles(path)
  if (is.null(prof)) return(NULL)
  prof %>%
    group_by(variant) %>%
    summarise(mean_helicity = mean(helicity, na.rm = TRUE), .groups = "drop")
}

#' Growth joined to mean helicity, the table both the scatters and the
#' correlation summary are built from.
join_growth_helicity <- function(growth = load_growth(),
                                 helicity = load_helicity_means()) {
  if (is.null(growth) || is.null(helicity)) return(NULL)
  growth %>%
    mutate(variant = factor(as.character(variant),
                            levels = levels(helicity$variant))) %>%
    inner_join(helicity, by = "variant") %>%
    mutate(variant = factor(as.character(variant), levels = VARIANT_ORDER))
}

## ======================================================== statistics =======

#' One correlation per condition. unit = "variant" collapses to variant means
#' first, so n is the number of variants rather than the number of wells.
correlation_by_condition <- function(d, unit = CORR_UNIT) {
  if (is.null(d)) return(NULL)
  unit <- match.arg(unit, c("replicate", "variant"))

  if (unit == "variant") {
    d <- d %>%
      group_by(condition, polyQ, polyP, variant) %>%
      summarise(mean_helicity = mean(mean_helicity, na.rm = TRUE),
                growth = mean(growth, na.rm = TRUE), .groups = "drop")
  }

  d %>%
    group_by(condition, polyQ, polyP) %>%
    summarise(
      n = sum(complete.cases(mean_helicity, growth)),
      r = suppressWarnings(cor(mean_helicity, growth,
                               use = "complete.obs", method = "pearson")),
      p = tryCatch(cor.test(mean_helicity, growth)$p.value,
                   error = function(e) NA_real_),
      .groups = "drop") %>%
    mutate(
      stars = case_when(is.na(p)   ~ "",
                        p < 0.001  ~ "***",
                        p < 0.01   ~ "**",
                        p < 0.05   ~ "*",
                        TRUE       ~ "ns"),
      label = paste0("r = ", sprintf("%.2f", r), "\n", stars),
      unit  = unit)
}

## =========================================================== panels ========

#' 5A - per-residue MD helicity for the three variants.
helicity_profile_panel <- function(d = load_helicity_profiles(),
                                   source_note = "Mohanty et al., Adv. Sci., 2025") {
  if (is.null(d)) return(NULL)

  brk <- sort(unique(d$pos))
  lab <- d$label[match(brk, d$pos)]

  ggplot(d, aes(pos, helicity, colour = variant)) +
    geom_line(linewidth = pt_line(DATA_PT)) +
    geom_point(size = POINT_MM) +
    scale_colour_manual(values = VARIANT_COLS, name = NULL,
                        labels = c(WT = "Wild type", LLLF = "LLLF",
                                   LKGG = "LKGG")) +
    scale_x_continuous(breaks = brk, labels = lab, expand = c(0.01, 0)) +
    labs(x = "Htt position", y = "Helicity (%)",
         caption = source_note) +
    theme_nature() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1,
                                     size = BASE_PT - 1),
          plot.caption = element_text(size = SMALL_PT, colour = "grey35",
                                      hjust = 1)) +
    legend_inside(0.02, 0.98)
}

#' 5B - growth of the three variants in each polyP background, with t-tests
#' against WT within each polyQ length.
growth_variant_panel <- function(d = load_growth()) {
  if (is.null(d)) return(NULL)

  stats <- d %>%
    group_by(polyP, x, polyQ) %>%
    summarise(mean_growth = mean(growth, na.rm = TRUE),
              sem_growth  = sd(growth, na.rm = TRUE) /
                              sqrt(sum(!is.na(growth))),
              .groups = "drop")

  comparisons <- list(c("25Q_LLLF", "25Q_WT"), c("25Q_WT", "25Q_LKGG"),
                      c("45Q_LLLF", "45Q_WT"), c("45Q_WT", "45Q_LKGG"))

  ## Bracket heights from the data, per facet, rather than a fixed number:
  ## a hard-coded y sits in mid-air as soon as the data change.
  top <- d %>% group_by(polyP) %>%
    summarise(top = max(growth, na.rm = TRUE), .groups = "drop")

  p <- ggplot(d, aes(x, growth)) +
    geom_jitter(aes(fill = polyQ), width = 0.15, height = 0, shape = 21,
                size = POINT_MM * 1.3, stroke = pt_line(0.2), alpha = 0.9) +
    geom_errorbar(data = stats,
                  aes(x = x, ymin = mean_growth - sem_growth,
                      ymax = mean_growth + sem_growth),
                  inherit.aes = FALSE, width = 0.2,
                  linewidth = pt_line(LINE_PT)) +
    geom_point(data = stats, aes(x = x, y = mean_growth), inherit.aes = FALSE,
               shape = 18, size = POINT_MM * 1.8) +
    scale_fill_manual(values = Q_COLS, name = NULL) +
    scale_x_discrete(labels = function(v) sub("^\\d+Q_", "", v)) +
    facet_wrap(~ polyP, nrow = 1) +
    labs(x = NULL, y = GROWTH_LABEL) +
    ## Headroom for the brackets: they sit at 1.05 and 1.18 times the tallest
    ## point, so the ceiling has to clear 1.18 with room for the stars above.
    coord_cartesian(ylim = c(0, max(d$growth, na.rm = TRUE) * 1.32)) +
    theme_nature() +
    ## The legend goes under the panel rather than inside it. Inside, it lands
    ## in the top right corner, which is exactly where the dP brackets are.
    theme(legend.position = "bottom",
          legend.direction = "horizontal",
          legend.margin = margin(t = -2, b = 0),
          legend.key.size = unit(2.2, "mm"),
          legend.text = element_text(size = SMALL_PT),
          ## Six categories in two facets across half a column: upright
          ## labels collide, so they are turned and set one point smaller.
          axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1,
                                     size = BASE_PT - 1))

  if (requireNamespace("ggsignif", quietly = TRUE)) {
    y0 <- max(top$top) * 1.02
    p <- p + ggsignif::geom_signif(
      comparisons = comparisons, test = "t.test",
      y_position = y0 * c(1, 1.14, 1, 1.14),
      tip_length = 0.02, map_signif_level = TRUE,
      colour = "black", size = pt_line(LINE_PT),
      textsize = pt_text(SMALL_PT))
  } else {
    message("install.packages(\"ggsignif\") for the significance brackets ",
            "in 5B.")
  }
  p
}

#' Supp 5A-D - growth against mean helicity, one condition per panel, drawn
#' with shared limits so the four can be read against each other.
helicity_growth_scatter <- function(d, cond, stats = NULL,
                                    xlim = NULL, ylim = NULL) {
  if (is.null(d)) return(NULL)
  sub <- d %>% filter(condition == cond)
  if (!nrow(sub)) {
    message("no rows for condition ", cond, " - skipped.")
    return(NULL)
  }

  lab_df <- sub %>%
    group_by(variant) %>%
    summarise(mean_helicity = mean(mean_helicity, na.rm = TRUE),
              growth = mean(growth, na.rm = TRUE), .groups = "drop")

  p <- ggplot(sub, aes(mean_helicity, growth)) +
    geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = "grey50",
                linetype = "dashed", linewidth = pt_line(DATA_PT)) +
    geom_point(aes(fill = polyQ), shape = 21, size = POINT_MM * 1.3,
               stroke = pt_line(0.2), alpha = 0.9) +
    scale_fill_manual(values = Q_COLS, guide = "none") +
    labs(title = as.character(cond), x = "Helicity (%)", y = GROWTH_LABEL) +
    theme_nature() +
    theme(plot.title = element_text(size = BASE_PT, face = "bold", hjust = 0))

  if (!is.null(xlim)) p <- p + scale_x_continuous(limits = xlim)
  if (!is.null(ylim)) p <- p + scale_y_continuous(limits = ylim)

  if (requireNamespace("ggrepel", quietly = TRUE)) {
    p <- p + ggrepel::geom_text_repel(
      data = lab_df, aes(label = variant), size = pt_text(SMALL_PT),
      fontface = "bold", box.padding = 0.2, point.padding = 0.15,
      segment.colour = NA, min.segment.length = Inf, show.legend = FALSE)
  } else {
    p <- p + geom_text(data = lab_df, aes(label = variant),
                       size = pt_text(SMALL_PT), fontface = "bold",
                       vjust = -0.8)
  }

  if (!is.null(stats)) {
    s <- stats %>% filter(condition == cond)
    if (nrow(s)) {
      p <- p + annotate("text", x = Inf, y = Inf, hjust = 1.05, vjust = 1.2,
                        size = pt_text(SMALL_PT),
                        label = sprintf("r = %.2f\np = %s\nn = %d",
                                        s$r[1], signif(s$p[1], 2), s$n[1]))
    }
  }
  p
}

#' All four scatters at once, with limits shared across them.
helicity_growth_scatters <- function(d = join_growth_helicity(),
                                     stats = NULL) {
  if (is.null(d)) return(list())
  if (is.null(stats)) stats <- correlation_by_condition(d)

  xlim <- range(d$mean_helicity, na.rm = TRUE)
  ylim <- c(0, max(d$growth, na.rm = TRUE) * 1.25)

  conds <- levels(droplevels(d$condition))
  out <- map(conds, function(cc)
    helicity_growth_scatter(d, cc, stats, xlim, ylim))
  names(out) <- conds
  out
}

#' 5C - the four correlations side by side. style = "point" is the original
#' main-figure version; "bar" is the alternative in the same script.
corr_summary_panel <- function(d = correlation_by_condition(),
                               style = c("point", "bar")) {
  if (is.null(d) || !nrow(d)) return(NULL)
  style <- match.arg(style)

  if (unique(d$unit)[1] == "replicate") {
    message("5C: r and p computed over replicate wells of three variants - ",
            "see CORR_UNIT in 02_growth_helicity.R.")
  }

  p <- ggplot(d, aes(condition, r, fill = polyQ)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50",
               linewidth = pt_line(LINE_PT))

  if (style == "bar") {
    p <- p + geom_col(width = 0.65, colour = "black",
                      linewidth = pt_line(LINE_PT)) +
      geom_text(aes(label = label, y = ifelse(r >= 0, r + 0.08, r - 0.08),
                    vjust = ifelse(r >= 0, 0, 1)),
                size = pt_text(SMALL_PT))
  } else {
    p <- p + geom_point(shape = 21, size = POINT_MM * 2.6, colour = "black",
                        stroke = pt_line(0.3)) +
      geom_text(aes(label = label, y = ifelse(r >= 0, r + 0.08, r - 0.08),
                    vjust = ifelse(r >= 0, 0, 1)),
                size = pt_text(SMALL_PT))
  }

  p +
    scale_fill_manual(values = Q_COLS, guide = "none") +
    scale_y_continuous(breaks = seq(-1, 1, by = 0.5),
                       expand = expansion(mult = c(0.02, 0.08))) +
    coord_cartesian(ylim = c(-1.25, 1.25), clip = "off") +
    labs(x = NULL, y = CORR_Y_LABEL) +
    theme_nature() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1))
}
