# =============================================================================
# figures23_all.R - panels F, G and H of Figures 2 and 3
#
# Figure 2 is the polyP condition, Figure 3 the dP condition. The three panels
# are the same in both, so they are built once by a function and called twice.
#
#   F  mean nucleation by the chemical class of the introduced residue
#   G  mean nucleation by the chemical class of the wild-type residue
#   H  glycine and proline substitutions at K15, S16 and F17
#
# Run from the directory holding 00_setup.R and data_required/:
#   source("figures23_all.R")
#
# Panels stay in memory afterwards, named fig2f, fig2g, fig2h, fig3f, ...
#   PANELS23$fig2f
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(purrr); library(ggplot2)
  library(rstatix)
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
FIG_DIR <- file.path(ROOT, "output/figures_02_03")
dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)

PANELS23 <- list()

## Where the PolyQ-length key sits inside panel F, as a fraction of the panel.
## Lower the second number if it collides with the points or the asterisks.
LEGEND_POS <- c(0.02, 0.45)

## Legend size, for the polyQ-length key inside panel F. 5 pt is Nature's
## minimum, so shrink the keys and the dot before the type.
LEGEND_TITLE_PT <- SMALL_PT
LEGEND_TEXT_PT  <- SMALL_PT
LEGEND_KEY_MM   <- 2.2
LEGEND_DOT_MM   <- 1.1

## ================================================================== data ==

polyQ_path <- file.path(DATA_DIR, "polyQ_dataset.RData")
if (!file.exists(polyQ_path)) stop("Missing required file: ", polyQ_path)
load(polyQ_path)

AA_CLASS_LEVELS <- c("Aliphatic", "Aromatic", "Polar", "Charged",
                     "Glycine", "Proline")

classify_aa <- function(x) {
  factor(case_when(
    x %in% c("A", "V", "L", "I", "M")      ~ "Aliphatic",
    x %in% c("F", "Y", "W")                ~ "Aromatic",
    x %in% c("S", "T", "C", "N", "Q")      ~ "Polar",
    x %in% c("D", "E", "K", "R", "H")      ~ "Charged",
    x == "G"                               ~ "Glycine",
    x == "P"                               ~ "Proline",
    TRUE                                   ~ NA_character_),
    levels = AA_CLASS_LEVELS)
}

POLYQ_LEVELS <- c("25", "27", "33", "39", "45")
WT_SEQ       <- "ATLEKLMKAFESLKSF"

## wild-type residue at each position (the sequence starts at position 2)
wt_position_info <- tibble(
  position = seq_len(nchar(WT_SEQ)) + 1,
  WT_AA    = strsplit(WT_SEQ, "")[[1]]
) %>%
  mutate(WT_AA_class = classify_aa(WT_AA))

dat <- polyQ_dataset %>%
  filter(ID != "WT",
         sigma_norm_iqr < 0.35,
         Mut != "*",
         !is.na(fitness_norm_to_each_own)) %>%
  mutate(AA_class     = classify_aa(Mut),
         polyQ_length = factor(polyQ_length, levels = POLYQ_LEVELS),
         polyP_status = factor(polyP_status, levels = c("polyP", "nopolyP")),
         position     = as.numeric(Pos)) %>%
  left_join(wt_position_info, by = "position")

## Which condition goes in which figure.
CONDITIONS <- c(fig2 = "polyP", fig3 = "nopolyP")
COND_LABEL <- c(polyP = "polyP", nopolyP = "ΔP")

## =========================================================== F and G ==
## Both panels are the same plot with a different grouping variable, so one
## function builds either. Keeping them in one function is what guarantees
## they match: a change to the dot size or the error bars cannot reach one
## and miss the other.

mean_by_class <- function(d, class_var) {
  d %>%
    filter(!is.na(.data[[class_var]])) %>%
    group_by(class = .data[[class_var]], polyQ_length) %>%
    summarise(mean_score = mean(fitness_norm_to_each_own, na.rm = TRUE),
              n  = n(),
              se_score = sd(fitness_norm_to_each_own, na.rm = TRUE) / sqrt(n()),
              .groups = "drop")
}

## Shared y limits across F and G within a condition, so the two panels can be
## read against each other.
common_ylim <- function(d) {
  s <- bind_rows(mean_by_class(d, "AA_class"),
                 mean_by_class(d, "WT_AA_class"))
  c(min(s$mean_score - s$se_score, na.rm = TRUE) - 0.15,
    max(s$mean_score + s$se_score, na.rm = TRUE) + 0.30)
}

class_dotplot <- function(d, class_var, title_text, ylim, keep_legend = FALSE,
                          stats_file = NULL) {

  df_summary <- mean_by_class(d, class_var)

  stat_test <- d %>%
    filter(!is.na(.data[[class_var]])) %>%
    group_by(class = .data[[class_var]]) %>%
    kruskal_test(fitness_norm_to_each_own ~ polyQ_length) %>%
    add_significance("p") %>%
    mutate(y.position = max(df_summary$mean_score + df_summary$se_score,
                            na.rm = TRUE) + 0.15)

  if (!is.null(stats_file)) {
    readr::write_csv(stat_test, file.path(FIG_DIR, stats_file))
  }

  present <- levels(droplevels(df_summary$class))

  p <- ggplot(df_summary, aes(class, mean_score, fill = polyQ_length)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
    geom_errorbar(aes(ymin = mean_score - se_score,
                      ymax = mean_score + se_score),
                  position = position_dodge(width = 0.7),
                  width = 0.12, colour = "black") +
    geom_point(position = position_dodge(width = 0.7), shape = 21,
               size = POINT_MM * 2.5, colour = "black", stroke = pt_line(0.3)) +
    geom_text(data = stat_test, aes(class, y.position, label = p.signif),
              inherit.aes = FALSE, size = STAT_SIZE) +
    scale_fill_brewer(palette = "Blues", name = "PolyQ length") +
    scale_x_discrete(limits = present) +
    scale_y_continuous(limits = ylim, expand = expansion(mult = c(0, 0))) +
    labs(x = NULL, y = "Nucleation score", title = title_text) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1))

  if (keep_legend) {
    p + legend_inside(LEGEND_POS[1], LEGEND_POS[2], c(0, 1)) +
      theme(legend.title = element_text(size = LEGEND_TITLE_PT),
            legend.text = element_text(size = LEGEND_TEXT_PT),
            legend.key.height = unit(LEGEND_KEY_MM, "mm"),
            legend.key.width = unit(LEGEND_KEY_MM, "mm"),
            legend.spacing.y = unit(0, "mm")) +
      guides(fill = guide_legend(byrow = TRUE,
                                 override.aes = list(size = LEGEND_DOT_MM)))
  } else {
    p + theme(legend.position = "none")
  }
}

## ================================================================== H ==
## Glycine and proline at the three positions, as lines across polyQ length.
## The y range is shared by both conditions so Figure 2H and Figure 3H can be
## compared directly.

TARGET_POSITIONS <- c(15, 16, 17)
POSITION_LABELS  <- c(`15` = "K15", `16` = "S16", `17` = "F17")

gp_data <- dat %>%
  filter(Pos %in% TARGET_POSITIONS, Mut %in% c("G", "P"))

gp_range <- range(gp_data$fitness_norm_to_each_own, na.rm = TRUE)
GP_YLIM  <- c(floor(gp_range[1] * 2) / 2 - 0.25,
              ceiling(gp_range[2] * 2) / 2 + 0.25)

gp_plot <- function(d, status) {

  df_plot <- d %>%
    filter(polyP_status == status) %>%
    mutate(position = factor(Pos, levels = TARGET_POSITIONS,
                             labels = POSITION_LABELS[
                               as.character(TARGET_POSITIONS)]),
           mutation = factor(Mut, levels = c("G", "P"),
                             labels = c("Glycine", "Proline")))

  ggplot(df_plot, aes(polyQ_length, fitness_norm_to_each_own,
                      group = mutation, linetype = mutation,
                      shape = mutation)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
    geom_line(colour = "black") +
    geom_point(size = POINT_MM * 2, colour = "black") +
    facet_wrap(~ position, nrow = 1) +
    scale_x_discrete(labels = paste0(POLYQ_LEVELS, "Q")) +
    scale_linetype_manual(values = c(Glycine = "solid", Proline = "dashed"),
                          name = NULL) +
    scale_shape_manual(values = c(Glycine = 16, Proline = 1), name = NULL) +
    coord_cartesian(ylim = GP_YLIM) +
    labs(x = NULL, y = "Nucleation score") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1)) +
    legend_inside(0.98, 0.98, c(1, 1))
}

## =============================================================== A, B, C ==

## ---- 2A  synonymous variants, 25Q vs 45Q (polyP) --------------------------

synonymous_path <- file.path(DATA_DIR, "synonymous.RData")

## Loaded into its own environment: an .RData file may hold the table under a
## different name, and this reports what is actually in it instead of failing
## silently.
synonymous <- NULL
if (!file.exists(synonymous_path)) {
  message("2A/3A: file not found at ", normalizePath(synonymous_path,
                                                     mustWork = FALSE))
} else {
  e <- new.env()
  loaded <- load(synonymous_path, envir = e)
  message("2A/3A: ", basename(synonymous_path), " contains: ",
          paste(loaded, collapse = ", "))

  cand <- loaded[vapply(loaded, function(n) is.data.frame(e[[n]]),
                        logical(1))]
  if (length(cand) == 0) {
    message("2A/3A: no data frame inside - panels skipped.")
  } else {
    synonymous <- e[[cand[1]]]
    needed <- c("fitness", "polyQ_length", "polyP_status")
    if (!all(needed %in% names(synonymous))) {
      message("2A/3A: '", cand[1], "' lacks column(s): ",
              paste(setdiff(needed, names(synonymous)), collapse = ", "),
              " - panels skipped. Columns present: ",
              paste(names(synonymous), collapse = ", "))
      synonymous <- NULL
    }
  }
}

if (!is.null(synonymous)) {

  synonymous <- as.data.frame(synonymous)
  message("2A/3A: rows per length and condition:")
  print(table(synonymous$polyQ_length, synonymous$polyP_status))

  syn <- synonymous %>% filter(polyP_status == "polyP")
  ref_25Q <- syn %>% filter(polyQ_length == 25) %>%
    summarise(m = mean(fitness, na.rm = TRUE)) %>% pull(m)

  syn_plot <- syn %>%
    filter(polyQ_length %in% c(25, 45)) %>%
    mutate(polyQ_length = factor(polyQ_length, levels = c(25, 45)),
           fitness_norm_25Q = fitness - ref_25Q)

  PANELS23$fig2a <- tryCatch(ggplot(syn_plot, aes(polyQ_length, fitness_norm_25Q,
                                         fill = polyQ_length)) +
    geom_violin(colour = "black", width = 0.9, trim = FALSE) +
    geom_jitter(colour = "black", width = 0.15, alpha = 0.8) +
    geom_boxplot(width = 0.12, outlier.shape = NA, alpha = 0.35,
                 colour = "black") +
    stat_compare_means(comparisons = list(c("25", "45")), method = "t.test",
                       label = "p.signif", size = STAT_SIZE,
                       tip.length = 0.01) +
    scale_fill_manual(values = c(`25` = "#EFF3FF", `45` = "#08519C")) +
    scale_x_discrete(labels = c(`25` = "25Q", `45` = "45Q")) +
    coord_cartesian(ylim = c(-1, 2)) +
    annotate("text", x = Inf, y = Inf, label = "Synonymous",
             hjust = 1.1, vjust = 1.4, size = pt_text(BASE_PT)) +
    labs(x = NULL, y = "Nucleation score") +
    theme(legend.position = "none"),
    error = function(e) {
      message("2A failed: ", conditionMessage(e)); NULL })

  print(syn_plot %>%
          summarise(mean_25Q = mean(fitness_norm_25Q[polyQ_length == "25"],
                                    na.rm = TRUE),
                    mean_45Q = mean(fitness_norm_25Q[polyQ_length == "45"],
                                    na.rm = TRUE)) %>%
          mutate(difference = mean_45Q - mean_25Q))
  ## ---- 3A  synonymous variants, 25Q vs 45Q in both polyP conditions -------

  ref_polyP <- synonymous %>%
    filter(polyQ_length == 25, polyP_status == "polyP") %>%
    summarise(m = mean(fitness, na.rm = TRUE)) %>% pull(m)

  syn_both <- synonymous %>%
    filter(polyQ_length %in% c(25, 45)) %>%
    mutate(fitness_norm = fitness - ref_polyP,
           polyQ = factor(polyQ_length, levels = c(25, 45),
                          labels = c("25Q", "45Q")),
           polyP_status = factor(polyP_status,
                                 levels = c("polyP", "nopolyP"),
                                 labels = c("polyP", "\u0394polyP")))

  ## 25Q vs 45Q within each condition, Holm-corrected across the two tests
  p_adj <- p.adjust(
    vapply(levels(syn_both$polyP_status), function(s)
      t.test(fitness_norm ~ polyQ, data = filter(syn_both, polyP_status == s),
             var.equal = FALSE)$p.value, numeric(1)),
    method = "holm")

  p_lab <- function(p) {
    if (p < 0.001) "***" else if (p < 0.01) "**" else
      if (p < 0.05) "*" else "ns"
  }

  ## Brackets drawn from the data rather than hard-coded, so they follow the
  ## violins if the data change.
  bracket_y <- syn_both %>%
    group_by(polyP_status) %>%
    summarise(top = max(fitness_norm, na.rm = TRUE), .groups = "drop") %>%
    mutate(x = as.numeric(polyP_status),
           y = top + 0.12,
           label = vapply(as.character(polyP_status),
                          function(s) p_lab(p_adj[[s]]), character(1)))

  PANELS23$fig3a <- tryCatch(ggplot(syn_both, aes(polyP_status, fitness_norm,
                                         fill = polyQ)) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    geom_violin(aes(linetype = polyP_status),
                position = position_dodge(width = 0.8), trim = FALSE,
                alpha = 0.8) +
    geom_jitter(position = position_jitterdodge(jitter.width = 0.08,
                                                dodge.width = 0.8),
                alpha = 0.8, colour = "black") +
    geom_boxplot(position = position_dodge(width = 0.8), width = 0.12,
                 outlier.shape = NA, alpha = 0.35, colour = "black") +
    ## brackets drawn as plain segments, so no extra package is involved
    geom_segment(data = bracket_y, inherit.aes = FALSE,
                 aes(x = x - 0.2, xend = x + 0.2, y = y, yend = y)) +
    geom_segment(data = bracket_y, inherit.aes = FALSE,
                 aes(x = x - 0.2, xend = x - 0.2, y = y, yend = y - 0.04)) +
    geom_segment(data = bracket_y, inherit.aes = FALSE,
                 aes(x = x + 0.2, xend = x + 0.2, y = y, yend = y - 0.04)) +
    geom_text(data = bracket_y, inherit.aes = FALSE,
              aes(x = x, y = y, label = label), vjust = -0.3,
              size = STAT_SIZE) +
    scale_fill_manual(values = c(`25Q` = "#EFF3FF", `45Q` = "#08519C"),
                      name = NULL,
                      guide = guide_legend(override.aes = list(
                        shape = 16, colour = NA, alpha = 1, linetype = 0))) +
    ## names built with setNames: R does not allow \uXXXX inside backticks
    scale_linetype_manual(
      values = setNames(c("solid", "dashed"), c("polyP", "\u0394polyP")),
      guide = "none") +
    coord_cartesian(ylim = c(-1, 2)) +
    annotate("text", x = Inf, y = Inf, label = "Synonymous",
             hjust = 1.1, vjust = 1.4, size = pt_text(BASE_PT)) +
    labs(x = NULL, y = "Nucleation score") +
    legend_inside(0.015, 0.80, c(0, 1)),
    error = function(e) {
      message("3A failed: ", conditionMessage(e)); NULL })

}

## ---- 2B / 3B  all mutations, by polyQ length ------------------------------
## 2B is one violin per length; 3B splits each length by polyP status, with
## every length referenced to its own polyP wild type.

df_filtered <- polyQ_dataset %>%
  filter(sigma_norm_iqr < 0.35) %>%
  mutate(polyQ_length = factor(polyQ_length, levels = POLYQ_LEVELS))

VIOLIN_YLIM <- c(-6, 4)
QLABELS <- setNames(paste0(POLYQ_LEVELS, "Q"), POLYQ_LEVELS)

PANELS23$fig2b <- ggplot(df_filtered,
                         aes(polyQ_length, fitness_norm_to_each_own,
                             fill = polyQ_length)) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_violin(colour = "black", scale = "width", trim = FALSE) +
  geom_boxplot(width = 0.15, outlier.shape = NA, alpha = 0.5) +
  stat_summary(fun = median, geom = "point", size = POINT_MM,
               colour = "grey40") +
  scale_fill_brewer(palette = "Blues") +
  scale_x_discrete(labels = QLABELS) +
  coord_cartesian(ylim = VIOLIN_YLIM) +
  annotate("text", x = -Inf, y = Inf, label = "All mutations",
           hjust = -0.1, vjust = 1.4, size = pt_text(BASE_PT)) +
  labs(x = NULL, y = "Nucleation score") +
  theme(legend.position = "none")

df_norm <- df_filtered %>%
  filter(!is.na(fitness_norm_to_each_own)) %>%
  group_by(polyQ_length) %>%
  mutate(ref_fitness = mean(fitness[ID == "WT" & polyP_status == "polyP"],
                            na.rm = TRUE)) %>%
  ungroup() %>%
  mutate(fitness_norm_group = fitness - ref_fitness,
         polyP_status = factor(polyP_status,
                               levels = c("polyP", "nopolyP")))

PANELS23$fig3b <- ggplot(df_norm, aes(polyQ_length, fitness_norm_group,
                                      fill = polyQ_length)) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_violin(aes(group = interaction(polyQ_length, polyP_status),
                  linetype = polyP_status),
              colour = "black", scale = "width", trim = FALSE,
              position = position_dodge(width = 0.8), alpha = 0.6) +
  geom_boxplot(aes(group = interaction(polyQ_length, polyP_status)),
               width = 0.15, outlier.shape = NA,
               position = position_dodge(width = 0.8), alpha = 0.5) +
  stat_summary(aes(group = interaction(polyQ_length, polyP_status)),
               fun = median, geom = "point", size = POINT_MM,
               colour = "grey40", position = position_dodge(width = 0.8)) +
  scale_fill_brewer(palette = "Blues", guide = "none") +
  scale_linetype_manual(values = c(polyP = "solid", nopolyP = "22"),
                        labels = c(polyP = "polyP",
                                   nopolyP = "ΔP"),
                        name = NULL) +
  scale_x_discrete(labels = QLABELS) +
  coord_cartesian(ylim = VIOLIN_YLIM) +
  annotate("text", x = -Inf, y = Inf, label = "All mutations",
           hjust = -0.1, vjust = 1.4, size = pt_text(BASE_PT)) +
  labs(x = NULL, y = "Nucleation score") +
  legend_inside(0.98, 0.04, c(1, 0))

## ---- 2C / 3C  frequency of effect categories ------------------------------

FDR_COLS <- c(`NS- 10%` = "#DF9292", `WT-like` = "#F2F2F2",
              `NS+ 10%` = "#7979BE")

fdr_data <- df_filtered %>%
  mutate(FDR_category = factor(case_when(
            p.adjust < 0.1 & fitness_norm_to_each_own < 0 ~ "NS- 10%",
            p.adjust < 0.1 & fitness_norm_to_each_own > 0 ~ "NS+ 10%",
            TRUE ~ "WT-like"),
            levels = c("NS- 10%", "WT-like", "NS+ 10%")))

stacked_plot <- function(status, keep_legend = FALSE) {
  d <- fdr_data %>%
    filter(polyP_status == status) %>%
    count(polyQ_length, FDR_category, name = "Count") %>%
    group_by(polyQ_length) %>%
    mutate(Percentage = 100 * Count / sum(Count)) %>%
    ungroup()

  p <- ggplot(d, aes(polyQ_length, Percentage, fill = FDR_category)) +
    geom_col(width = 0.7, colour = NA) +
    geom_text(aes(label = paste0(round(Percentage, 1), "%")),
              position = position_stack(vjust = 0.5), size = STAT_SIZE) +
    scale_fill_manual(values = FDR_COLS, name = "Category (FDR = 0.1)") +
    scale_x_discrete(labels = QLABELS) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.02))) +
    labs(x = NULL, y = "Frequency (%)")

  if (keep_legend) p + theme(legend.position = "right")
  else             p + theme(legend.position = "none")
}

PANELS23$fig2c <- stacked_plot("polyP",   keep_legend = TRUE)
PANELS23$fig3c <- stacked_plot("nopolyP", keep_legend = TRUE)

## ====================================================== build the panels ==

walk2(names(CONDITIONS), CONDITIONS, function(fig, status) {

  d    <- filter(dat, polyP_status == status)
  ylim <- common_ylim(d)

  ## f is the wild-type residue class, g the introduced one: "Mut from"
  ## before "Mut to". The legend goes on whichever comes first.
  PANELS23[[paste0(fig, "f")]] <<- class_dotplot(
    d, "WT_AA_class", "Mut from", ylim, keep_legend = TRUE,
    stats_file = paste0("stats_", fig, "F_WT_class_", status, ".csv"))

  PANELS23[[paste0(fig, "g")]] <<- class_dotplot(
    d, "AA_class", "Mut to", ylim, keep_legend = FALSE,
    stats_file = paste0("stats_", fig, "G_mutation_class_", status, ".csv"))

  PANELS23[[paste0(fig, "h")]] <<- gp_plot(gp_data, status)
})

## ======================================================= save and assemble ==
## Widths are fractions of the Nature column widths; heights in mm. Everything
## about size lives in this table.
##
## Height budget for each figure: three panel rows at 42 mm plus the heatmap
## row (about 45 mm) comes to roughly 130 mm, leaving room for the panel
## letters, the gaps between rows and the legend inside Nature's 170 mm. If a
## row needs to grow, take the millimetres from another row rather than from
## the margin.
##
## Width budget per row: the three fractions must add up to about 1, allowing
## for the gaps. Row A-C is 0.28 + 0.38 + 0.34; row F-H is 0.4 + 0.3 + 0.3.

LAYOUT23 <- tribble(
  ~panel,   ~file,                      ~width,     ~height,
  "fig2a",  "Figure_2A_synonymous",     W2 * 0.28,  42,
  "fig2b",  "Figure_2B_all_mutations",  W2 * 0.38,  42,
  "fig2c",  "Figure_2C_FDR_frequency",  W2 * 0.34,  42,
  "fig3a",  "Figure_3A_synonymous",     W2 * 0.28,  42,
  "fig3b",  "Figure_3B_all_mutations",  W2 * 0.38,  42,
  "fig3c",  "Figure_3C_FDR_frequency",  W2 * 0.34,  42,
  "fig2f",  "Figure_2F_mut_from",       W2 * 0.3,   42,
  "fig2g",  "Figure_2G_mut_to",         W2 * 0.4,   42,
  "fig2h",  "Figure_2H_Gly_Pro",        W2 * 0.3,   42,
  "fig3f",  "Figure_3F_mut_from",       W2 * 0.3,   42,
  "fig3g",  "Figure_3G_mut_to",         W2 * 0.4,   42,
  "fig3h",  "Figure_3H_Gly_Pro",        W2 * 0.3,   42
)

walk(seq_len(nrow(LAYOUT23)), function(i) {
  row <- LAYOUT23[i, ]
  if (is.null(PANELS23[[row$panel]])) {
    message("skipped (not built): ", row$panel); return(invisible(NULL))
  }
  save_fig(PANELS23[[row$panel]], row$file, row$width, row$height)
})

## One row per figure, assembled in R so the three panels share a baseline and
## their plot areas align. Placing the PNGs by hand does not give you that.
if (requireNamespace("patchwork", quietly = TRUE)) {
  library(patchwork)

  walk(names(CONDITIONS), function(fig) {
    row <- PANELS23[[paste0(fig, "f")]] |
           PANELS23[[paste0(fig, "g")]] |
           PANELS23[[paste0(fig, "h")]]
    ## No panel letters here: they are added by hand in Inkscape, so the
    ## assembled row is only for checking that the panels align.
    row <- row + plot_layout(widths = c(0.3, 0.4, 0.3))
    save_fig(row, paste0(toupper(fig), "_FGH_row"), width = W2, height = 50)
  })
} else {
  message("patchwork not installed - the assembled rows were skipped.")
}

message("\nDone. Panels in ", normalizePath(FIG_DIR), "/")
type_spec()

