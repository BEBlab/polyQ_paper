# =============================================================================
# figure5_all.R - Figure 5 and Supplementary Figure 5, every panel
#
#   source("figure5_all.R")
#   PANELS5$fig5c ; names(PANELS5)
#
# Figure 5         a  MD helicity profile, WT / LLLF / LKGG
#                  b  growth of the three variants, polyP and dP
#                  c  the 6N8C structure (artwork, placed from schematic/)
#                  d  nucleation across the ddG / AGGRESCAN plane, oligomer
#
# Supplementary 5  a-d  growth against helicity, one panel per condition
#                  e    the same surfaces for the monomer
#                  f    weighted r against polyQ length, oligomer
#                  g    weighted r against polyQ length, monomer
#                  h    r within each AGGRESCAN class, oligomer
#                  i    r within each AGGRESCAN class, monomer
#
# The panels come from three places and are all drawn through one theme:
#   00_setup.R               sizes, theme, palettes, saving
#   01_collaborator_panels.R the ddG / AGGRESCAN tables (shared with Figure 6)
#   02_growth_helicity.R     the helicity and growth panels (a-c, supp a-d)
# =============================================================================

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
source(file.path(ROOT, "R", "02_growth_helicity.R"))

FIG_DIR <- file.path(ROOT, "output/figure_05")
dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)

PANELS5 <- list()

## ============================================ 1. helicity and growth, a-c ==

message("\n--- Figure 5a-c: helicity and growth ----------------------------")

growth_df   <- load_growth()
helicity_df <- load_helicity_profiles()
merged_df   <- join_growth_helicity(growth_df, load_helicity_means())

PANELS5$fig5a <- helicity_profile_panel(helicity_df)
PANELS5$fig5b <- growth_variant_panel(growth_df)

## The correlations themselves are not a panel in either figure: the four
## scatters in Supp 5a-d show the same four relationships with the data
## visible, so a summary of them would say nothing new. They are still
## computed, written to a csv and annotated on those scatters.
corr_df <- correlation_by_condition(merged_df)

## ---- 5c  the 6N8C structure -----------------------------------------------
## Rendered outside R and placed here, so it is sized by the same table as
## every plotted panel instead of being dropped into the composite by hand.
## A copy in data_required/ wins over the one committed beside the script.
ART_5C <- local({
  in_data <- file.path(DATA_DIR, "Figure_5C_6N8C_structure.png")
  if (file.exists(in_data)) in_data
  else file.path(ROOT, "figures/figure_05_structure_aggregation",
                 "schematic", "Figure_5C_6N8C_structure.png")
})
PANELS5$fig5c <- image_panel(ART_5C, "5c")

if (!is.null(corr_df)) {
  write_csv(corr_df, file.path(FIG_DIR, "Figure_5_helicity_growth_correlations.csv"))
  print(corr_df)
}

## Supp 5a-d: the scatters behind those four correlations, shared limits.
scatters <- helicity_growth_scatters(merged_df, corr_df)
for (i in seq_along(scatters)) {
  PANELS5[[paste0("supp5", letters[i])]] <- scatters[[i]]
}

## ============================== 2. ddG / AGGRESCAN, oligomer and monomer ===
## The surfaces arrive pre-fitted and masked in R_surface_grid.csv, so
## fit_masked is plotted as it comes and nothing is refitted here. Blank cells
## are regions the fit does not support, not regions of low nucleation - worth
## saying so in the legend.

message("\n--- Figure 5d: surfaces, ", MAIN_STRUCTURE, " ------------------")

surf_olig <- load_surface(MAIN_STRUCTURE, "pointmutations")
surf_mono <- load_surface(SUPP_STRUCTURE, "pointmutations")
reg_olig  <- load_regression(MAIN_STRUCTURE, "pointmutations")
reg_mono  <- load_regression(SUPP_STRUCTURE, "pointmutations")
var_olig  <- load_variants(MAIN_STRUCTURE, "pointmutations")
var_mono  <- load_variants(SUPP_STRUCTURE, "pointmutations")

if (!is.null(surf_olig)) {
  message("  polyQ panels found - ",
          paste(levels(surf_olig$polyQ), collapse = ", "))
  ## "grid": polyP on rows, polyQ length on columns, as in the originals.
  PANELS5$fig5d <- surface_panel(surf_olig, "grid",
                                 title = STRUCTURE_LABELS[[MAIN_STRUCTURE]])
}
if (!is.null(surf_mono)) {
  PANELS5$supp5e <- surface_panel(surf_mono, "grid",
                                  title = STRUCTURE_LABELS[[SUPP_STRUCTURE]])
}

## A check version with the variants drawn on top. Not for publication: it is
## there to show how much data sits behind each region of the surface before
## anything about it goes into the text.
if (!is.null(PANELS5$fig5d) && !is.null(var_olig)) {
  PANELS5$fig5d_check <- PANELS5$fig5d +
    geom_point(data = var_olig, aes(ddg, agg), inherit.aes = FALSE,
               size = 0.2, colour = "black", alpha = 0.5)
}

## The correlations themselves go to the supplement, f and g.
if (!is.null(reg_olig)) {
  PANELS5$supp5f <- regression_panel(
    reg_olig, title = STRUCTURE_LABELS[[MAIN_STRUCTURE]])
}
if (!is.null(reg_mono)) {
  PANELS5$supp5g <- regression_panel(
    reg_mono, title = STRUCTURE_LABELS[[SUPP_STRUCTURE]])
}

## ======================================= 3. r within AGGRESCAN class, h-i ==
## The point of splitting it this way: if the ddG correlation were an artefact
## of aggregation propensity tracking ddG, it would not survive within a class.

if (!is.null(var_olig)) {
  message("stratifying the ", MAIN_STRUCTURE, " variants by AGGRESCAN class")
  strat_olig <- stratified_r(var_olig, AAP_BREAKS_POINT)
  PANELS5$supp5h <- stratified_panel(
    strat_olig, title = STRUCTURE_LABELS[[MAIN_STRUCTURE]])
  if (!is.null(strat_olig)) {
    write_csv(strat_olig, file.path(FIG_DIR, "Supp_5H_stratified_r.csv"))
  }
}
if (!is.null(var_mono)) {
  message("stratifying the ", SUPP_STRUCTURE, " variants by AGGRESCAN class")
  strat_mono <- stratified_r(var_mono, AAP_BREAKS_POINT)
  PANELS5$supp5i <- stratified_panel(
    strat_mono, title = STRUCTURE_LABELS[[SUPP_STRUCTURE]])
  if (!is.null(strat_mono)) {
    write_csv(strat_mono, file.path(FIG_DIR, "Supp_5I_stratified_r.csv"))
  }
}

## ============================================== 4. save every panel, sized ==
## Every size lives in this table; widths are fractions of the Nature column
## widths, heights in mm. A panel saved at the width it will occupy on the
## page is never rescaled afterwards, which is the only way the type sizes end
## up matching across panels.

LAYOUT5 <- tribble(
  ~panel,          ~file,                               ~width,     ~height,
  "fig5a",         "Figure_5A_MD_helicity",             W2 * 0.42,  48,
  "fig5b",         "Figure_5B_variant_growth",          W2 * 0.37,  48,
  "fig5c",         "Figure_5C_6N8C_structure",          W2 * 0.21,  48,
  "fig5d",         "Figure_5D_surfaces_oligomer",       W2,         62,
  "fig5d_check",   "Figure_5D_surfaces_with_variants",  W2,         62,
  "supp5a",        "Supp_5A_25Q11P_helicity_growth",    W2 * 0.25,  45,
  "supp5b",        "Supp_5B_25QdP_helicity_growth",     W2 * 0.25,  45,
  "supp5c",        "Supp_5C_45Q11P_helicity_growth",    W2 * 0.25,  45,
  "supp5d",        "Supp_5D_45QdP_helicity_growth",     W2 * 0.25,  45,
  "supp5e",        "Supp_5E_surfaces_monomer",          W2,         62,
  "supp5f",        "Supp_5F_regression_oligomer",       W2 * 0.5,   52,
  "supp5g",        "Supp_5G_regression_monomer",        W2 * 0.5,   52,
  "supp5h",        "Supp_5H_stratified_oligomer",       W2 * 0.5,   48,
  "supp5i",        "Supp_5I_stratified_monomer",        W2 * 0.5,   48
)

walk(seq_len(nrow(LAYOUT5)), function(i) {
  row <- LAYOUT5[i, ]
  if (is.null(PANELS5[[row$panel]])) {
    message("skipped (not built): ", row$panel)
    return(invisible(NULL))
  }
  save_fig(PANELS5[[row$panel]], row$file, row$width, row$height)
})

## ======================================= 5. assemble the composite figures ==
## Assembled in R rather than by placing PNGs by hand: patchwork gives the
## panels a shared coordinate system, so the plot areas align and each panel
## keeps the type size it was drawn with. Panel letters are added here at 8 pt
## bold; drop plot_annotation() if you would rather letter them in Inkscape.

if (requireNamespace("patchwork", quietly = TRUE)) {
  library(patchwork)

  ## Figure 5: the three helicity / growth panels on one row, the surfaces
  ## across the full width below them.
  ## One flat layout, not a row nested inside the figure: patchwork letters a
  ## nested patchwork as a single element, so a nested row would take one
  ## letter for all three panels in it. The design string gives each panel its
  ## own columns and keeps every panel's letter.
  ##
  ## Twelve columns. The helicity profile carries 32 residue labels and needs
  ## the width; the structure is a square image and would waste a third of the
  ## page.
  design5 <- "
    AAAAABBBBCCC
    DDDDDDDDDDDD
  "

  fig5 <- wrap_plots(
    slot(PANELS5$fig5a, "5a MD helicity"),
    slot(PANELS5$fig5b, "5b variant growth"),
    slot(PANELS5$fig5c, "5c 6N8C"),
    slot(PANELS5$fig5d, "5d ddG / AGGRESCAN surfaces"),
    design = design5,
    heights = c(1, 1.35)) +
    plot_annotation(tag_levels = "a") &
    theme(plot.tag = element_text(size = PANEL_PT, face = "bold"))

  save_fig(fig5, "Figure_5_composite", width = W2, height = 120)

  ## Supplementary 5: the four scatters, then the monomer control, then r
  ## against polyQ length and r within each AGGRESCAN class.
  supp5 <- (slot(PANELS5$supp5a) | slot(PANELS5$supp5b) |
              slot(PANELS5$supp5c) | slot(PANELS5$supp5d)) /
           slot(PANELS5$supp5e, "monomer surfaces") /
           (slot(PANELS5$supp5f, "r vs polyQ, oligomer") |
              slot(PANELS5$supp5g, "r vs polyQ, monomer")) /
           (slot(PANELS5$supp5h, "r by class, oligomer") |
              slot(PANELS5$supp5i, "r by class, monomer"))

  supp5 <- supp5 +
    plot_layout(heights = c(1, 1.4, 1.15, 1)) +
    plot_annotation(tag_levels = "a") &
    theme(plot.tag = element_text(size = PANEL_PT, face = "bold"))

  save_fig(supp5, "Supp_Figure_5_composite", width = W2, height = 210)

} else {
  message("patchwork not installed - composite figures skipped. ",
          "install.packages(\"patchwork\") to build them.")
}

message("\nDone. Panels in ", normalizePath(FIG_DIR), "/")

## type_spec() was added to 00_setup.R later than the first scripts; guard the
## call so an older copy of the setup file does not stop the run.
if (exists("type_spec", mode = "function")) type_spec()

