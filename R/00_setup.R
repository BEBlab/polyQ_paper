# =============================================================================
# 00_setup.R - paths, theme, palettes and saving, for every Figure 6 panel
#
# Sourced by figure6_all.R. Nothing here loads data or draws anything.
#
# Nature's final-artwork specification:
#   widths         89 mm (1 col), 120-136 mm (1.5 col), 183 mm (2 col)
#   max height     170 mm for the figure (247 mm is the full page)
#   text           5 pt minimum, 7 pt maximum, sans-serif
#   panel letters  8 pt bold, lowercase
#   line weights   0.25 to 1 pt at final size
#
# The rule that makes panels match: save each one at the width it will occupy
# on the page, and never rescale it afterwards. Rescaling changes the point
# size of every label in that panel and nothing else, which is exactly how
# panels drift out of step with each other.
# =============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(grid)
})

## ------------------------------------------------------------------ paths --

## Every path in these scripts is relative, so the whole folder can be cloned
## from GitHub and run anywhere: nothing refers to a machine, a user name or a
## drive. DATA_DIR is found rather than hard-coded - the repository root is
## wherever data_required/ is, searched from the working directory upwards,
## which means the scripts run whether you open the folder itself or a parent
## of it. Set options(polyq.data_dir = "...") before sourcing to point
## somewhere else (data kept outside the repository, a reviewer's own copy);
## never edit an absolute path into these files.
find_data_dir <- function(name = "data_required", up = 3) {
  opt <- getOption("polyq.data_dir")
  if (!is.null(opt)) {
    if (!dir.exists(opt))
      stop("options(polyq.data_dir) points at a folder that does not exist: ",
           opt)
    return(opt)
  }
  here <- "."
  for (i in seq_len(up + 1)) {
    cand <- file.path(here, name)
    if (dir.exists(cand)) return(normalizePath(cand, winslash = "/",
                                               mustWork = FALSE))
    here <- file.path(here, "..")
  }
  ## Not found: return the relative name anyway, so the loaders report a
  ## readable "not found at data_required/..." rather than failing here. Some
  ## panels do not need it at all.
  message("data_required/ not found from ", normalizePath(".", winslash = "/"),
          " - set the working directory to the folder that contains it, or ",
          "options(polyq.data_dir = \"path/to/data_required\").")
  name
}

DATA_DIR <- find_data_dir()   # inputs
## Default output folder. Every figure script overrides it right after
## sourcing this file ("Figure_4", "Figures_2_and_3", ...), so the folder is
## created by save_fig() when something is actually written to it rather than
## here - sourcing this file no longer leaves an empty figures/ behind.
## Default output folder, next to data_required/ rather than relative to the
## working directory. Every figure script overrides it with its own folder
## under output/; the default matters only if one forgets to, and an absolute
## default means that mistake still writes to the repository rather than to
## wherever R happens to be sitting after the last script ran.
FIG_DIR  <- if (DATA_DIR == "data_required") "output" else
              file.path(dirname(DATA_DIR), "output")

## ------------------------------------------------------------------ sizes --

BASE_PT  <- 6     # tick labels, facet strips, general text
TITLE_PT <- 7     # axis titles (Nature's maximum)
SMALL_PT <- 5     # legends, in-panel annotations (Nature's minimum)
PANEL_PT <- 8     # panel letters

LINE_PT  <- 0.5   # axes, ticks, borders, outlines
DATA_PT  <- 0.75  # data lines
POINT_MM <- 0.6   # data points

## Nature column widths, in mm
W1   <- 89
W1_5 <- 120
W2   <- 183
HMAX <- 170

## ggplot measures linewidth and geom_text size in mm, not points. Anything
## written as `size = 5` inside a geom is 5 mm, which prints at 14 pt. Always
## go through these.
pt_line <- function(pt) pt / .pt
pt_text <- function(pt) pt / .pt

## Sizes for the annotation layers that bring their own defaults. ggpubr's
## stat_compare_means and ggrepel's labels ignore the theme entirely, so they
## are the usual reason one panel ends up with bigger text than its neighbour.
STAT_SIZE  <- pt_text(SMALL_PT)
LABEL_SIZE <- pt_text(SMALL_PT)

BASE_FAMILY <- "Arial"
if (!BASE_FAMILY %in% names(grDevices::postscriptFonts())) BASE_FAMILY <- ""

## ------------------------------------------------------------------ theme --

theme_nature <- function(base_size = BASE_PT, base_family = BASE_FAMILY,
                         grid = FALSE, border = FALSE) {

  th <- theme_classic(base_size = base_size, base_family = base_family) +
    theme(
      text              = element_text(family = base_family, colour = "black",
                                       size = base_size),
      axis.text         = element_text(size = base_size, colour = "black"),
      axis.text.x       = element_text(size = base_size, colour = "black",
                                       margin = margin(t = 1)),
      axis.text.y       = element_text(size = base_size, colour = "black",
                                       margin = margin(r = 1)),
      axis.title        = element_text(size = TITLE_PT, colour = "black",
                                       face = "plain"),
      axis.title.x      = element_text(margin = margin(t = 2)),
      axis.title.y      = element_text(margin = margin(r = 2)),

      axis.line         = element_line(linewidth = pt_line(LINE_PT),
                                       colour = "black"),
      axis.ticks        = element_line(linewidth = pt_line(LINE_PT),
                                       colour = "black"),
      axis.ticks.length = unit(1.2, "mm"),

      strip.text        = element_text(size = base_size, colour = "black",
                                       margin = margin(b = 1.5, t = 1.5)),
      strip.background  = element_blank(),
      panel.spacing     = unit(2, "mm"),

      legend.text        = element_text(size = SMALL_PT, colour = "black"),
      legend.title       = element_text(size = base_size, colour = "black"),
      legend.key.size    = unit(3, "mm"),
      legend.key         = element_blank(),
      legend.background  = element_blank(),
      legend.margin      = margin(0, 0, 0, 0),
      legend.box.spacing = unit(1.5, "mm"),

      plot.title        = element_text(size = base_size, hjust = 0,
                                       face = "plain"),
      plot.subtitle     = element_text(size = SMALL_PT, hjust = 0),
      plot.tag          = element_text(size = PANEL_PT, face = "bold"),
      plot.tag.position = c(0, 1),
      plot.margin       = margin(1, 1, 1, 1, "mm"),
      plot.background   = element_blank(),
      panel.background  = element_blank()
    )

  if (grid) {
    th <- th + theme(
      panel.grid.major = element_line(linewidth = pt_line(0.25),
                                      colour = "grey90"),
      panel.grid.minor = element_blank())
  }
  if (border) {
    th <- th + theme(
      panel.border = element_rect(fill = NA, colour = "black",
                                  linewidth = pt_line(LINE_PT)),
      axis.line = element_blank())
  }
  th
}

theme_set(theme_nature())

## Geom defaults, so individual layers do not each need their own size.
update_geom_defaults("line",     list(linewidth = pt_line(DATA_PT)))
update_geom_defaults("smooth",   list(linewidth = pt_line(DATA_PT)))
update_geom_defaults("segment",  list(linewidth = pt_line(LINE_PT)))
update_geom_defaults("hline",    list(linewidth = pt_line(LINE_PT)))
update_geom_defaults("vline",    list(linewidth = pt_line(LINE_PT)))
update_geom_defaults("errorbar", list(linewidth = pt_line(LINE_PT)))
update_geom_defaults("boxplot",  list(linewidth = pt_line(LINE_PT)))
update_geom_defaults("violin",   list(linewidth = pt_line(LINE_PT)))
update_geom_defaults("bar",      list(linewidth = pt_line(LINE_PT)))
update_geom_defaults("col",      list(linewidth = pt_line(LINE_PT)))
update_geom_defaults("tile",     list(linewidth = pt_line(LINE_PT)))
update_geom_defaults("point",    list(size = POINT_MM))
update_geom_defaults("text",     list(size = pt_text(SMALL_PT),
                                      family = BASE_FAMILY))
update_geom_defaults("label",    list(size = pt_text(SMALL_PT),
                                      family = BASE_FAMILY))

## `legend.position = c(x, y)` is deprecated from ggplot2 3.5. This works in
## both, so panels do not emit warnings on one machine and not another.
legend_inside <- function(x, y, justification = c(x, y)) {
  if (utils::packageVersion("ggplot2") >= "3.5.0") {
    theme(legend.position = "inside",
          legend.position.inside = c(x, y),
          legend.justification = justification)
  } else {
    theme(legend.position = c(x, y),
          legend.justification = justification)
  }
}

## --------------------------------------------------------------- palettes --
## One definition per category, used by every panel, so the same thing is the
## same colour throughout the figure.

## The polyP background, as the paper writes it. The datasets store
## "nopolyP"; every figure must print the same thing, so the mapping lives
## here rather than being retyped in each script.
POLYP_LEVELS <- c("polyP", "nopolyP")
POLYP_LABELS <- c(polyP = "polyP", nopolyP = "\u0394P")

#' Relabel a polyP_status column for printing.
polyp_factor <- function(x) {
  factor(as.character(x), levels = POLYP_LEVELS,
         labels = unname(POLYP_LABELS[POLYP_LEVELS]))
}

CLASS_COLS <- c(Gain = "#2166AC", Loss = "#B2182B", Neutral = "grey70")
CLASS_ORDER <- c("Gain", "Loss", "Neutral")

AA_CLASS_COLS <- c(Hydrophobic = "#2166AC", Polar = "#4DAF4A",
                   Charged = "#B2182B", Glycine = "#E69F00",
                   Proline = "#984EA3")

PROPERTY_COLS <- c(Helicity = "grey60", Hydrophobicity = "black")

## Diverging fill for nucleation: negative in red, zero grey, positive blue.
nucleation_fill <- function(limits = c(-2.0, 1.5), name = "Nucleation\nscore") {
  lo <- limits[1]; hi <- limits[2]
  cols <- c(
    colorRampPalette(c("brown3", "grey95"))(round((-lo / (hi - lo)) * 100)),
    "grey95",
    colorRampPalette(c("grey95", "darkblue"))(round((hi / (hi - lo)) * 100))
  )
  scale_fill_gradientn(colours = cols, limits = limits,
                       oob = scales::squish, na.value = "white", name = name)
}

## ------------------------------------------------------------------- save --

#' Save a panel at its final printed size.
#'
#' @param plot    ggplot or patchwork object
#' @param name    file name without extension; written into FIG_DIR
#' @param width   width in mm: W1, W1_5, W2, or a fraction of them
#' @param height  height in mm
#' @param formats "png" (default), "pdf", or both
#' Output formats, for every figure script at once.
#'
#' Nature does not accept PNG, JPEG or TIFF as final artwork: line art and
#' text must arrive as editable vector (PDF, EPS or AI), and only
#' photographic images may be raster, at 300 dpi or more. PNG is fine while
#' you are looking at the figures, so it is the default; set
#'
#'     SAVE_FORMATS <- c("pdf")        # or c("png", "pdf")
#'
#' after sourcing this file, and every panel and composite is written as
#' vector PDF with the text left live and editable.
## Guarded, so a value set before sourcing - in run_all.R, or by hand at the
## console - is kept rather than reset back to PNG by each figure script.
if (!exists("SAVE_FORMATS", inherits = TRUE)) SAVE_FORMATS <- c("png")

save_fig <- function(plot, name, width, height,
                     formats = SAVE_FORMATS, dpi = 600) {

  if (height > HMAX) {
    warning("height ", height, " mm exceeds Nature's 170 mm limit")
  }
  ## A relative FIG_DIR follows the working directory, which is how output
  ## from one figure ends up in another figure's folder when scripts are run
  ## one after another in the same session.
  if (!grepl("^(/|[A-Za-z]:)", FIG_DIR)) {
    warning("FIG_DIR is a relative path (", FIG_DIR, "); output will land ",
            "under ", normalizePath(".", winslash = "/"), call. = FALSE)
  }
  dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)
  path <- file.path(FIG_DIR, name)

  if ("png" %in% formats) {
    ggsave(paste0(path, ".png"), plot, width = width, height = height,
           units = "mm", dpi = dpi, bg = "white")
  }
  if ("pdf" %in% formats) {
    ggsave(paste0(path, ".pdf"), plot, width = width, height = height,
           units = "mm", device = cairo_pdf, bg = "white")
  }
  message("saved: ", path, "  (", round(width), " x ", round(height), " mm)")
  invisible(plot)
}

## For the final submission, switch everything to vector in one line:
##     formals(save_fig)$formats <- c("png", "pdf")

message("setup loaded - text ", SMALL_PT, "-", TITLE_PT,
        " pt, widths ", W1, "/", W1_5, "/", W2, " mm, output in ", FIG_DIR, "/")

## ------------------------------------------------- typography for Inkscape --

#' Print the exact type specification, for adding panel letters by hand.
#'
#' Inkscape works in px by default. Switch the text tool's units to pt, or
#' set the document units to mm, before typing the letters: a letter typed in
#' px will not be the size it claims to be.
## ---------------------------------------------------- figure helpers ------

## image_panel(): places artwork made outside R (a schematic, a structure
## render) into a patchwork layout, so it is sized by the same table as every
## other panel instead of being dropped in by hand afterwards. SVG is
## preferred and rendered at 600 dpi at placement time, so nothing is upscaled.
#' @param fill FALSE (the default) draws the image at its own aspect ratio,
#'   centred, which leaves white margins when the slot is a different shape.
#'   TRUE makes it fill the slot edge to edge. Use TRUE only when the slot's
#'   aspect ratio matches the image, otherwise the artwork is stretched: for
#'   a 180 x 101 mm schematic placed at 183 mm wide, the row must be
#'   183 x 101 / 180 = 102.7 mm tall.
image_panel <- function(path, label, fill = FALSE) {
  if (!file.exists(path)) {
    message("panel ", label, ": image not found at ", path, " - skipped.")
    return(NULL)
  }
  ext <- tolower(tools::file_ext(path))
  img <- tryCatch({
    if (ext == "svg") {
      ## rendered at 600 dpi at placement time, so nothing is upscaled later
      if (requireNamespace("rsvg", quietly = TRUE)) {
        rsvg::rsvg(path, width = 2400)
      } else if (requireNamespace("magick", quietly = TRUE)) {
        as.raster(magick::image_read_svg(path, width = 2400))
      } else {
        stop("install.packages(\"rsvg\") to place an SVG")
      }
    } else if (ext == "png") {
      if (!requireNamespace("png", quietly = TRUE))
        stop("install.packages(\"png\")")
      png::readPNG(path)
    } else if (ext %in% c("jpg", "jpeg")) {
      if (!requireNamespace("jpeg", quietly = TRUE))
        stop("install.packages(\"jpeg\")")
      jpeg::readJPEG(path)
    } else if (ext %in% c("tif", "tiff", "pdf")) {
      if (!requireNamespace("magick", quietly = TRUE))
        stop("install.packages(\"magick\") to read ", ext, " files")
      as.raster(magick::image_read(path, density = 600))
    } else {
      stop("unsupported image type: ", ext)
    }
  }, error = function(e) {
    message("panel ", label, ": ", conditionMessage(e), " - skipped.")
    NULL
  })
  if (is.null(img)) return(NULL)

  if (!requireNamespace("patchwork", quietly = TRUE)) {
    message("panel ", label, ": patchwork needed to place an image - skipped.")
    return(NULL)
  }
  ## Full path and timestamp: the SVG and the PNG share a basename, so the
  ## name alone does not tell you which file - or which version - was placed.
  message("panel ", label, ": placed ", normalizePath(path), "  (modified ",
          format(file.mtime(path), "%Y-%m-%d %H:%M"), ")")
  grob <- if (fill) {
    grid::rasterGrob(img, interpolate = TRUE,
                     width = grid::unit(1, "npc"),
                     height = grid::unit(1, "npc"))
  } else {
    grid::rasterGrob(img, interpolate = TRUE)
  }
  patchwork::wrap_elements(full = grob)
}


## slot(): a missing panel becomes a labelled dashed placeholder rather than
## plot_spacer(), for two reasons: the slot keeps its height, so the layout you
## are looking at is the final one, and it still takes a panel letter, so the
## lettering does not shift when the real panel arrives.
slot <- function(p, note = "to be added") {
  if (!is.null(p)) return(p)
  ggplot() +
    annotate("text", x = 0, y = 0, label = note,
             size = pt_text(SMALL_PT), colour = "grey55") +
    theme_void() +
    theme(panel.border = element_rect(fill = NA, colour = "grey75",
                                      linetype = "dashed",
                                      linewidth = pt_line(0.25)),
          plot.tag = element_text(size = PANEL_PT, face = "bold"))
}

type_spec <- function() {
  cat("\n--- type specification -------------------------------------------\n")
  cat("font family     ", if (nzchar(BASE_FAMILY)) BASE_FAMILY else
                            "(system sans-serif)", "\n")
  cat("panel letters   ", PANEL_PT, "pt, bold, lowercase (a, b, c ...)\n")
  cat("axis titles     ", TITLE_PT, "pt, regular\n")
  cat("tick labels     ", BASE_PT, "pt, regular\n")
  cat("legends, stats  ", SMALL_PT, "pt, regular\n")
  cat("line weights    ", LINE_PT, "pt (axes), ", DATA_PT, "pt (data)\n",
      sep = "")
  cat("colour          black (#000000)\n")
  cat("------------------------------------------------------------------\n")
  cat("In Inkscape: set the text tool to pt, not px, before typing letters.\n")
  cat("Nature asks for 8 pt bold lowercase panel letters, 5-7 pt elsewhere.\n\n")
  invisible(NULL)
}

#' Write a reference sheet of panel letters at the right size, to copy from.
#'
#' Open it in Inkscape alongside the figure and copy the letters you need:
#' copying guarantees the size and weight rather than retyping them.
panel_letter_sheet <- function(letters_to_use = letters[1:12],
                               file = "panel_letters_reference") {
  d <- data.frame(x = seq_along(letters_to_use), y = 1,
                  lab = letters_to_use)
  p <- ggplot(d, aes(x, y, label = lab)) +
    geom_text(size = pt_text(PANEL_PT), fontface = "bold",
              family = BASE_FAMILY, colour = "black") +
    coord_cartesian(xlim = c(0.5, length(letters_to_use) + 0.5)) +
    theme_void()
  ggsave(file.path(FIG_DIR, paste0(file, ".pdf")), p,
         width = 4 * length(letters_to_use), height = 10, units = "mm",
         device = cairo_pdf, bg = "white")
  message("letter sheet: ", file.path(FIG_DIR, paste0(file, ".pdf")),
          "  (", PANEL_PT, " pt bold)")
  invisible(p)
}
