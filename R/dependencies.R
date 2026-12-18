# =============================================================================
# dependencies.R - report what is installed, and what each missing package
# costs you. Nothing is installed automatically: installing packages into
# someone else's library without asking is not something a script should do.
# =============================================================================

REQUIRED <- c("ggplot2", "dplyr", "tidyr", "purrr", "tibble", "stringr",
              "readr", "forcats", "patchwork", "readxl")

OPTIONAL <- c(
  ggsignif  = "significance brackets in Figure 5b",
  ggpubr    = "significance brackets in Figures 2, 3, 6",
  ggrepel   = "non-overlapping point labels",
  sandwich  = "HC3 heteroscedasticity-consistent standard errors",
  lmtest    = "HC3 heteroscedasticity-consistent standard errors",
  rsvg      = "placing SVG artwork at full resolution",
  magick    = "fallback for SVG, TIFF and PDF artwork",
  png       = "placing PNG artwork",
  jpeg      = "placing JPEG artwork",
  ggseqlogo = "sequence logos in Figure 6"
)

has <- function(p) requireNamespace(p, quietly = TRUE)

missing_required <- REQUIRED[!vapply(REQUIRED, has, logical(1))]
if (length(missing_required)) {
  stop("Missing required packages:\n  ",
       paste(missing_required, collapse = ", "),
       "\n\ninstall.packages(c(",
       paste0('"', missing_required, '"', collapse = ", "), "))")
}

missing_optional <- names(OPTIONAL)[!vapply(names(OPTIONAL), has, logical(1))]
if (length(missing_optional)) {
  message("Optional packages not installed; those panels fall back to a ",
          "simpler form:")
  for (p in missing_optional) message("  ", p, " - ", OPTIONAL[[p]])
  message("install.packages(c(",
          paste0('"', missing_optional, '"', collapse = ", "), "))")
}

invisible(TRUE)
