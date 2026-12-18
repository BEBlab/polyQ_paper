# Figure 6 and Supplementary Figure 6

## Files

```
00_setup.R        theme, palettes, sizes, save_fig()
figure6_all.R     data loading + every panel + saving + composite assembly
data_required/    inputs (not included here)
figures/          outputs, created on first run
```

Run from the directory that contains both scripts and `data_required/`:

```r
source("figure6_all.R")
```

Individual panels stay in memory afterwards:

```r
PANELS$fig6b
names(PANELS)
```

## What was wrong before, and what fixes it

**Three different font sizes in one figure.** Each script set its own
`base_size` and its own `element_text(size = ...)`, ranging from 12 to 30 pt,
and each saved at a different width (6 to 14 inches). Placing those panels in
one figure means scaling each by a different factor, so a 30 pt label in a
panel scaled to 51% prints at 15 pt while a 28 pt label scaled to 90% prints
at 25 pt. Identical settings in the code, different sizes on the page.

Now every panel takes its type from `theme_nature()` and is saved at the width
it will occupy, in mm. Nothing is rescaled afterwards.

**The annotation layers were the worst offenders.** `stat_compare_means()` from
ggpubr and `geom_text_repel()` from ggrepel ignore the theme and use their own
defaults, around 11 pt. Every call now passes `size = STAT_SIZE` or
`LABEL_SIZE`. Note that `size` in a geom is measured in millimetres, not
points: `size = 5` prints at 14 pt. `pt_text()` converts.

**Alignment.** Panels placed by hand never quite line up, because each PNG
carries its own margins and axis-label widths. Section 5 assembles the figure
with patchwork instead, which gives the panels a shared coordinate system and
aligns their plot areas. Panel letters are added there at 8 pt bold rather than
inside each panel.

If you prefer to assemble in Illustrator, delete section 5 and place the
individual PNGs, but do not resize them once placed.

## Changing sizes

All of them are in the `LAYOUT` table in section 4:

```r
"fig6b", "Figure_6B_AA_class_distribution", W2 * 2/3, 45,
```

`W1` = 89 mm, `W1_5` = 120 mm, `W2` = 183 mm. Height in mm. The whole figure
must stay under 170 mm tall, including its legend.

## For submission

PNG at 600 dpi is written by default, which is fine for the initial
submission. Nature wants vector artwork for the final version:

```r
formals(save_fig)$formats <- c("png", "pdf")
```

Put that line after `source("00_setup.R")` and rerun.

## Panels made outside R

**6A, the BioRender schematic.** Put it in `data_required/` as
`Figure_6A_library_design.png` and it is placed as an image. PNG, JPEG, TIFF
and PDF all work; TIFF and PDF need the `magick` package. Export it at the
width it will occupy on the page and at 600 dpi or better: a placed image
cannot be enlarged afterwards without losing quality, and it is the only
raster element in the figure.

**6C, the ddG / AGGRESCAN surfaces.** Not built yet. The composite leaves a
labelled, dashed placeholder of the right height in its slot, so the layout
you are looking at is already the final one and the panel letters will not
shift when it arrives.

When the collaborator sends the variant table, drop
`Htt_polyQ_complete_dataset_with_foldx_and_aggrescan_last4.csv` into
`data_required/`, set `BUILD_6C <- TRUE` in section 2, and rerun. The script
refits the surfaces itself (needs `mgcv` and `sp`), so the panel comes out with
the same 6 pt type as the rest.

Worth asking him for, alongside the table: the value of `k` he used, the
masking rule, and the exact colour limits. The defaults in the script are
k = 12, masking outside the convex hull and where the standard error exceeds
twice its median, and limits of −2.0 to 1.5. If his settings differ, the
rebuilt panel will resemble his figure without matching it.

Any panel whose input is missing is skipped with a message, so the rest of the
figure still builds.

## Things to check in the output

- `Supp_6C` and `Supp_6D` have one facet per polyQ length. At 120 mm wide the
  facet strips may crowd; if so, reduce the number of lengths shown rather than
  enlarging the panel.
- Panel 6H is the pair of sequence logos. It needs `ggseqlogo`, and is skipped
  with a message if that package is not installed. The two logos are joined
  with patchwork, which aligns their plot areas; `ggarrange` does not.
- Once 6C is built, `Figure_6C_surfaces_with_variants` is a check version with
  the real variants drawn on the surfaces. Use it to see how much data sits
  behind each region before describing it in the text; it is not for
  publication.
- The composite heights in section 5 (170 mm and 220 mm) are starting guesses.
  The supplementary one exceeds 170 mm and will warn; split it across two
  figures or reduce the panel heights.
