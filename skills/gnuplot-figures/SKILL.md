---
name: gnuplot-figures
description: Make publication-quality figures with Gnuplot and LaTeX (epslatex), including 2D simulation fields drawn as pixel-exact bitmaps (bitmap_field from utils-gp) behind vector axes, contours and labels. Covers multi-panel layout, aligned color bars, keys, axis labels, tight margins and the mistakes that make a figure look right but be wrong. Use when making, changing or checking any Gnuplot figure for a paper, thesis, talk or report.
---

# Publication figures with Gnuplot and utils-gp

Gnuplot's `epslatex` terminal draws the lines and lets LaTeX set the text, so
the fonts match the document. Fields are drawn separately with `bitmap_field`,
one block of pixels per grid value and no smoothing, and placed exactly behind
the axes. Lines and text stay as vectors.

`example/` is a complete figure: three field panels with contours, a color bar
and two line plots. **Start by copying it.** `make` builds `preview.pdf` in
about a second; `make bbox` measures the margins.

The tools are in the utils-gp repository (https://github.com/chr1shr/utils-gp);
its README covers building them. The example expects it in `~/misc/utils-gp`;
otherwise use `make utils=<path>`. `gnuplot`, `pdflatex` and `pdftoppm` are
also needed.

## How a figure is built

1. A data script writes the curves, and the crop and axis range for the fields.
2. `bin/bitmap_field` makes a PNG of each field, and `bin/colorbar` the bar.
   `bin/make_contour` traces contours, which Gnuplot draws as lines on top.
3. The Gnuplot script draws the axes, contours, curves and labels. After each
   plot that needs a bitmap it sets `IMG='name'; @gpfig` (or `@gpfig_stretch`
   for a color bar), which records where that plot is.
4. `figures/gpfig.py fig.gnuplot` runs Gnuplot and puts the bitmaps in place.
   A figure with no bitmaps is built with plain `gnuplot` instead.
5. The document uses `\input{fig}`, with `graphicx`, `color` and `siunitx`
   loaded. If figures are in `figs/`, add `\graphicspath{{figs/}}`.

Drive it all from one Makefile, so every figure can be rebuilt from its data.

## Layout

Set every margin to zero. `set origin` and `set size` then give the plotting
window itself, so windows can be lined up exactly. Work in inches:

- Canvas `W`×`H`, with `W` equal to the document's text width.
- Grid corner `ax,ay`, window `wx,wy`, gaps `sx,sy`. Set the column `N` and
  row `M`, counted from the lower left, and call `@panel`. For anything off
  the grid, set `px,py,pw,ph` and call `@panel_at`.
- Label the y axis only on the first column and the x axis only on the bottom
  row, when the panels share axes.
- Line up different parts of the figure too: rows start at the same left edge
  and end at the same right edge, normally that of the color bar. Calculate
  widths from the layout variables; don't type them in.
- Leave enough room between columns that the last tic label of one panel stays
  clear of the first label of the next. If it's tight, drop a label, widen the
  gap, or change the range or the tics.

**Margins come last.** `gpbbox.py` measures the empty space at each edge and
says how to change `W`, `H`, `ax` and `ay`. Keep a pad of 0.01 in: a border
line is centered on the edge of its window, so trimming closer makes the outer
lines look thinner. Gnuplot rounds the canvas to whole points (0.014 in), so
the empty space can't always match the pad exactly. If the width must stay at
the text width, adjust the panel width instead of `W`.

## Color bars

- Same height as the panels it belongs to, just right of the last one.
- Tic labels on the right (`y2tics`, with `mirror`), and the name of the
  quantity **below** the bar. Above, it would be the highest thing in the
  figure and add to the height for one character.
- Evenly spaced tics for a linear scale; 1, 2, 4, 8 and so on for a
  logarithmic one. The ends of the bar don't need labels.
- The bar's `yrange` must be the range given to `bitmap_field`. With `-l` or
  `-g` that range is in transformed units, so put the tics at the transformed
  positions and label them with the original values.
- Fields with different scales need separate bars.

## Palettes

- One palette and one range for each kind of field, defined once in the
  Makefile and the same in every figure. `bin/gpp_info list` shows them all.
- If contours or other black lines go on top, choose a palette of light or
  pastel shades, on which black stands out: `pas` is the clearest, and `hea` and
  `paw` also work. Avoid black and dark blues, and don't make the lines so thin
  that they get lost.
- For a field with zero as its natural middle, a palette that is white in the
  center, such as `rwb`, with a symmetric range shows the sign best. Its ends
  are dark, so thin black contours are hard to see on it.
- For a positive field with sharp peaks, try `-l` (logarithm) or `-g 0.5`
  (square root), or cap the range. Say in the caption if values are cut off.

## Text, keys and curves

- `set term epslatex color dashed 8 ... header '\footnotesize'`.
- Capitalize the first word of an axis label and put units in parentheses:
  `Cable length (mm)`.
- Write the unit in **every** key entry and label, with siunitx:
  `\SI{400}{\pascal}`, not `400` with the unit left to the reader.
- `set format x "$%h$"` puts tic labels in math mode, so minus signs are right.
- Keep axis labels clear of the tic labels. The y label needs most care: how
  far the tic labels reach depends on their length (`-1.5` against `3`).
- Put the key where there are no data: `set key at graph 0.97,0.95 right top
  samplen 1.4 spacing 1.2` is a good start. If nothing is free, extend the
  axis range to make room. The same goes for panel letters.
- On a field, make the panel label readable: white text on a dark field, or
  `\colorbox{white}{...}` on a mixed one. Put it in the same corner of every
  panel, where it doesn't cover anything important.
- Set the point size for each figure; it depends on how dense the points are.
- Keep line colors in a shared style file, so a quantity has the same color
  everywhere.

## Mistakes that are easy to miss

- **Crop and axis range disagree.** For `n` cells on `[a,b]`, `h=(b-a)/n`,
  `-c I J ...` keeps cells `I` to `J-1`, which cover `[a+I*h, a+J*h]`. The axis
  range must be exactly that. Have one script write both from the grid in the
  file, as `example/mkdata.py` does. `gpfig.py` warns if the shape is wrong,
  but can't tell if the position is.
- **Values at nodes instead of cell centers.** The pixels then reach half a
  cell beyond the first and last node. Use that range, or `-s` with an even
  `-u`, which halves the blocks at the edges.
- **An empty crop.** Reading the crop with make's `-include` gives nothing,
  silently, if the file doesn't exist yet, and the whole domain is drawn in
  axes meant for part of it. Read it inside the recipe.
- **Another file with the figure's name.** Gnuplot refers to `fig.eps` as just
  `fig`, and `pdflatex` prefers `fig.png` or `fig.pdf` if there is one. An old
  image is then drawn over the whole figure. `gpfig.py` prevents this by adding
  the `.eps`, but a figure built with plain `gnuplot` needs a name nothing else
  has.
- **Settings that carry over.** Labels, arrows, keys, log scales, tics and
  formats last until unset, so a color bar's `set format y2` can change a
  later panel. Unset them after each panel.
- **Label offsets.** Positive offsets go right and up, so for a left or bottom
  axis they move the label **toward** the tic labels.

## Before calling it finished

1. Render it (`pdftoppm -r 200 -png preview.pdf p`) and look at it. Check for
   overlapping text, a key or letter on top of data, and uneven alignment.
2. Render one corner of a field panel at about 2400 dpi. There should be no
   white strip between the bitmap and the axes.
3. Run `gpbbox.py`: the canvas should be tight.
4. Check that each bar's range matches its bitmaps, and that every value in the
   caption matches the data.

Bitmaps don't need more than about 600 to 1200 pixels per inch. If a field has
many more cells than that, downsample it by an integer factor that divides the
(cropped) grid exactly. `bitmap_field -d 4` averages the data and then colors it,
so every pixel can be read off the color bar; use this by default. `-b 4` colors
the data and then averages the colors, which is closer to how the full image
looks from a distance, but gives colors that may not be on the bar. Crop indices
still refer to the original grid. If the files are still too large for a journal
or arXiv, reduce copies of them at the end; JPEG is smaller but adds artifacts.
