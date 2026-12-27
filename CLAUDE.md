# CLAUDE.md

This file guides Claude Code when working in this repository.

## Overview

utils-gp is a small C++ library and a set of command-line tools for 2D
fields stored in Gnuplot's **binary matrix** format. See `README.md` for the
format layout, worked examples and the papers that use the tools. The
format is float32 throughout:
`m, x0..x(m-1)` followed by `n` rows of `y_j, f(0,j)..f(m-1,j)`.

Main uses: pixel-accurate PNG bitmaps with custom palettes, clipping a field
with a level-set function, and tracing contours (optionally clipped by a
level set). The tools are designed for scripted batch processing, e.g.
rendering movie frames.

## Build

- The Makefile includes `../config.mk` from the **parent** directory, which
  is shared with sibling repositories. Templates are in `config/`
  (`config.mk.linux`, `.mac_mp`, `.mac_hb`, `.win_cw`). Never commit a
  `config.mk`.
- `make` builds `src/libgpmtx.a` and every executable, in `bin/`. `make clean` removes all
  build products, including the generated palette files.
- The default flags are `-Wall -ansi -pedantic`, i.e. **C++98**. Don't use
  C++11 or later features (`auto`, `nullptr`, range-for, `<random>`, etc.).
- PNG output needs libpng and the `-DHAS_PNG` flag (set in
  `png_iflags`/`png_lflags`). Without it, the code still compiles and the
  bitmap functions print "No PNG support".
- `make depend` regenerates `src/Makefile.dep`.
- Builds must stay free of warnings.

## Source layout

| File | Role |
|---|---|
| `src/gp_matrix.hh/.cc` | The `gp_matrix` class: almost all of the library logic. |
| `src/gp_palette.hh/.cc` | The `gp_palette` class: scalar → RGB conversion, colorbars and the libpng wrapper (`gp_matrix_png_write`). |
| `src/palettes.txt` | Palette definitions written as plain text. **Edit this file to add or change palettes.** |
| `perl/GpMovie.pm` | Perl module that renders movie frames in parallel, one persistent Gnuplot session per worker. Used by the `gnuplot_movie.pl` scripts in sibling repositories (e.g. `../incrmt`, `../potts_rmt`), which load it from `$FindBin::Bin/../utils-gp/perl`; keep its interface compatible with them. |
| `examples/movie_example.pl/.gnuplot` | A short example script that uses `GpMovie.pm`, and its Gnuplot header (see below). |
| `src/pal_parse.pl` | Generates `gp_pal_defs.hh/.cc` from `palettes.txt` (the Makefile runs it automatically). |
| `src/gp_pal_defs.hh/.cc` | **Generated and git-ignored; don't edit.** Defines `gp_pal_cols[]`, `gp_pals[]`, `gp_pal_index()` and `gp_list_palettes()`. |
| `src/*.cc` (others) | One file per executable (see below). |
| `figures/` | Helpers for Gnuplot epslatex figures: `gpfig.py` with `gpfig.gnuplot` (bitmaps behind the axes), `gpgrid.gnuplot` (aligned grids of panels) and `gpbbox.py` (measures a figure's margins). |
| `skills/gnuplot-figures/` | A Claude Code skill (`SKILL.md` and an example) for making publication figures with these tools, linked from `~/.claude/skills`. Update it if the tools it describes change. |

Everything is built by the one Makefile at the top level. Other projects use
`-I../utils-gp/src -L../utils-gp/src -lgpmtx`, and run the tools from
`../utils-gp/bin`. The tag `flat-layout` marks the last commit with all files
at the top level, for projects that still use the old paths.

### palettes.txt format
Each palette is a header line `# long_name [abc]`, where `abc` is the
three-letter short name, followed by one color stop per line, with a blank
line between palettes. A stop is either `R G B` (stops evenly spaced) or
`R G B pos` (explicit position in [0,1]). Every stop in a palette must use
the same form.

### gp_matrix essentials
- Public data: `m, n, mn` (sizes), `x[m]`, `y[n]`, `f[mn]` (row-major:
  `f[i+m*j]`), and `dx, dy, xsp, ysp` (spacing and its reciprocal, assuming
  a uniform grid).
- Constructors: from a file, empty `(m,n)`, copy (a full copy), and a
  cropped copy of another matrix by coordinate range
  `(gp, xmin, xmax, ymin, ymax)`. Assignment is disabled (private and
  undefined).
- Analysis: `field_lp` (bilinear interpolation), `x_transect`/`y_transect`,
  `y_extrema`, `circle_average`, `field_range`, `average`, `l1_l2_norm`,
  `lp_norm`, `linf_norm`, and `phi_values` (a level set evaluated at each
  field point, of the same size or staggered one point smaller).
- NaN marks cleaned cells (`gpm_process -n`). The statistics and norms skip
  NaN values (test with `gp_isnan`; `std::isnan` is not C++98), and bitmaps
  draw them in `nan_col`.
- Changing the field: `crop` (by **index**), `power` (gamma that keeps the
  sign), `logarithm`, `zero_project`, `downsample`,
  `set_coordinate_ranges`.
- Output: `output` (binary matrix; writes to stdout by default),
  `output_stepped`, `output_contours` (optionally clipped by a level set
  `phi`; text, or binary when `bin_contours` is set), `output_bitmap`,
  `output_bitmap_downsample`, `output_bitmap_upsample`. Bitmaps use the public members `nan_col`
  (color for NaN) and `png_level` (zlib level, or -1 for libpng's
  default).
- Errors go through `fatal_error`/`gp_safe_fopen`, which print a message to
  stderr and `exit()`. There are no exceptions. Tools read numeric arguments
  with `gp_arg_int`/`gp_arg_double`, not `atoi`/`atof`. Output files, and
  stdout when it is the output, are finished with `gp_safe_fclose`, which
  exits with status 1 if any write failed.
- Use `gp_isfinite`/`gp_isinf` alongside `gp_isnan`. `field_range(zlo,zhi,
  true)` leaves out infinite values, as needed for a color range.

### Style
Compact C-style C++: `FILE*`/stdio rather than iostreams, raw
`new[]`/`delete[]`, terse names, Doxygen `/** ... \param */` comments on
functions and members. Follow the existing style when making edits.

## Running the utilities

Each executable prints its usage and exits with status 1 when run without
arguments. Palettes can be named by short code (`hea`) or long name
(`heat`); run `bin/gpp_info list` to see all of them. Where noted, `-` as the
output file means stdout.

### gen_test: generate test fields
```
bin/gen_test <grid_size> [<frames>]
```
Writes `waves.fe` (a wave pattern) and `sellipse.fe` (a superellipse level
set with zero contour `(x-.5)^4+(y-.5)^4=.4^4`) on an N×N grid over [0,1]².
Both files go to the current directory. With a number of frames it writes a
periodic sequence into `waves.odr/` instead: `waves.<k>` (the waves with a
moving phase; frame 0 is identical to `waves.fe`) and `sellipse.<k>` (a
superellipse of radius 0.3 moving around a circle).

### movie_example.pl: example of GpMovie.pm
```
examples/movie_example.pl [-c] [-p <n>] [-w] [<directory>]
```
Renders `waves.odr` (from `bin/gen_test 200 60`) into `waves.frames/` and
makes `waves.mov`, using the Gnuplot header `movie_example.gnuplot`. `-c`
adds contours clipped to the superellipse, `-p` sets the number of workers
and `-w` skips the movie. It finds GpMovie.pm and the tools relative to
its own location, so it can be run from anywhere.

### gpm_metrics: summary statistics
```
bin/gpm_metrics [-d] [-e] [-a] [-s] <input_field>
```
With no flags it prints one human-readable line. With flags it prints bare
numbers for scripts: `-d` dimensions, `-e` min and max, `-a` average, `-s`
grid spacings.

### gpm_extrema: min and max, optionally within a level set
```
bin/gpm_extrema [-c <phi_field>] [-r] <input_field>
```
Prints `min max`. With `-c` it only counts points where `phi<0` (or `phi>0`
with `-r`). `phi` can have the same dimensions as the field, or one less in
each direction (staggered grid, interpolated).

### gpm_process: clean, project, crop, step
```
bin/gpm_process [opts] <input_field> <output_field|->
  -c <phi_field>   set values where phi>0 to zero (cleaning)
  -r               reverse: clean where phi<0 instead
  -n               clean with NaN instead of zero
  -p               subtract the mean (zero-mean projection)
  -k x0 x1 y0 y1   crop to coordinate range [x0:x1]×[y0:y1] (keeps one
                   extra grid point beyond each bound)
  -s               write a "stepped" double-resolution field
```
Order of operations: project, then clean, then crop, then output. The `phi`
dimension rules are the same as for `gpm_extrema`.

### make_contour: trace contours
```
bin/make_contour [-b] [-p <phi>] <in_file> <out_file|-> [h1 h2 ...]
bin/make_contour [-b] [-p <phi>] <in_file> <out_file|-> r <start> <incr> <n>
```
Writes contour polylines as text (`x y` per line, blank lines between
segments), ready for `plot 'file' with lines`. With no heights it traces
the zero contour. `-p` removes the parts of each contour where `phi>0`.
`-b` (which must come first) writes binary instead: float32 `(x,y)` pairs,
with a NaN pair ending each segment (the library's `bin_contours` flag).
Plot with `binary format='%float32%float32' using 1:2 with lines`. Files
are about half the size; Gnuplot's memory use is the same either way.

### bitmap_field: render a field to PNG
```
bin/bitmap_field [-p <palette>] [-g <gamma>] [-l] [-d <k>] [-b <k>] [-u <ups>] [-s]
                 [-n <RRGGBB>] [-z <level>] [-c <ilo> <ihi> <jlo> <jhi>]
                 <field> <output_png> [<zlo> <zhi>]
```
One pixel per grid point by default. Without `zlo zhi` the color range is
stretched to the data range, and the range used is printed to stdout.
Infinite values are left out of the automatic range and drawn in the
colors at its ends; the range itself must be finite.
- `-p`: palette (default: the first one in `palettes.txt`).
- `-g`: gamma transform of the values, keeping their sign.
- `-l`: natural logarithm of the values (non-positive values are reported
  and set to the smallest positive value).
- `-n`: color for NaN values as six hex digits, optionally after `#`
  (default black). NaN values are also left out of the automatic range.
- `-d`: downsample the data: average k×k blocks of values, then color them.
  NaN values are left out, but a block more than half NaN becomes NaN.
- `-b`: downsample the bitmap: color every value, then average k×k blocks of
  colors in linear light. Can't be used with `-u`. For both options, k must
  divide the (cropped) grid exactly.
- `-u`: upsample by an integer factor from 1 to 32: each grid point
  becomes a block of identical pixels (there is no interpolation).
- `-s`: staggered upsampling: the blocks are centered on the grid points,
  so those on the edges of the image are half size.
- `-z`: PNG compression level from 0 to 9 (default 6). Compression is most
  of the run time: `-z 1` is about four times faster, for files about 50%
  larger.
- `-c`: crop by grid index (lower bound inclusive, upper exclusive).

Processing order: crop, then `-d`, then gamma and logarithm, then render
(with `-b` or `-u`).

### colorbar: PNG color bar for a palette
```
bin/colorbar [-z <level>] {h|v} <palette> <width> <height> <output_png> [gamma]
```

### gpp_info: palette information
```
bin/gpp_info list             # list palettes (short and long names)
bin/gpp_info gnu <palette> [gamma]  # print a Gnuplot "set palette defined (...)" command
bin/gpp_info txt <palette> [gamma]  # print the color stops as "pos R G B"
```
With a gamma, each stop at s is placed at s^(1/gamma), so that position t
shows the palette's color at t^gamma, as in `colorbar` and `bitmap_field -g`.

### output_text: matrix to plain text
```
bin/output_text <in_file> <out_file|->
```
Writes the field values only (one grid row per line, no coordinates), which
suits Gnuplot's `matrix` (non-binary) mode or other tools.

## Testing

There is no automated test suite. To smoke-test a change, run the tools in a
scratch directory (not the repo), giving the full paths of `bin/` and
`examples/`:
```
bin/gen_test 200
bin/gpm_metrics waves.fe
bin/gpm_process -c sellipse.fe waves.fe clip.fe
bin/bitmap_field -p hea waves.fe waves.png
bin/make_contour -p sellipse.fe waves.fe trim.ctr r -1 0.5 5
bin/colorbar h heat 600 100 heat.png
bin/gen_test 100 30 && examples/movie_example.pl -c -w   # tests GpMovie.pm
```
If a change affects bitmap colors, compare PNGs before and after. Note that
`col()` in `gp_palette.hh` applies `scale_and_clip` exactly once before
calling `col_internal`; keep it that way.
