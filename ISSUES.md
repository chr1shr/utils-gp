# Known issues

An audit of the C++ library, the tools, `pal_parse.pl` and the Python
helpers (December 2026). Numbers are stable, so commits can refer to them.
Items in A were confirmed by running the code with AddressSanitizer and
UBSan or with small test programs; items in B were found by reading it.

## A. Confirmed bugs

- [x] **A1.** `gpm_extrema` without `-c` reads one value past the end of the
  field: the loop end is `fe=fp+fld.mn` with `fp=fld.f+1`.
- [x] **A2.** `delete` instead of `delete []` on arrays: in the file
  constructor (`gp_matrix.cc`, temporary rows, so every tool) and in
  `gp_palette::colorbar_vertical`.
- [x] **A3.** `l1_l2_norm` seeds the L1 sum with `*f` instead of `fabs(*f)`,
  so the L1 norm is wrong when `f[0]<0`.
- [x] **A4.** `y_extrema` interpolates with the whole grid coordinate `xs`
  instead of its fractional part, and seeds min and max with the
  uninterpolated `f[i]`, skipping the interpolated value on row 0.
- [x] **A5.** The copy constructor `gp_matrix(gp_matrix&)` only allocates;
  it copies no coordinates, values or spacings. There is no `operator=`, so
  an implicit assignment would share pointers and free them twice. Nothing in
  this repository or its known users copies a `gp_matrix`. *Fixed: it makes
  a full copy, and assignment is declared private and left undefined, so
  it fails to compile.*
- [x] **A6.** `dx, dy, xsp, ysp` are left uninitialized by the `(m,n)`
  constructor, the copy constructor and the coordinate-cropping constructor.
  (`crop()` itself keeps valid spacings on a uniform grid.) *Fixed: the
  cropping constructor and `crop()` compute them from the coordinates; the
  `(m,n)` and copy constructors set them to zero until coordinates are set.
  The copy constructor now copies them (A5).*
- [x] **A7.** The coordinate-cropping constructor reads past the coordinate
  arrays when the range lies beyond the grid (`bisection_search` is called
  with `lo=gp.m`), and gives a one-column field when the range lies before
  it. Reversed ranges are not rejected.
- [x] **A8.** `bitmap_field -c` with `ilo>=ihi` (or `jlo>=jhi`, or `ilo>=m`)
  makes `crop()` allocate a negative size and abort.
- [x] **A9.** A constant field (or `zlo==zhi`) gives `izra=inf`, so the
  palette is evaluated at NaN, which is undefined behavior.
- [x] **A10.** NaN values, which `gpm_process -n` writes on purpose, make
  `field_range` and the tools report `nan`, and are passed to the palette as
  NaN (undefined behavior). *Decision: draw NaN in a separate color, black
  by default, with an option to override it.* *Fixed:
  `field_range`, `average`, `gpm_extrema` and `logarithm` skip NaN values;
  bitmaps draw NaN in `gp_matrix::nan_col`, set by `bitmap_field -n`.*
- [x] **A11.** `output_bitmap_upsample` prints `zlo zhi` itself, so
  `bitmap_field -u` prints the range twice, or prints it when a range was
  given on the command line.
- [x] **A12.** `output_stepped` never frees its row buffer, and allocates
  `max(2m+1,2n)` floats where `2m+1` are needed.
- [x] **A13.** Grids with one point in a direction give NaN spacings
  (`gen_test 1`), and `output_stepped` reads `x[1]` and `y[1]` out of
  bounds on them. *Fixed: such a direction gets zero spacings;
  `output_stepped` refuses it; `gen_test` needs a size of at least 2. See
  B22 for `field_lp`.*

## B. Bugs found by reading the code

- [x] **B14.** `gp_matrix_png_write` tests `!p` after
  `png_create_info_struct` where it means `!info`.
- [x] **B15.** In `col_internal`, an equally spaced palette at `fv==1` takes
  `k=n-1` and reads the stop after the last one (multiplied by zero, but out
  of bounds if the last palette in the file is equally spaced). Clamp to
  `n-2`.
- [x] **B16.** In `col_internal`, an unequally spaced palette whose last
  position is below 1 lets `cp` reach the last stop and read past it; two
  stops at the same position divide by zero. `pal_parse.pl` checks for
  neither.
- [x] **B17.** `output_gnuplot` applies gamma inversely to `colorbar` and
  `bitmap_field -g` (it gives P(t^(1/γ)), they give P(t^γ)), and
  `output_text` ignores gamma for unequally spaced palettes. Latent, since
  `gpp_info` never passes a gamma.
- [x] **B18.** The file constructor trusts the header's `m` (not checked to
  be finite, positive or plausible).
- [x] **B19.** `gen_test` accepts sizes up to 65536, but `mn=m*n` overflows
  `int` above 46340.
- [x] **B20.** `read()` does not check that the file's row count matches `n`.
- [x] **B21.** `average`, `zero_project` and `l1_l2_norm` accumulate in
  `float`; use `double`.
- [x] **B22.** `field_lp_int`, and so `field_lp`, read out of bounds on grids
  with one point in a direction (it clamps `i` to `m-2`). *Fixed, along with
  the same problem in `x_transect`, `y_transect` and `y_extrema`.*

## C. Cleanup

- [x] **C1.** `pal_parse.pl`: passes the long name as `sname` and the short
  name as `lname` (`gp_list_palettes` swaps them back); ~~dead `die "$@"`~~
  (removed with B16); no `use strict`. ~~No validation of positions, RGB range, at least two
  stops, or unique names~~ (done with B16). *Fixed: rewritten with `use
  strict` and `use warnings`; the names go to the right arguments.*
- [x] **C2.** Dead code: `gp_matrix_bitmap_colorbar` is declared but never
  defined; `gpm_test.cc` is not built or cleaned (delete it, or make it a
  `make test` smoke target); the first `args=` in `gpbbox.py`. *Fixed: all
  three removed.*
- [x] **C3.** Duplication: the two `output_contours`/`trace_path` pairs (merge
  with a possibly-NULL `phi`); ~~the two `circle_average`s~~ (one now calls the other); ~~`ds_row_set`/
  `ds_row_add`~~ (merged; this fixed a bug where a one-column field added its
  value twice when halving an odd number of rows); ~~the phi-masking logic in `gpm_process` and `gpm_extrema`;
  `gpm_extrema`'s own min/max loop~~ (now `gp_matrix::phi_values` and
  `field_range`); ~~`gpm_metrics` recomputing `dx, dy`~~ (done with A13).
- [x] **C4.** Encapsulation: `s` (contour scratch space) is public;
  `fatal_error` could be a free function; `logarithm()` hard-codes
  `bitmap_field:` in its messages and calls `exit` itself. *Fixed: `s` is
  private, `fatal_error` is a static member, `logarithm()` uses it, and the
  never-defined `read_internal` declaration is removed.*
- [x] **C5.** `-Wshadow`: parameters of `circle_average`, `dis` and
  `ds_row_*` shadow members. *Fixed: every file is clean with `-Wall
  -Wextra -Wshadow`.*
- [x] **C6.** Tool consistency: some errors go to stdout ("unrecognized
  option" in `gpm_process`/`gpm_extrema`, "No PNG support", which also exits
  with status 0); mixed exit codes (2 vs 1); variables named `std`;
  `output_text` does not accept `-` for stdout or use `gp_safe_fopen`;
  `bitmap_field -u` is parsed with `atof`, and `-s` without `-u` is silently
  ignored; numeric arguments are read with `atoi`/`atof`, which accept
  trailing junk (`gen_test 400x` runs with 400). *Fixed: errors go to
  stderr with status 1; `output_text` accepts `-`; numeric arguments are read
  with `gp_arg_int` and `gp_arg_double`, which reject anything that is not
  entirely a number; `-s` without `-u` gives a warning.*
- [x] **C7.** Comments: typos ("horitzontal", "numbe", "paletter",
  "extramal", "valuesgq", "slighty"); ~~`/*` instead of `/**` on `x_transect`
  and `y_extrema`~~ (fixed with A4 and B22); stale comments (`power()` says negatives become zero;
  "Close file"; "output contours" in `output_text`; "-p option ... exponent"
  in `bitmap_field`; `\param filename` that should be `fp`); `bitmap_field
  -l` is undocumented in the README. *Fixed.*
- [x] **C8.** `output_contours` skips out-of-range heights only when `hc>2`;
  presumably `hc>1` was meant.
- [x] **C9.** Unused includes (`<limits>`, `<cstring>`, `<cmath>`) in
  several tools.
- [x] **C10.** Makefile: the nine identical executable rules could be one
  static pattern rule; executables are compiled without `png_iflags`, so
  `gp_palette` is defined differently in different translation units
  (harmless in practice).
- [x] **C11.** `gpbbox.py` does not check that `pdftoppm` and `convert`
  succeeded, and does not need ImageMagick: `pdftoppm` without `-png`
  writes PPM directly.

## D. Second audit

A second pass (December 2026) with the Clang static analyzer, cppcheck,
AddressSanitizer runs over many grid sizes, and fuzzed input files. D1–D4
were confirmed by running the code; D5–D8 were found by reading it or by
the analyzer; D9–D13 are cleanup.

- [x] **D1.** A file that ends partway through a row is accepted: the
  partial row is dropped and the field silently has fewer rows (a 12×12
  file cut to 600 bytes reads as 12×10, exit status 0). *Fixed: this is a
  fatal error. A file cut exactly at the end of a row is still a valid
  matrix and can't be detected.*
- [x] **D2.** Write errors are ignored: no `fwrite`, `fprintf` or `fclose`
  result is checked, so `gpm_process`, `make_contour`, `output_text` and
  `gen_test` exit with status 0 after a failed or partial write (e.g. a
  full disk). Only the PNG writer reports the error. *Fixed: output files
  and standard output are finished with the new `gp_safe_fclose`, which
  checks the stream's error flag and the result of `fclose`/`fflush`, and
  exits with status 1 on failure.*
- [x] **D3.** `read()` does not validate the size header as the file
  constructor does (B18): a NaN or out-of-range header gives undefined
  behavior in the float-to-int conversion. *Fixed: the header is compared with
  `float(m)` directly.*
- [x] **D4.** `gpfig.py` looks for `\image{...}` files relative to the
  current directory, but Gnuplot runs in the figure's directory, so running
  it on `figs/a.gnuplot` from the parent directory fails. *Fixed: images
  are looked up in the figure's directory.*
- [x] **D5.** `output_bitmap_upsample` does not check `ups>=1` (the analyzer
  finds a double free of the row buffers when `ups<=0`), and staggered
  upsampling of a grid with `m<2` or `n<2` makes a zero-width image that
  libpng rejects with an unhelpful "setjmp error". *Fixed: these are fatal
  errors with clear messages, as is an upsampled image whose size overflows
  an `int`.*
- [x] **D6.** `interval()`, used by `field_lp` and the transects, converts a
  float to `int` before clamping, which is undefined for NaN or huge
  coordinates. *Fixed: the position is clamped as a float first;
  a NaN position gives a NaN result.*
- [x] **D7.** A field containing ±infinity gives an infinite color range,
  which `gp_unit` treats like a zero-width range. *Fixed: automatic color
  ranges leave out infinite values, which are drawn in the end colors; an
  infinite range given explicitly is a fatal error; and the scale is
  computed in double precision, so that a finite range wider than the
  largest float, such as -3e38 to 3e38, also works.*
- [x] **D8.** `half_downsample` of a direction with two points leaves one
  point with a nonzero spacing, against the convention of A13. *Fixed: the
  spacings are recomputed with `set_spacings`.*
- [x] **D9.** The constructors leave the contour scratch pointer `s`
  uninitialized (harmless today, since `contours` sets it before use).
  *Fixed: it is NULL except while contours are traced.*
- [x] **D10.** `gp_matrix(const char*)` is not `explicit`, so a string
  converts implicitly to a matrix read from that file. *Fixed.*
- [x] **D11.** `gp_palette::scale_and_clip` modifies its argument through a
  reference, which is misleading, although `col()` passes it a copy.
  *Fixed: it takes its argument by value.*
- [x] **D12.** Dead store in `output_bitmap_upsample` (`j=sta`, overwritten
  before use). *Fixed.*
- [x] **D13.** cppcheck style items: pointer arguments and locals that could
  be `const`, helpers that could be `static`, variables whose scope could
  be reduced. *Fixed in part: the private helpers that don't use the object
  (`interval`, `bisection_search`, `ds_put`, `ds_halve_range`,
  `general_read`, `dis`, `scale_and_clip`, `clip`) are static, and
  `bisection_search` takes a `const` pointer. The suggestions for local
  variables are left alone, as they would go against the compact style
  without changing the generated code.*

## Decisions

- NaN cells are drawn in a separate color: black by default, overridable
  (A10).
- `gpm_process` projecting to zero mean before cleaning is intended.
- The copy constructor makes a full copy, and assignment is disabled (A5).
