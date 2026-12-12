include ../config.mk

# Lists of files to be built
objs=gp_matrix.o gp_palette.o gp_pal_defs.o
src=$(patsubst %.o,%.cc,$(objs))
execs=gen_test gpm_process gpm_metrics make_contour bitmap_field \
	  colorbar gpp_info gpm_extrema output_text

all: lib $(execs)

include Makefile.dep

depend:
	$(cxx) -MM $(src) >Makefile.dep

clean:
	rm -f $(objs) $(execs) libgpmtx.a gp_pal_defs.hh gp_pal_defs.cc

gp_pal_defs%hh gp_pal_defs%cc: palettes.txt pal_parse.pl
	perl pal_parse.pl

lib: libgpmtx.a

libgpmtx.a: $(objs)
	rm -f libgpmtx.a
	ar rs libgpmtx.a $^

# Every executable is built from its own source file and the library. The
# PNG flags are included so that the palette class is defined the same way as
# in the library.
$(execs): %: %.cc libgpmtx.a
	$(cxx) $(cflags) $(png_iflags) -o $@ $< -L. -lgpmtx $(png_lflags)

%.o: %.cc
	$(cxx) $(cflags) $(png_iflags) -c $<

.PHONY: clean depend lib
