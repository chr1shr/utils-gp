include ../config.mk

# The source files are in src, where the object files and the library are also
# built. The executables are built in bin.
lib=src/libgpmtx.a
objs=$(addprefix src/,gp_matrix.o gp_palette.o gp_pal_defs.o)
src=$(patsubst %.o,%.cc,$(objs))
execs=$(addprefix bin/,gen_test gpm_process gpm_metrics make_contour \
	  bitmap_field colorbar gpp_info gpm_extrema output_text)

all: lib $(execs)

include src/Makefile.dep

depend: $(src)
	$(cxx) -MM $(src) | sed 's/^\([^ ]*\.o:\)/src\/\1/' >src/Makefile.dep

clean:
	rm -f $(objs) $(execs) $(lib) src/gp_pal_defs.hh src/gp_pal_defs.cc

src/gp_pal_defs%hh src/gp_pal_defs%cc: src/palettes.txt src/pal_parse.pl
	cd src && perl pal_parse.pl

lib: $(lib)

$(lib): $(objs)
	rm -f $@
	ar rs $@ $^

# Every executable is built from its own source file and the library. The
# PNG flags are included so that the palette class is defined the same way as
# in the library.
$(execs): bin/%: src/%.cc $(lib)
	@mkdir -p bin
	$(cxx) $(cflags) $(png_iflags) -o $@ $< -Lsrc -lgpmtx $(png_lflags)

src/%.o: src/%.cc
	$(cxx) $(cflags) $(png_iflags) -c -o $@ $<

.PHONY: all clean depend lib
