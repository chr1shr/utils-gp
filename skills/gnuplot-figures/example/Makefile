# Builds example.tex (to \input in a document) and preview.pdf (to look at).
utils?=$(HOME)/misc/utils-gp
bin=$(utils)/bin
gpfig=python3 $(utils)/figures/gpfig.py
gpbbox=python3 $(utils)/figures/gpbbox.py

# One palette and one range for each type of field, set in one place so that
# every figure can be redrawn in another scheme. This palette has pastel shades,
# on which the black contours stand out. The range must match the color bar's
# yrange in the Gnuplot scripts.
w_pal=pas
w_range=-1.3 1.3

ks=0 2 4

all: preview.pdf

fields.stamp:
	$(bin)/gen_test 240 12
	touch $@

# The crop, the axis range and the curves come from one script
crop.txt: mkdata.py fields.stamp
	python3 mkdata.py

# The crop is read inside the recipe. If it came from a file read with make's
# "-include", a missing file would leave it empty, and the whole domain would be
# drawn in the smaller window.
waves_%.png: crop.txt fields.stamp
	$(bin)/bitmap_field -p $(w_pal) -u 3 -c `cat crop.txt` waves.odr/waves.$* $@ $(w_range)

waves_%.ctr: fields.stamp
	$(bin)/make_contour -b -p waves.odr/sellipse.$* waves.odr/waves.$* $@ 0

outline_%.ctr: fields.stamp
	$(bin)/make_contour -b waves.odr/sellipse.$* $@

cbar.png:
	$(bin)/colorbar v $(w_pal) 24 512 $@

# Copies of the helpers, so that the figure's source is self-contained
gpfig.gnuplot gpgrid.gnuplot: %: $(utils)/figures/%
	cp $< $@

example.tex: example.gnuplot style.gnuplot gpfig.gnuplot gpgrid.gnuplot crop.txt \
             cbar.png $(ks:%=waves_%.png) $(ks:%=waves_%.ctr) $(ks:%=outline_%.ctr)
	$(gpfig) $<

preview.pdf: preview.tex example.tex
	pdflatex -interaction=nonstopmode -halt-on-error preview.tex >/dev/null

# Measures the empty space at each edge of the canvas
bbox: example.tex
	$(gpbbox) example.tex

clean:
	rm -rf waves.odr fields.stamp crop.txt range.gnuplot *.dat *.ctr *.png \
	    gpfig.gnuplot gpgrid.gnuplot example.tex example.eps example.gpbox \
	    *-converted-to.pdf preview.pdf *.aux *.log

.PHONY: all bbox clean
