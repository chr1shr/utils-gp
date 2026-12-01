# Records the current plot box, so that a bitmap can be placed behind it.
# Set IMG to the image name and call @gpfig after the plot command:
#
#     plot ...
#     IMG = 'myfig_panel_a'; @gpfig
#
# The box goes to <output stem>.gpbox, which gpfig.py reads. GPVAL_TERM_*
# are in big points, the same units as the .tex's \unitlength scaling, so
# no conversion or parsing is needed anywhere.
set macros
gpfig = "set print GPVAL_OUTPUT[1:strlen(GPVAL_OUTPUT)-3].'gpbox' append; print sprintf('%s %.6g %.6g %.6g %.6g',IMG,GPVAL_TERM_XMIN,GPVAL_TERM_YMIN,GPVAL_TERM_XMAX,GPVAL_TERM_YMAX); set print"
