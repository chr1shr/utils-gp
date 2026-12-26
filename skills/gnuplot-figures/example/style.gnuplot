# Shared styles, loaded by every figure so that they all match. All margins
# are zero, so that "set origin" and "set size" give the plotting window
# itself; this is what gpgrid.gnuplot relies on to line the panels up.
unset key
set lmargin 0; set bmargin 0; set rmargin 0; set tmargin 0
set size noratio

# Lines drawn on top of the fields
set style line 1 lc rgbcolor "#000000" lw 2 lt 1
set style line 2 lc rgbcolor "#000000" lw 1 lt 1

# Curves
set style line 11 lc rgbcolor "#2244ee" lw 2.4 pt 7
set style line 12 lc rgbcolor "#df6ce2" lw 2.4 pt 7
set style line 13 lc rgbcolor "#ff7805" lw 2.4 pt 7
set style line 19 lc rgbcolor "#999999" lw 1.2 dt 2   # guides
