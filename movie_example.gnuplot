# Gnuplot header for movie_example.pl. The script replaces the words in
# capitals for each frame. Lines starting with "CTR:" are kept only when
# contours are requested with -c.
set term pngcairo size 640,560 font "Helvetica,14"
set output 'OUTFILE.png'
SET_PALETTE
set size ratio -1
set cbrange [-1.3:1.3]
unset key
set xlabel 'x'
set ylabel 'y'
set label 1 'Frame FRAME' left at screen 0.1,0.96

# The plots are overlaid with multiplot, so the margins are fixed to line them
# up
set lmargin at screen 0.1
set rmargin at screen 0.82
set bmargin at screen 0.1
set tmargin at screen 0.92
set multiplot
plot [0:1] [0:1] 'INFILE' matrix binary with image
unset xtics
unset ytics
unset xlabel
unset ylabel
unset colorbox
unset label

# Contours of the waves field inside the superellipse, and the superellipse
# itself, read from make_contour through pipes in its binary format
CTR:plot [0:1] [0:1] 'CONTOURS' binary format='%float32%float32' using 1:2 with lines lc rgb '#000000'
plot [0:1] [0:1] 'BOUNDARY' binary format='%float32%float32' using 1:2 with lines lw 3 lc rgb '#ffffff'
unset multiplot
set output
