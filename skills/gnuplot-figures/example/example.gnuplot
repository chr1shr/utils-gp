# (a-c) a field at three times, with the outline of a moving region and the
# zero contours of the field inside it; (d) the field along the midline;
# (e) the mean and root-mean-square values inside the region against time.
load 'style.gnuplot'
load 'gpgrid.gnuplot'      # @panel and @panel_at
load 'gpfig.gnuplot'       # @gpfig and @gpfig_stretch
load 'range.gnuplot'       # XLO and XHI, written with the crop

# ---- layout, in inches ----
W=6.5; H=3.973             # canvas; W is the text width of the document
ax=0.487; ay=0.343         # lower left corner of the grid
sx=0.12                    # gap between columns
xpad=0.08; cbw=0.12        # color bar: gap from the last panel, and width
tickw=0.310                # room for the tic labels right of the color bar
wx=(W-ax-2*sx-xpad-cbw-tickw)/3; wy=wx; sy=0  # square field panels
cbr=ax+3*wx+2*sx+xpad+cbw  # right edge of the color bar
hb=1.44                    # height of the lower row
g2=0.62                    # gap between the lower panels
w2=(cbr-ax-g2)/2           # so that the lower row ends at the color bar
ayb=ay; ayt=ayb+hb+0.42    # lower edges of the two rows

set output 'example.tex'
set term epslatex color dashed 8 size W in,H in header '\footnotesize'
set multiplot

# ---- (a) to (c): the fields ----
set xrange [XLO:XHI]; set yrange [XLO:XHI]
set xtics 0.2,0.2,0.8; set ytics 0.2,0.2,0.8
set format x "$%h$"; set format y "$%h$"
set xlabel "$x$ (mm)"
set ylabel "$y$ (mm)" offset -0.7,0
ay=ayt; M=0

ctr="binary format='%float32%float32' u 1:2 w l"
do for [N=0:2] {
    k=2*N
    @panel
    if (N>0) { unset ylabel; set format y "" }
    set label 1 sprintf('\colorbox{white}{(%s) $t=\SI{%d}{\hour}$}',"abc"[N+1:N+1],k) \
        at graph 0.02,0.065 front
    plot sprintf('waves_%d.ctr',k) @ctr ls 2, \
         sprintf('outline_%d.ctr',k) @ctr ls 1
    IMG=sprintf('waves_%d',k); @gpfig
}
unset label 1

# ---- the color bar, the same height as the panels ----
px=cbr-cbw; py=ayt; pw=cbw; ph=wy
@panel_at
set xrange [0:1]; set yrange [-1.3:1.3]; set y2range [-1.3:1.3]
unset xtics; unset ytics
set y2tics -1,0.5,1 mirror
set format y2 "$%h$"
set xlabel "$w$"           # below the bar: above it would add to the height
plot NaN
IMG='cbar'; @gpfig_stretch
unset y2tics

# ---- (d): profiles along the midline ----
py=ayb; pw=w2; ph=hb; px=ax
@panel_at
set xrange [XLO:XHI]; set yrange [-1.5:2.6]
set xtics 0.2,0.2,0.8; set ytics -1,1,2
set format y "$%h$"
set xlabel "$x$ (mm)"
set ylabel "Field $w$" offset -0.7,0
set key at graph 0.97,0.95 right top samplen 1.4 spacing 1.2
set label 1 '(d)' at graph 0.04,0.90 front
plot 0 ls 19 notitle, \
     'prof.dat' u 1:2 w l ls 11 t '\SI{0}{\hour}', \
     '' u 1:3 w l ls 12 t '\SI{2}{\hour}', \
     '' u 1:4 w l ls 13 t '\SI{4}{\hour}'

# ---- (e): averages against time ----
px=ax+w2+g2
@panel_at
set xrange [-0.5:11.5]; set yrange [-0.25:1.25]
set xtics 0,2,10; set ytics 0,0.5,1
set xlabel "Time (h)"
set ylabel "Value inside the outline" offset -0.7,0
set key at graph 0.97,0.95 right top samplen 1.4 spacing 1.2
set label 1 '(e)' at graph 0.04,0.90 front
plot 0 ls 19 notitle, \
     'stats.dat' u 1:3 w lp ls 13 ps 0.9 t 'root mean square', \
     '' u 1:2 w lp ls 11 ps 0.9 t 'mean'

unset multiplot
set output
