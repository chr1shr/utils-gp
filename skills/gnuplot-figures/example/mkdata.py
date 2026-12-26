#!/usr/bin/env python3
"""Writes the crop, the axis range and the curves for example.gnuplot.

The crop and the axis range are worked out here, together, from the grid that
is actually in the file. If they are typed separately into the Makefile and the
Gnuplot script they can disagree, and the figure then looks right but isn't.
"""
import struct
from math import sqrt

FRAMES=12                # as in the Makefile
WINDOW=(0.1,0.975)         # requested part of the domain, in x and in y

def read(path):
    """Reads a Gnuplot binary matrix: m, x[m], then n rows of y, f[m]."""
    d=open(path,'rb').read(); m=int(struct.unpack('<f',d[:4])[0]); w=4*(m+1)
    rows=[struct.unpack('<%df'%(m+1),d[k:k+w]) for k in range(0,len(d),w)]
    return rows[0][1:],[r[0] for r in rows[1:]],[r[1:] for r in rows[1:]]

x,y,f=read('waves.odr/waves.0')
m=len(x); h=(x[-1]-x[0])/(m-1); a=x[0]-0.5*h      # a: left edge of cell 0

# Round the window outward to whole cells. Pixels I,...,J-1 then cover exactly
# [a+I*h,a+J*h], whether the values sit at cell centers or at nodes.
I=max(0,int((WINDOW[0]-a)/h+1e-3)); J=min(m,m-int((a+m*h-WINDOW[1])/h+1e-3))
open('crop.txt','w').write('%d %d %d %d\n'%(I,J,I,J))
open('range.gnuplot','w').write('XLO=%.9g; XHI=%.9g\n'%(a+I*h,a+J*h))

# Profiles along the horizontal midline at three times
jm=m//2; fr=[read('waves.odr/waves.%d'%k)[2] for k in range(FRAMES)]
with open('prof.dat','w') as o:
    for i in range(I,J): o.write('%g %g %g %g\n'%(x[i],fr[0][jm][i],fr[2][jm][i],fr[4][jm][i]))

# Mean and root-mean-square value inside the moving outline, against time
with open('stats.dat','w') as o:
    for k in range(FRAMES):
        p=read('waves.odr/sellipse.%d'%k)[2]
        v=[fr[k][j][i] for j in range(m) for i in range(m) if p[j][i]<0]
        o.write('%d %g %g\n'%(k,sum(v)/len(v),sqrt(sum(u*u for u in v)/len(v))))
