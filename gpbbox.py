#!/usr/bin/env python3
"""Report where a figure's ink actually sits inside its canvas.

The epslatex terminal sizes the picture environment from the terminal size,
not from the ink, so a figure included at \\textwidth can carry invisible
margins and come out smaller than it should. This renders the figure and
measures the ink, in inches from the canvas edges, so that the canvas size
and the grid origin can be tightened by measurement rather than by eye.

    gpbbox.py <figure>.tex [--dpi 600]

Prints the slack at each edge. Subtract the left slack from the grid's ax,
the bottom slack from ay, and reduce the canvas width and height by the
totals; then re-render and check again.
"""
import sys,os,re,subprocess,tempfile,shutil

def fail(m):
    sys.stderr.write("gpbbox: %s\n"%m); sys.exit(1)

def main():
    args=[a for a in sys.argv[1:] if not a.startswith('--')]
    dpi=600; pad=0.01
    skip=set()
    for i,a in enumerate(sys.argv):
        if a=='--dpi' and i+1<len(sys.argv):
            dpi=int(sys.argv[i+1]); skip.add(i+1)
        if a=='--pad' and i+1<len(sys.argv):
            pad=float(sys.argv[i+1]); skip.add(i+1)
    args=[a for i,a in enumerate(sys.argv[1:],1)
          if not a.startswith('--') and i not in skip]
    if len(args)!=1:
        fail("usage: gpbbox.py <figure>.tex [--dpi N] [--pad INCHES]")
    tex=args[0]
    if not tex.endswith('.tex'): fail("argument must be the figure's .tex")
    if not os.path.exists(tex): fail("'%s' not found"%tex)
    stem=os.path.basename(tex)[:-4]
    d=os.path.dirname(os.path.abspath(tex)) or '.'

    # The canvas size is on the line that places the .eps itself, which is
    # the one naming the figure's own stem; the others place the bitmaps.
    m=re.search(r'\\includegraphics\[width=\{?([0-9.]+)bp\}?,'
                r'height=\{?([0-9.]+)bp\}?\]\{'+re.escape(stem)+r'\}',
                open(tex).read())
    if m is None: fail("no canvas size found in '%s'; is it an epslatex "
                       ".tex?"%tex)
    Wbp,Hbp=float(m.group(1)),float(m.group(2))

    tmp=tempfile.mkdtemp()
    try:
        wrap=os.path.join(tmp,'w.tex')
        # A page comfortably larger than the canvas, with a known margin.
        # \noindent\input puts the picture's top-left at the margin corner,
        # so the canvas position on the page is known exactly and the ink can
        # be measured against it. Trying to make the page exactly the canvas
        # size runs the picture onto a second page.
        MARG=1.0
        open(wrap,'w').write(
            "\\documentclass{article}\n\\usepackage{graphicx,color}\n"
            "\\usepackage[margin=%fin,papersize={%fin,%fin}]{geometry}\n"
            "\\pagestyle{empty}\\parindent0pt\n"
            "\\graphicspath{{%s/}}\n"
            "\\begin{document}\\noindent\\input{%s}\\end{document}\n"
            %(MARG,Wbp/72+2*MARG,Hbp/72+2*MARG,d,os.path.join(d,stem)))
        r=subprocess.run(['pdflatex','-interaction=nonstopmode',
                          '-output-directory',tmp,wrap],
                         capture_output=True,text=True)
        pdf=os.path.join(tmp,'w.pdf')
        if not os.path.exists(pdf):
            sys.stderr.write((r.stdout or '')[-1200:]); fail("could not typeset")
        subprocess.run(['pdftoppm','-r',str(dpi),'-png','-f','1','-l','1',
                        pdf,os.path.join(tmp,'r')],capture_output=True)
        png=[f for f in os.listdir(tmp) if f.startswith('r') and f.endswith('.png')]
        if not png: fail("could not rasterise")
        ppm=os.path.join(tmp,'r.ppm')
        subprocess.run(['convert',os.path.join(tmp,png[0]),ppm],
                       capture_output=True)
        raw=open(ppm,'rb').read()
        parts=raw.split(b'\n',3); w,h=map(int,parts[1].split()); px=parts[3]
        def ink(x,y):
            i=3*(y*w+x)
            return not(px[i]>245 and px[i+1]>245 and px[i+2]>245)
        cols=[x for x in range(w) if any(ink(x,y) for y in range(0,h,3))]
        rows=[y for y in range(h) if any(ink(x,y) for x in range(0,w,3))]
        if not cols or not rows: fail("the figure appears to be blank")
        s_=float(dpi); m=MARG*s_
        cw,ch=Wbp/72*s_,Hbp/72*s_
        L=(cols[0]-m)/s_; R=(m+cw-cols[-1])/s_
        T=(rows[0]-m)/s_; B=(m+ch-rows[-1])/s_
        print("canvas   %.3f x %.3f in"%(Wbp/72,Hbp/72))
        print("ink      %.3f x %.3f in"%((cols[-1]-cols[0])/s_,(rows[-1]-rows[0])/s_))
        print("slack    left %+.3f  right %+.3f  top %+.3f  bottom %+.3f in"
              %(L,R,T,B))
        print("         (negative means the ink spills past the canvas)")
        # A border line is drawn centred on the plot box, so trimming to the
        # ink exactly cuts its outer half off and the edge of the figure
        # comes out thinner than the rest. The recommendation therefore
        # keeps a small pad on every side.
        if max(abs(L-pad),abs(R-pad),abs(T-pad),abs(B-pad))>0.005:
            print()
            print("to tighten, keeping a pad of %.3f in:"%pad)
            print("   canvas %.3f x %.3f in"
                  %(Wbp/72-L-R+2*pad,Hbp/72-T-B+2*pad))
            print("   ax -= %.3f, ay -= %.3f"%(L-pad,B-pad))
        else:
            print("\nthe canvas is tight, with the pad of %.3f in"%pad)
    finally:
        shutil.rmtree(tmp,ignore_errors=True)

if __name__=='__main__': main()
