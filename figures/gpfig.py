#!/usr/bin/env python3
"""Place bitmaps behind the vector graphics of a gnuplot epslatex figure.

The epslatex terminal writes a .tex of \\put commands alongside an .eps of
the line work, which leaves no way to put an image *behind* the axes. The
usual trick is to add \\includegraphics calls to the .tex by hand, which
needs the plot box in the .tex's own coordinates.

The older add_image.pl recovered that box by matching regular expressions
against the .eps, and paired boxes with images by their order of
appearance. Both are fragile: the first depends on the exact shape of
gnuplot's PostScript output, and the second silently misaligns if a
multiplot has a panel without an image. Here the gnuplot script reports its
own plot box instead, through GPVAL_TERM_*, naming the image as it goes, so
nothing is parsed and nothing is positional. The boxes this produces agree
with what the .eps parsing gave, to the last digit of both position and
size.

Usage:
    gpfig.py <figure>.gnuplot [--keep] [--no-run]

Runs gnuplot and then places the images, so that the box file cannot be
left over from an earlier run. --no-run skips the gnuplot step for a
figure that has already been drawn.

The gnuplot script must load gpfig.gnuplot and call @gpfig after each plot
that needs an image, having set IMG to the image's name:

    load 'gpfig.gnuplot'
    set output 'myfig.tex'
    ...
    plot ...
    IMG = 'myfig_panel_a'; @gpfig

That writes myfig.gpbox, which this reads.
"""
import sys,os,re,struct,shutil,subprocess

MARK="% image layer inserted by gpfig.py"

def fail(m):
    sys.stderr.write("gpfig: %s\n"%m); sys.exit(1)

def png_size(path):
    """Width and height of a PNG, from its IHDR chunk."""
    with open(path,'rb') as f: d=f.read(33)
    if d[:8]!=b'\x89PNG\r\n\x1a\n': fail("'%s' is not a PNG"%path)
    return struct.unpack('>II',d[16:24])

def main():
    for a in sys.argv[1:]:
        if a.startswith('--') and a not in ('--keep','--no-run'):
            fail("unknown option '%s'"%a)
    args=[a for a in sys.argv[1:] if not a.startswith('--')]
    keep='--keep' in sys.argv
    run='--no-run' not in sys.argv
    if len(args)!=1:
        fail("usage: gpfig.py <figure>.gnuplot [--keep] [--no-run]")
    gp=args[0]
    if not gp.endswith('.gnuplot'): fail("argument must be a .gnuplot file")
    if not os.path.exists(gp): fail("'%s' not found"%gp)
    stem=gp[:-8]
    tex,box=stem+'.tex',stem+'.gpbox'
    # Gnuplot runs in the figure's directory, so image names are relative to it
    d=os.path.dirname(gp) or '.'

    # Draw the figure here rather than leaving it to the caller. The box
    # file is appended to as the panels are drawn, so a stale one from an
    # earlier run would silently carry panels that no longer exist.
    if run:
        if os.path.exists(box): os.remove(box)
        try:
            r=subprocess.run(['gnuplot',os.path.basename(gp)],cwd=d,
                             capture_output=True,text=True)
        except FileNotFoundError: fail("can't run gnuplot: is it installed?")
        for ln in r.stderr.split('\n'):
            if ln.strip() and 'deprecated' not in ln and ln.strip()!='^':
                sys.stderr.write("gnuplot: %s\n"%ln)
        if r.returncode!=0:
            fail("gnuplot failed on '%s'"%gp)

    if not os.path.exists(tex):
        fail("'%s' not found: did the gnuplot script set its output?"%tex)
    if not os.path.exists(box):
        fail("'%s' not found. The gnuplot script must load gpfig.gnuplot\n"
             "       and call @gpfig after each plot that needs an image."%box)

    body=open(tex).read()
    if MARK in body:
        fail("'%s' already has an image layer. Re-run gnuplot to regenerate\n"
             "       it before running gpfig again."%tex)

    m=re.search(r'\\setlength\{\\unitlength\}\{([0-9.]+)bp\}',body)
    if m is None: fail("no \\unitlength in '%s'; is it an epslatex .tex?"%tex)
    unit=float(m.group(1))
    if unit<=0: fail("\\unitlength in '%s' is not positive"%tex)

    # The .tex draws the .eps with \includegraphics at an explicit width and
    # height, taken from the terminal size, while the .eps itself declares a
    # BoundingBox in whole points. The two rarely agree, so LaTeX scales the
    # figure slightly, and by a different factor in each direction. GPVAL
    # reports the plot box in the unscaled coordinates of the .eps, so those
    # coordinates have to be scaled the same way or the image creeps away
    # from the axes in proportion to its distance from the origin. The
    # effect is small, a tenth of a percent, but at the right hand edge of a
    # wide figure it is a visible white strip, and it is why the error shows
    # in one direction and not the other.
    sx=sy=1.0
    me=re.search(r'\\includegraphics\[width=\{?([0-9.]+)bp\}?,'
                 r'height=\{?([0-9.]+)bp\}?\]\{([^}]*)\}',body)
    eps=None
    for cand in (stem+'.eps',stem+'-inc.eps'):
        if os.path.exists(cand): eps=cand;break
    if me is not None and eps is not None:
        bb=None
        with open(eps,'rb') as f:
            for raw in f:
                if raw.startswith(b'%%BoundingBox:'):
                    try: bb=[float(v) for v in raw.split()[1:5]]
                    except ValueError: bb=None
                    break
        if bb is not None and bb[2]>bb[0] and bb[3]>bb[1]:
            sx=float(me.group(1))/(bb[2]-bb[0])
            sy=float(me.group(2))/(bb[3]-bb[1])
    if abs(sx-1)>0.02 or abs(sy-1)>0.02:
        sys.stderr.write("gpfig: warning: the figure is scaled by %.4f in x "
                         "and %.4f in y;\n       that is more than expected, "
                         "so check the result.\n"%(sx,sy))

    # Gnuplot names the .eps without its extension, and pdflatex would then
    # prefer a .pdf or .png of the same name, drawing it over the figure
    if me is not None and eps is not None \
       and os.path.basename(me.group(3))+'.eps'==os.path.basename(eps):
        body=body[:me.end(3)]+'.eps'+body[me.end(3):]

    if '\\gplbacktext' not in body:
        fail("no \\gplbacktext in '%s'; cannot find where the image layer goes"%tex)

    entries=[]
    for n,line in enumerate(open(box),1):
        line=line.strip()
        if not line or line.startswith('#'): continue
        f=line.split()
        stretch=len(f)==6 and f[5]=='stretch'
        if len(f)!=5 and not stretch:
            fail("'%s' line %d: expected 'name xmin ymin xmax ymax "
                 "[stretch]'"%(box,n))
        name=f[0]
        try: x0,y0,x1,y1=(float(v) for v in f[1:5])
        except ValueError: fail("'%s' line %d: non-numeric box"%(box,n))
        if x1<=x0 or y1<=y0:
            fail("'%s' line %d: empty plot box for '%s'"%(box,n,name))
        entries.append((name,x0,y0,x1,y1,stretch))
    if not entries: fail("'%s' is empty: no @gpfig calls were made"%box)

    seen=set()
    puts=[]
    for name,x0,y0,x1,y1,stretch in entries:
        if name in seen:
            fail("image '%s' is placed twice; each needs its own name"%name)
        seen.add(name)
        base=os.path.join(d,name)
        img=base if os.path.exists(base) else base+'.png'
        if not os.path.exists(img):
            fail("image '%s' not found (looked for '%s' and '%s.png').\n"
                 "       Has bitmap_field been run?"%(name,base,base))
        w,h=png_size(img)
        x0,x1=x0*sx,x1*sx
        y0,y1=y0*sy,y1*sy
        bw,bh=x1-x0,y1-y0
        ar_png,ar_box=w/float(h),bw/float(bh)
        if not stretch and abs(ar_png-ar_box)>0.01*ar_box:
            sys.stderr.write(
                "gpfig: warning: '%s' is %dx%d, aspect %.4f, but its plot box\n"
                "       is %.2fx%.2f bp, aspect %.4f. The image will be\n"
                "       stretched. Check the ranges span whole cells.\n"
                %(img,w,h,ar_png,bw,bh,ar_box))
        puts.append("    \\put(%d,%d){\\includegraphics[width=%.4fbp,"
                    "height=%.4fbp]{%s}}%%"%(round(x0/unit),round(y0/unit),
                                             bw,bh,name))

    out=[]
    done=False
    for line in body.split('\n'):
        out.append(line)
        if not done and line.rstrip().endswith('\\gplbacktext'):
            out.append(MARK)
            out.extend(puts)
            done=True
    if not done: fail("could not place the image layer in '%s'"%tex)

    if keep: shutil.copyfile(tex,tex+'.orig')
    tmp=tex+'.tmp'
    with open(tmp,'w') as f: f.write('\n'.join(out))
    os.replace(tmp,tex)
    print("gpfig: placed %d image%s in %s"
          %(len(puts),'' if len(puts)==1 else 's',tex))

if __name__=='__main__': main()
