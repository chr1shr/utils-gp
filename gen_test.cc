#include <cstdio>
#include <cmath>
#include <cerrno>
#include <sys/types.h>
#include <sys/stat.h>

#include "gp_matrix.hh"

/** Fills a field with the waves pattern.
 * \param[in] fld the field to fill.
 * \param[in] ph a phase that moves the waves along; zero gives the pattern in
 *               waves.fe. */
static void waves(gp_matrix &fld,double ph) {
    float *xp,*yp,*fp=fld.f,x,y;
    for(yp=fld.y;yp<fld.y+fld.n;yp++) {
        y=*yp;
        for(xp=fld.x;xp<fld.x+fld.m;xp++,fp++)
            x=*xp,
            *fp=sin((y+exp(2*x)+0.4*sin(20*y+exp(2.5*x)))*5+ph)
               +0.3*cos(40*x*y+ph);
    }
}

/** Fills a field with a level set whose zero contour is a superellipse,
 * (x-cx)^4+(y-cy)^4=r^4.
 * \param[in] fld the field to fill.
 * \param[in] (cx,cy) the center of the superellipse.
 * \param[in] r its radius. */
static void sellipse(gp_matrix &fld,double cx,double cy,double r) {
    float *xp,*yp,*fp=fld.f,x,y;
    for(yp=fld.y;yp<fld.y+fld.n;yp++) {
        y=*yp-cy;y*=y;y*=y;
        for(xp=fld.x;xp<fld.x+fld.m;xp++,fp++)
            x=*xp-cx,x*=x,x*=x,
            *fp=sqrt(sqrt(x+y))-r;
    }
}

int main(int argc,char **argv) {

    // Check for the correct number of command-line arguments
    if(argc<2||argc>3) {
        fputs("Usage: ./gen_test <grid_size> [<frames>]\n\n"
              "With one argument, writes waves.fe and sellipse.fe. With a\n"
              "number of frames, writes a sequence of moving fields into the\n"
              "directory waves.odr instead: waves.<k> and sellipse.<k> for\n"
              "k=0,1,...,<frames>-1.\n",stderr);
        return 1;
    }

    // Read in the grid resolution and check it is in a reasonable range. The
    // upper limit is the largest size whose square fits in an int.
    int m=gp_arg_int(argv[1]);
    if(m<2||m>46340) {
        fputs("Grid size out of range\n",stderr);
        return 1;
    }

    // Create the Gnuplot matrix class with the given grid resolution, and set
    // the coordinate ranges
    gp_matrix fld(m,m);
    double s=0.5/m;
    fld.set_coordinate_ranges(s,1-s,s,1-s);

    // With one argument, output the static waves and superellipse fields
    if(argc==2) {
        waves(fld,0);
        fld.output("waves.fe");
        sellipse(fld,0.5,0.5,0.4);
        fld.output("sellipse.fe");
        return 0;
    }

    // Otherwise, make the output directory for the sequence of frames
    int frames=gp_arg_int(argv[2]);
    if(frames<1||frames>100000) {
        fputs("Number of frames out of range\n",stderr);
        return 1;
    }
    if(mkdir("waves.odr",S_IRWXU|S_IRWXG|S_IROTH|S_IXOTH)!=0&&errno!=EEXIST) {
        fputs("Can't create the directory waves.odr\n",stderr);
        return 1;
    }

    // Output each frame. Over the sequence, the waves move through one period
    // and the superellipse moves once around a circle, so that the movie
    // loops smoothly.
    const double tpi=6.2831853071795864769;
    char buf[48];
    for(int k=0;k<frames;k++) {
        double th=tpi*k/frames;
        waves(fld,-th);
        sprintf(buf,"waves.odr/waves.%d",k);
        fld.output(buf);
        sellipse(fld,0.5+0.15*cos(th),0.5+0.15*sin(th),0.3);
        sprintf(buf,"waves.odr/sellipse.%d",k);
        fld.output(buf);
    }
}
