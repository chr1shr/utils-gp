#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>

#include "gp_matrix.hh"

void syntax_error() {
    fputs("Error processing command-line arguments\n",stderr);
    exit(1);
}

int main(int argc,char **argv) {

    // Check for the correct number of command-line arguments
    if(argc<2) {
        fputs("Usage: ./gpm_extrema [opts] <input_field>\n\n"
              "Calculates the extremal values of a Gnuplot matrix field\n\n"
              "Options:\n"
              "-c <phi_field>      Clean field using a level set\n"
              "-r                  Reverse direction of cleaning\n",stderr);
        return 1;
    }
    bool reverse=false;
    char **ap,**ape=argv+argc-1,*clean=NULL;
    float vmin=0,vmax=0;

    // Process command-line options
    for(ap=argv+1;ap<ape;ap++) {
        if(strcmp("-c",*ap)==0) {
            clean=*(++ap);if(ap==ape) syntax_error();
        } else if(strcmp("-r",*ap)==0) reverse=true;
        else {
            fprintf(stderr,"gpm_extrema: unrecognized option \"%s\"\n",*ap);
            return 1;
        }
    }

    // Open input file and levelset file
    gp_matrix fld(*(ap++));

    // If a level set is given, then only count points where it is negative
    // (or positive, if reversed), by setting the others to NaN
    if(clean!=NULL) {
        gp_matrix phi(clean);
        float *pv=new float[fld.mn];
        if(!fld.phi_values(phi,pv)) {
            fprintf(stderr,"Field dimensions (%d,%d) don't agree with phi dimensions (%d,%d)\n"
                    ,fld.m,fld.n,phi.m,phi.n);
            return 1;
        }
        for(int i=0;i<fld.mn;i++) if(!(reverse?pv[i]>0:pv[i]<0))
            fld.f[i]=std::numeric_limits<float>::quiet_NaN();
        delete [] pv;
    }

    // Find the extrema, which skips NaN values. If every value is NaN, then
    // there are no valid grid points.
    fld.field_range(vmin,vmax);
    if(gp_isnan(vmin)) {
        fputs("No valid gridpoints found\n",stderr);
        return 1;
    }

    // Output the extremal values
    printf("%g %g\n",vmin,vmax);
}
