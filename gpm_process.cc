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
    if(argc<3) {
        fputs("Usage: ./gpm_process [opts] <input_field> <output_field>\n\n"
              "Carries out several operations on Gnuplot matrix fields\n\n"
              "Options:\n"
              "-c <phi_field>      Clean field using a level set\n"
              "-p                  Project field to have zero mean\n"
              "-r                  Reverse direction of cleaning\n"
              "-n                  Use NaN to clean instead of zero\n"
              "-k x0 x1 y0 y1      Crop to dimensions [x0:x1] [y0:y1]\n"
              "-s                  Stepped output\n",stderr);
        return 1;
    }
    bool reverse=false,stepped=false,crop=false,project=false;
    char **ap,**ape=argv+argc-2,*clean=NULL;
    float val=0,x0=0.,x1=1.,y0=0.,y1=1.;

    // Process command-line options
    for(ap=argv+1;ap<ape;ap++) {
        if(strcmp("-c",*ap)==0) {
            clean=*(++ap);if(ap==ape) syntax_error();
        } else if(strcmp("-n",*ap)==0) val=std::numeric_limits<float>::quiet_NaN();
        else if(strcmp("-p",*ap)==0) project=true;
        else if(strcmp("-r",*ap)==0) reverse=true;
        else if(strcmp("-k",*ap)==0) {
            if(ap+4>=ape) syntax_error(); // Possibly slighty dodgy
            x0=gp_arg_double(*(++ap));x1=gp_arg_double(*(++ap));
            y0=gp_arg_double(*(++ap));y1=gp_arg_double(*(++ap));
            crop=true;
        } else if(strcmp("-s",*ap)==0) stepped=true;
        else {
            fprintf(stderr,"gpm_process: unrecognized option \"%s\"\n",*ap);
            return 1;
        }
    }

    // Open input file and levelset file
    gp_matrix fld(*(ap++));

    // Project field to have zero mean if requested
    if(project) fld.zero_project();

    // Clean the field where the level set function is positive (or
    // negative, if reversed)
    if(clean!=NULL) {
        gp_matrix phi(clean);
        float *pv=new float[fld.mn];
        if(!fld.phi_values(phi,pv)) {
            fprintf(stderr,"Field dimensions (%d,%d) don't agree with phi dimensions (%d,%d)\n"
                    ,fld.m,fld.n,phi.m,phi.n);
            return 1;
        }
        for(int i=0;i<fld.mn;i++) if(reverse?pv[i]<0:pv[i]>0) fld.f[i]=val;
        delete [] pv;
    }

    // Crop the field to the requested coordinate ranges if necessary, and
    // output the field in either regular or stepped form
    gp_matrix *out=crop?new gp_matrix(fld,x0,x1,y0,y1):&fld;
    bool to_stdout=strcmp(*ap,"-")==0;
    FILE *fp=to_stdout?stdout:gp_safe_fopen(*ap,"wb");
    stepped?out->output_stepped(fp):out->output(fp);
    if(to_stdout) fflush(stdout);
    else fclose(fp);
    if(crop) delete out;
}
