#include <cstdio>
#include <cstdlib>
#include <cstring>

#include "gp_matrix.hh"

void syntax_error() {
    fputs("Usage: ./output_text <in_file> <out_file|->\n",stderr);
    exit(1);
}

int main(int argc,char **argv) {

    // Check for the correct number of command line arguments
    if(argc!=3) syntax_error();

    // Read the input file, and open the output file, or use the standard
    // output if it is "-"
    gp_matrix gp(argv[1]);
    bool to_stdout=strcmp(argv[2],"-")==0;
    FILE *fp=to_stdout?stdout:gp_safe_fopen(argv[2],"w");

    // Write the field values, one grid row per line
    int i,j;
    for(j=0;j<gp.n;j++) {
        for(i=0;i<gp.m-1;i++) {
            fprintf(fp,"%g ",gp.f[i+gp.m*j]);
        }
        fprintf(fp,"%g\n",gp.f[gp.m-1+gp.m*j]);
    }
    if(to_stdout) fflush(stdout);
    else fclose(fp);
}
