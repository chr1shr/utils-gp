#include <cstdio>
#include <cstdlib>
#include <cstring>

#include "gp_matrix.hh"
#include "gp_pal_defs.hh"
#include "gp_palette.hh"

void syntax_message() {
    fputs("Usage: ./gpp_info list\n"
          "       ./gpp_info gnu <palette> [gamma]\n"
          "       ./gpp_info txt <palette> [gamma]\n\n"
          "With a gamma, the color at position t is the palette's color at t^gamma,\n"
          "as in colorbar and bitmap_field -g.\n",stderr);
    exit(1);
}

int main(int argc,char **argv) {

	// Check for at least one command-line argument
	if(argc<2) syntax_message();

    // Check for the command to list the palettes
    if(strcmp(argv[1],"list")==0) {
        if(argc!=2) syntax_message();
        gp_list_palettes(stdout);
        gp_safe_fclose(stdout);
        return 0;
    }

    // Check the either Gnuplot or text output is requested
    if(argc!=3&&argc!=4) syntax_message();
    bool gnu;
    if(strcmp(argv[1],"gnu")==0) gnu=true;
    else if(strcmp(argv[1],"txt")==0) gnu=false;
    else syntax_message();

	// Find the palette type
    int p_ind=gp_pal_index(argv[2]);
    if(p_ind==-1) {
        fputs("Unknown palette type; available palettes are:\n\n",stderr);
        gp_list_palettes(stderr);
        return 1;
    }

    // Read the gamma value if specified, with the same limits as colorbar
    double gamma=1.;
    if(argc==4) {
        gamma=gp_arg_double(argv[3]);
        if(gamma<=0||gamma>1e6) {
            fputs("Gamma value is outside a typical range\n",stderr);
            return 1;
        }
    }

    // Output the palette in the requested format
    gnu?gp_pals[p_ind].output_gnuplot(stdout,gamma)
       :gp_pals[p_ind].output_text(stdout,gamma);
    gp_safe_fclose(stdout);
}
