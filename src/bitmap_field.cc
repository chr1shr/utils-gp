#include <cstdio>
#include <cstdlib>
#include <cstring>

#include "gp_matrix.hh"
#include "gp_pal_defs.hh"

void syntax_message() {
    fputs("Usage: ./bitmap_field [-g <gamma>] [-h] [-l] [-s] [-p <palette>]\n"
          "                      [-d <factor>] [-b <factor>] [-u <upsample>]\n"
          "                      [-n <RRGGBB>] [-z <level>]\n"
          "                      [-c <ilo> <ihi> <jlo> <jhi>]\n"
          "                      <field> <output_png> [<zlo> <zhi>]\n"
          "-d downsamples the data: it averages blocks of field values, and then\n"
          "colors them. -b downsamples the bitmap: it colors every value, and then\n"
          "averages blocks of colors. The factor must divide the grid exactly.\n"
          "-h halves the field's resolution before any cropping, and can be repeated.\n"
          "NaN values are drawn black, or in the hex color given with -n.\n"
          "-z sets the PNG compression level, from 0 (fastest) to 9 (smallest);\n"
          "the default is 6.\n",stderr);
    exit(1);
}

/** Reads a color written as six hexadecimal digits, RRGGBB, optionally
 * preceded by '#'.
 * \param[in] str the string to read.
 * \param[out] col the color, as 0xRRGGBB.
 * \return Whether the string was a valid color. */
bool read_hex_color(const char *str,unsigned int &col) {
    if(*str=='#') str++;
    if(strlen(str)!=6||strspn(str,"0123456789abcdefABCDEF")!=6) return false;
    col=static_cast<unsigned int>(strtoul(str,NULL,16));
    return true;
}

int main(int argc,char **argv) {

    // Check for sufficient command-line arguments
    if(argc<3) syntax_message();

    // Process the command-line options
    float gamma=1.;int ups=1,i=1,p_ind=0,ilo=0,ihi=0,jlo=0,jhi=0,h=0,level=-1,
        dsf=1,dsb=1;
    unsigned int nan_col=0;
    bool stagger=false,power=false,crop=false,logs=false;
    while(i+2<argc) {
        if(strcmp(argv[i],"-g")==0) {
            power=true;gamma=gp_arg_double(argv[i+1]);i+=2;
        } else if(strcmp(argv[i],"-p")==0) {
            p_ind=gp_pal_index(argv[i+1]);
            if(p_ind==-1) {
                fputs("Unknown palette type\n",stderr);
                return 1;
            }
            i+=2;
        } else if(strcmp(argv[i],"-u")==0) {
            ups=gp_arg_int(argv[i+1]);
            if(ups<=0||ups>32) {
                fputs("Error in upsampling factor\n",stderr);
                return 1;
            }
            i+=2;
        } else if(strcmp(argv[i],"-d")==0||strcmp(argv[i],"-b")==0) {
            int k=gp_arg_int(argv[i+1]);
            if(k<=0) {
                fputs("Downsampling factor must be at least 1\n",stderr);
                return 1;
            }
            (argv[i][1]=='d'?dsf:dsb)=k;
            i+=2;
        } else if(strcmp(argv[i],"-z")==0) {
            level=gp_arg_int(argv[i+1]);
            if(level<0||level>9) {
                fputs("PNG compression level should be from 0 to 9\n",stderr);
                return 1;
            }
            i+=2;
        } else if(strcmp(argv[i],"-n")==0) {
            if(!read_hex_color(argv[i+1],nan_col)) {
                fputs("NaN color should be six hex digits, RRGGBB\n",stderr);
                return 1;
            }
            i+=2;
        } else if(strcmp(argv[i],"-l")==0) {
            logs=true;i++;
        } else if(strcmp(argv[i],"-s")==0) {
            stagger=true;
            i++;
        } else if(strcmp(argv[i],"-h")==0) {
            h++;i++;
        } else if(strcmp(argv[i],"-c")==0) {
            crop=true;
            if(i+6>argc) {
                fputs("Not enough arguments for cropping option\n",stderr);
                return 1;
            }
            ilo=gp_arg_int(argv[++i]);ihi=gp_arg_int(argv[++i]);
            jlo=gp_arg_int(argv[++i]);jhi=gp_arg_int(argv[++i]);
            i++;
            if(ilo<0) {fprintf(stderr,"ilo mapped from %d to 0\n",ilo);ilo=0;}
            if(jlo<0) {fprintf(stderr,"jlo mapped from %d to 0\n",jlo);jlo=0;}
        } else break;
    }

    // Check for the correct number of command-line arguments
    if(argc!=i+4&&argc!=i+2) syntax_message();
    if(dsb>1&&ups>1) {
        fputs("The -b and -u options can't be used together\n",stderr);
        return 1;
    }
    if(stagger&&ups==1) fputs("Warning: -s has no effect without -u\n",stderr);

    // Read in the field and apply any halving of the resolution
    gp_matrix gp(argv[i]);
    gp.nan_col=nan_col;gp.png_level=level;
    while(h>0) {gp.half_downsample();h--;}

    // Apply cropping, downsampling of the data, and the power transform if needed
    if(crop) {
        if(ihi>gp.m) {fprintf(stderr,"ihi mapped from %d to %d\n",ihi,gp.m);ihi=gp.m;}
        if(jhi>gp.n) {fprintf(stderr,"jhi mapped from %d to %d\n",jhi,gp.n);jhi=gp.n;}
        if(ilo>=ihi||jlo>=jhi) {
            fprintf(stderr,"Crop range [%d,%d) x [%d,%d) is empty\n",ilo,ihi,jlo,jhi);
            return 1;
        }
        gp.crop(ilo,ihi,jlo,jhi);
    }
    gp.downsample(dsf);
    if(power) gp.power(gamma);

    // Any transform is applied before the colour limits are used, so limits
    // given on the command line are in transformed units. That is how -g has
    // always behaved and -l follows it.
    if(logs) gp.logarithm();

    // Calculate the z scale, or use the specified values
    float zlo,zhi;
    if(argc==i+4) zlo=gp_arg_double(argv[i+2]),zhi=gp_arg_double(argv[i+3]);
    else {
        gp.field_range(zlo,zhi,true);
        printf("%g %g\n",zlo,zhi);
    }

    // Output the bitmap
    if(dsb>1) gp.output_bitmap_downsample(argv[i+1],dsb,zlo,zhi,p_ind);
    else if(ups>1) gp.output_bitmap_upsample(argv[i+1],ups,stagger,zlo,zhi,p_ind);
    else gp.output_bitmap(argv[i+1],zlo,zhi,p_ind);
}
