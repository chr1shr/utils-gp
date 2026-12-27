#include "gp_matrix.hh"
#include "gp_palette.hh"
#include "gp_pal_defs.hh"

#include <cerrno>
#include <climits>
#include <cstring>
#include <limits>
#include <vector>

/** Initializes a gp_matrix class from a file in Gnuplot matrix binary format,
 * setting up the memory to match the file geometry.
 * \param[in] filename the file name to read. */
gp_matrix::gp_matrix(const char *filename) : nan_col(0), png_level(-1), bin_contours(false), s(NULL) {
    FILE *fp=gp_safe_fopen(filename,"rb");

    // Read in the grid size, which must be a whole number from 1 to 2^24,
    // the largest integer that a float holds exactly. Anything else, such as a
    // negative or NaN value, means that this is not a binary matrix file.
    float q[1];
    if(fread(q,sizeof(float),1,fp)!=1) fatal_error("Can't read header",2);
    if(!(*q>=1&&*q<=16777216&&*q==float(int(*q))))
        fatal_error("Invalid grid size in header",2);
    m=int(*q);

    // Read x information
    x=new float[m];
    general_read(x,m,fp);

    // Read field information into dynamically extended memory. The file
    // must end exactly at the end of a row.
    std::vector<float*> ft;
    size_t k;
    n=0;
    ft.push_back(new float[m+1]);
    while((k=fread(ft[n],sizeof(float),m+1,fp))==size_t(m+1)) {
        ft.push_back(new float[m+1]);n++;
        if(n>INT_MAX/m) fatal_error("Grid too large",3);
    }
    if(k!=0) fatal_error("File ends partway through a row",3);
    if(n==0||!feof(fp)) fatal_error("File input error",3);
    fclose(fp);

    // Assemble y and f arrays
    int i,j;
    y=new float[n];
    f=new float[mn=m*n];float *fpp=f;
    for(j=0;j<n;j++) {
        y[j]=*ft[j];
        for(i=1;i<=m;i++) *(fpp++)=ft[j][i];
    }

    // Set spacings
    set_spacings();

    // Clear the temporary memory
    for(i=n;i>=0;i--) delete [] ft[i];
}

/** Initializes a gp_matrix class, setting up the memory with specific
 * dimensions, but not filling in any data.
 * \param[in] (m_,n_) the grid dimensions. */
gp_matrix::gp_matrix(int m_,int n_) : s(NULL) {
    m=m_;n=n_;allocate();
}

/** Initializes a gp_matrix class as a copy of another gp_matrix class,
 * with its own copies of the coordinates and field values.
 * \param[in] gp a reference to the other gp_matrix class. */
gp_matrix::gp_matrix(const gp_matrix &gp) : s(NULL) {
    m=gp.m;n=gp.n;allocate();
    memcpy(x,gp.x,m*sizeof(float));
    memcpy(y,gp.y,n*sizeof(float));
    memcpy(f,gp.f,mn*sizeof(float));
    dx=gp.dx;dy=gp.dy;xsp=gp.xsp;ysp=gp.ysp;
    nan_col=gp.nan_col;png_level=gp.png_level;bin_contours=gp.bin_contours;
}

/** Initializes a gp_matrix class as a cropped part of another gp_matrix.
 * \param[in] gp the existing gp_matrix to consider.
 * \param[in] (xmin,xmax) the x range to crop to.
 * \param[in] (ymin,ymax) the y range to crop to. */
gp_matrix::gp_matrix(gp_matrix &gp,float xmin,float xmax,float ymin,float ymax) : s(NULL) {

    // Check that the ranges are in order and overlap the grid; otherwise the
    // searches below would start past the end of the coordinate arrays
    if(!(xmin<=xmax&&ymin<=ymax)) fatal_error("Crop range is reversed or invalid",1);
    if(xmin>gp.x[gp.m-1]||xmax<*gp.x||ymin>gp.y[gp.n-1]||ymax<*gp.y)
        fatal_error("Crop range lies outside the grid",1);

    // Find indices
    int ai=bisection_search(gp.x,xmin,0,gp.m-1),
        bi=bisection_search(gp.x,xmax,ai,gp.m-1),
        aj=bisection_search(gp.y,ymin,0,gp.n-1),
        bj=bisection_search(gp.y,ymax,aj,gp.n-1),i,j;

    // Extend to include crossover gridpoints
    ai=ai>0?ai-1:0;bi=bi<gp.m?bi+1:gp.m;
    aj=aj>0?aj-1:0;bj=bj<gp.n?bj+1:gp.n;

    // Compute dimensions and check that they are valid
    m=bi-ai;n=bj-aj;
    if(m<=0||n<=0) fatal_error("Crop dimensions invalid",1);
    allocate();

    // Fill in x and y arrays
    float *p=x,*p2,*p3;
    for(i=ai;i<bi;i++) *(p++)=gp.x[i];
    for(p=y,j=aj;j<bj;j++) *(p++)=gp.y[j];

    // Fill in the data, and set the grid spacings from the new coordinates
    for(p=f,j=aj;j<bj;j++) for(p2=gp.f+j*gp.m+ai,p3=p2+m;p2<p3;) *(p++)=*(p2++);
    set_spacings();
}

/** Sets x and y coordinate arrays to uniformly cover ranges.
 * \param[in] (ax,bx) the x-coordinate range.
 * \param[in] (ay,by) the y-coordinate range. */
void gp_matrix::set_coordinate_ranges(double ax,double bx,double ay,double by) {

    // Set coordinate arrays. Work internally with double precision for higher
    // accuracy, even though the x and y arrays will only be stored in single
    // precision. A direction with a single grid point is placed at the lower
    // end of its range.
    double ddx=m>1?(bx-ax)/(m-1):0,ddy=n>1?(by-ay)/(n-1):0;
    for(int i=0;i<m;i++) x[i]=ax+i*ddx;
    for(int j=0;j<n;j++) y[j]=ay+j*ddy;

    // Set grid spacing constants, which are zero where the spacing is
    // undefined
    dx=ddx;dy=ddy;
    xsp=m>1?1./ddx:0;ysp=n>1?1./ddy:0;
}

/** Uses a bisection search to find the position in an ordered array where a
 * given number is located.
 * \param[in] q an array to search through.
 * \param[in] t the value to search for.
 * \param[in] (lo,hi) the lower and upper bounding indexes in the array to
 *                    start the search from.
 * \return The position the given value. */
int gp_matrix::bisection_search(const float *q,float t,int lo,int hi) {
    if(q[lo]>=t) return lo;
    if(q[hi]<t) return hi+1;
    int d=hi-lo,e;
    while(d>1) {
        e=lo+(d>>1);
        (q[e]<t?lo:hi)=e;
        d=hi-lo;
    }
    return hi;
}

/** The gp_matrix destructor frees the dynamically allocated memory. */
gp_matrix::~gp_matrix() {
    delete [] f;
    delete [] y;
    delete [] x;
}

/** Allocates the x, y, and field arrays within the class. The grid spacings
 * are set to zero, since the coordinates are not known yet, and the NaN color
 * is set to black. */
void gp_matrix::allocate() {
    if(m<1||n<1||m>INT_MAX/n) fatal_error("Grid dimensions invalid",1);
    x=new float[m];
    y=new float[n];
    f=new float[mn=m*n];
    dx=dy=xsp=ysp=0;
    nan_col=0;png_level=-1;bin_contours=false;
}

/** Sets the grid spacings and their reciprocals from the coordinate arrays,
 * assuming that the coordinates are equally spaced. In a direction with a
 * single grid point the spacing is undefined, and both are set to zero. */
void gp_matrix::set_spacings() {
    if(m>1) {dx=(x[m-1]-*x)/(m-1);xsp=1/dx;} else dx=xsp=0;
    if(n>1) {dy=(y[n-1]-*y)/(n-1);ysp=1/dy;} else dy=ysp=0;
}

/** Reads in data from a file in Gnuplot matrix binary format. If the
 * dimensions of the file do not match the values of m and n, then an error is
 * given.
 * \param[in] filename the file name to read. */
void gp_matrix::read(const char *filename) {
    FILE *fp=gp_safe_fopen(filename,"rb");

    // Read in the horizontal grid size and check that it agrees with the
    // current class allocation. Since m is at most 2^24, float(m) is exact,
    // and a NaN or fractional header fails the test.
    float q[1];
    if(fread(q,sizeof(float),1,fp)!=1) fatal_error("Can't read header",2);
    if(*q!=float(m)) fatal_error("Size mismatch",6);

    // Read x information
    general_read(x,m,fp);

    // Read in y and field information
    float *yp=y,*fpp=f;
    while(yp<y+n){
        general_read(yp,1,fp);
        general_read(fpp,m,fp);
        yp++;fpp+=m;
    }

    // Check that there are no further rows
    if(fread(q,sizeof(float),1,fp)!=0) fatal_error("Size mismatch",6);
    fclose(fp);

    // Set spacings
    set_spacings();
}

/** Transforms the field by taking the power of each value to a given exponent,
 * keeping its sign: a negative value v becomes -|v|^gamma.
 * \param[in] gamma the exponent to use. */
void gp_matrix::power(float gamma) {
    for(float *fp=f,*fe=f+mn;fp<fe;fp++) *fp=*fp<0?-pow(-*fp,gamma):pow(*fp,gamma);
}

/** Replaces the field by its natural logarithm, which suits a positive field
 * with a long tail, such as a density: it gives the same weight to a halving
 * as to a doubling, and stops a narrow peak taking most of the colour range.
 * Values that are not positive have no logarithm, so they are counted and
 * reported rather than quietly turned into infinities. NaN values are left as
 * they are, since they mark cells that have been cleaned away. */
void gp_matrix::logarithm() {
    int bad=0;
    float lo=0;
    for(float *fp=f,*fe=f+mn;fp<fe;fp++) if(*fp>0&&(lo==0||*fp<lo)) lo=*fp;
    if(lo==0) fatal_error("Can't take the logarithm: the field has no positive values",1);
    for(float *fp=f,*fe=f+mn;fp<fe;fp++) {
        if(*fp>0) *fp=log(*fp);
        else if(!gp_isnan(*fp)) {bad++;*fp=log(lo);}
    }
    if(bad>0) fprintf(stderr,"Logarithm: %d of %d values were not positive "
                      "and have been set to the smallest positive value, %g\n",
                      bad,mn,lo);
}

/** Crops the field values to a smaller rectangle.
 * \param[in] (ilo,ihi) the horizontal indices to crop at (lower inclusive,
 *                      upper exclusive).
 * \param[in] (jlo,jhi) the vertical indices to crop at (lower inclusive, upper
 *                      exclusive). */
void gp_matrix::crop(int ilo,int ihi,int jlo,int jhi) {
    if(ilo<0||jlo<0||ihi>m||jhi>n||ilo>=ihi||jlo>=jhi)
        fatal_error("Crop indices invalid",1);

    // Allocate memory for the cropped field and coordinate ranges
    int m_=ihi-ilo;n=jhi-jlo;mn=m_*n;
    float *x_=new float[m_],*y_=new float[n],*f_=new float[mn];

    // Copy the required part of the coordinate ranges
    memcpy(x_,x+ilo,m_*sizeof(float));
    memcpy(y_,y+jlo,n*sizeof(float));

    // Copy the field values
    for(float *fp=f_,*fs=f+ilo+m*jlo;fp<f_+mn;fp+=m_,fs+=m) memcpy(fp,fs,m_*sizeof(float));

    // Delete memory and update values
    delete [] f;delete [] y;delete [] x;
    m=m_;x=x_;y=y_;f=f_;
    set_spacings();
}

/** Projects the field values to have zero mean. The mean is computed as in
 * average, ignoring NaN values, which are left as they are. */
void gp_matrix::zero_project() {
    float av=average();
    for(float *fp=f,*fe=f+mn;fp<fe;fp++) *fp-=av;
}

/** Outputs the data in the Gnuplot matrix binary format.
 * \param[in] fp the file handle to write to. */
void gp_matrix::output(FILE *fp) {
    float mf[1];*mf=float(m);

    // Output the size and x coordinates
    fwrite(mf,sizeof(float),1,fp);
    fwrite(x,sizeof(float),m,fp);

    // Output the y coordinate and field values
    for(int i=0;i<n;i++) {
        fwrite(y+i,sizeof(float),1,fp);
        fwrite(f+m*i,sizeof(float),m,fp);
    }
}

/** Outputs a double-resolution file where each grid point is converted into a
 * rectangular step.
 * \param[in] fp the file handle to write to. */
void gp_matrix::output_stepped(FILE *fp) {
    if(m<2||n<2) fatal_error("Stepped output needs at least two grid points in each direction",1);
    int i,j,dm=(m<<1)+1;
    float v,*tmp=new float[dm],*tp=tmp;

    // Output the size and x coordinates
    *(tp++)=float(m<<1);
    *(tp++)=*x*1.5-x[1]*0.5;
    for(i=0;i<m-1;i++) {
        v=0.5*(x[i]+x[i+1]);
        *(tp++)=v;*(tp++)=v;
    }
    *(tp++)=x[m-1]*1.5-x[m-2]*0.5;
    fwrite(tmp,sizeof(float),dm,fp);

    // Output the y coordinates and field values
    for(j=0;j<n;j++) {
        *tmp=0.5*(j==0?*y*3-y[1]:y[j-1]+y[j]);
        tp=tmp+1;
        for(i=0;i<m;i++) {*(tp++)=f[j*m+i];*(tp++)=f[j*m+i];}
        fwrite(tmp,sizeof(float),dm,fp);
        *tmp=0.5*(j==n-1?3*y[n-1]-y[n-2]:y[j]+y[j+1]);
        fwrite(tmp,sizeof(float),dm,fp);
    }
    delete [] tmp;
}

/** Returns a bilinear interpolation of the field at a given location.
 * \param[in] (xi,yi) the position in terms of the integer grid indices at
 *                    which to carry out the interpolation.
 * \return The interpolated value. */
float gp_matrix::field_lp_int(float xi,float yi) {

    // Determine which grid square to consider. In a direction with a single
    // grid point, the offset to the neighboring point is zero.
    int i=interval(xi,m),j=interval(yi,n),di=m>1?1:0,dj=n>1?m:0;

    // Carry out the bilinear interpolation in the square
    float *fp=f+(i+m*j);
    return (1-yi)*((1-xi)*(*fp)+xi*fp[di])+yi*((1-xi)*fp[dj]+xi*fp[dj+di]);
}

/** Calculates an x-transect of the field values.
 * \param[in] ys the y position of the transect.
 * \param[in] xt a pointer in which to store the field values. */
void gp_matrix::x_transect(float ys,float *xt) {

    // Determine which rows of the field values to consider
    ys-=*y;ys*=ysp;
    int j=interval(ys,n),dj=n>1?m:0;

    // Carry out linear interpolation of the field values
    float *fp=f+m*j,*xp=xt;
    while(xp<xt+m) {
        *(xp++)=*fp*(1-ys)+fp[dj]*ys;
        fp++;
    }
}

/** Calculates a y-transect of the field values.
 * \param[in] xs the x position of the transect.
 * \param[in] yt a pointer in which to store the field values. */
void gp_matrix::y_transect(float xs,float *yt) {

    // Determine which columns of the field values to consider
    xs-=*x;xs*=xsp;
    int i=interval(xs,m),di=m>1?1:0;

    // Carry out linear interpolation of the field values
    float *fp=f+i,*yp=yt;
    while(yp<yt+n) {
        *(yp++)=*fp*(1-xs)+fp[di]*xs;
        fp+=m;
    }
}

/** Calculates the field extrema along a y-transect.
 * \param[in] xs the x position of the transect.
 * \param[out] (fmin,fmax) the minimum and maximum field values. */
void gp_matrix::y_extrema(float xs,float &fmin,float &fmax) {

    // Determine which columns of the field to consider
    xs-=*x;xs*=xsp;
    int i=interval(xs,m),di=m>1?1:0;

    // Determine the minimum and maximum of the interpolated field values,
    // starting from the bottom row
    float *fp=f+i,fv;
    fmin=fmax=*fp*(1-xs)+fp[di]*xs;
    for(fp+=m;fp<f+mn;fp+=m) {
        fv=*fp*(1-xs)+fp[di]*xs;
        if(fv>fmax) fmax=fv;
        if(fv<fmin) fmin=fv;
    }
}

/** Calculates the average field value on a circle.
 * \param[in] (xc,yc) the center of the circle.
 * \param[in] r the radius of the circle.
 * \return The average value. */
float gp_matrix::circle_average(double xc,double yc,double r) {
    double mi,mx;
    return circle_average(xc,yc,r,mi,mx);
}

/** Calculates the average field value on a circle, also storing the minimum and
 * maximum of the sampled values.
 * \param[in] (xc,yc) the center of the circle.
 * \param[in] r the radius of the circle.
 * \param[out] (mi,mx) the minimum and maximum of the sampled values.
 * \return The average value. */
float gp_matrix::circle_average(double xc,double yc,double r,double &mi,double &mx) {
    const int sam=200;
    const double tpi=6.283185307179586476925286766559,h=tpi/sam;
    double th,av=field_lp(xc+r,yc),va;mi=mx=av;
    for(th=h;th<tpi-0.5*h;th+=h) {
        va=field_lp(xc+r*cos(th),yc+r*sin(th));
        av+=va;
        if(va<mi) mi=va;
        if(va>mx) mx=va;
    }
    return av/sam;
}

/** Calculates the x coordinate of a contour along a horizontal edge.
 * \param[in] (i,j) the grid location to consider.
 * \param[in] h the contour value to consider.
 * \return The x coordinate. */
float gp_matrix::xsep(int i,int j,float h) {
    int ij=i+m*j;
    float df=f[ij]-f[ij+1];
    df=fabs(df)<1e-10?0.5:(f[ij]-h)/df;
    return x[i+1]+(x[i]-x[i+1])*(1-df);
}

/** Calculates the y coordinate of a contour along a vertical edge.
 * \param[in] (i,j) the grid location to consider.
 * \param[in] h the contour value to consider.
 * \return The y coordinate. */
float gp_matrix::ysep(int i,int j,float h) {
    int ij=i+m*j;
    float df=f[ij]-f[ij+m];
    df=fabs(df)<1e-10?0.5:(f[ij]-h)/df;
    return y[j+1]+(y[j]-y[j+1])*(1-df);
}

/** Moves along a contour by one step.
 * \param[in] (i,j) the current grid location.
 * \param[in] vert a boolean value determining whether to start on vertical
 *                 edge.
 * \param[in] back whether to move in the reverse direction.
 * \param[in] rem whether to remove the contour information. */
bool gp_matrix::move(int &i,int &j,bool &vert,bool &back,bool rem) {

    // Loop through the different cases
    if(vert) {
        if(back) {
            i--;
            if(oob(i,j)) {i++;return false;}
            int &v=s[i+m*j];
            switch(v) {
                case 2: vert=false;if(rem) v=0;return true;
                case 3: if(rem) v=0;return true;
                case 7: vert=false;back=false;j++;if(rem) v=0;return true;
                case 6: vert=false;if(rem) v=4;return true;
                case 8: vert=false;back=false;j++;if(rem) v=1;return true;
                default: i++; return false;
            }
        } else {
            if(oob(i,j)) return false;
            int &v=s[i+m*j];
            switch(v) {
                case 1: vert=false;back=true;if(rem) v=0;return true;
                case 3: if(rem) v=0;i++;return true;
                case 4: vert=false;j++;if(rem) v=0;return true;
                case 6: vert=false;j++;if(rem) v=2;return true;
                case 8: vert=false;back=true;if(rem) v=7;return true;
                default: return false;
            }
        }
    } else {
        if(back) {
            j--;
            if(oob(i,j)) {j++;return false;}
            int &v=s[i+m*j];
            switch(v) {
                case 4: vert=true;if(rem) v=0;return true;
                case 5: if(rem) v=0;return true;
                case 6: vert=true;if(rem) v=2;return true;
                case 7: vert=true;back=false;if(rem) v=0;i++;return true;
                case 8: vert=true;back=false;if(rem) v=1;i++;return true;
                default: j++;return false;
            }
        } else {
            if(oob(i,j)) return false;
            int &v=s[i+m*j];
            switch(v) {
                case 1: vert=true;back=true;if(rem) v=0;return true;
                case 2: vert=true;if(rem) v=0;i++;return true;
                case 5: if(rem) v=0;j++;return true;
                case 6: vert=true;if(rem) v=4;i++;return true;
                case 8: vert=true;back=true;if(rem) v=7;return true;
                default: return false;
            }
        }
    }
}

/** Traces out a single contour as a contiguous path.
 * \param[in] (i,j) the starting location to consider.
 * \param[in] vert a boolean value determining whether to start on vertical
 *                 edge.
 * \param[in] fp a file handle to write to.
 * \param[in] h the contour value to consider. */
void gp_matrix::trace_path(int i,int j,bool vert,FILE *fp,float h) {
    int ii=i,jj=j;bool back=true,vvert=vert;

    // Move to one end of the contour (or stop if an entire loop is found)
    while(move(i,j,vert,back,false)) {
        if(i==ii&&j==jj&&vert==vvert) break;}
    back=!back;

    // Trace over the contour and output the positions to a file
    do print_pos(fp,i,j,vert,h);while(move(i,j,vert,back,true));
    end_segment(fp);
}

/** Traces out a single contour as a contiguous path.
 * \param[in] (i,j) the starting location to consider.
 * \param[in] vert a boolean value determining whether to start on vertical
 *                 edge.
 * \param[in] fp a file handle to write to.
 * \param[in] h the contour value to consider.
 * \param[in] phi a level set function in a gp_matrix class. */
void gp_matrix::trace_path(int i,int j,bool vert,FILE *fp,float h,gp_matrix &phi) {
    int ii=i,jj=j;bool back=true,vvert=vert;

    // Move to one end of the contour (or stop if an entire loop is found)
    while(move(i,j,vert,back,false)) {

        // Search for case when a loop is found
        if(i==ii&&j==jj&&vert==vvert) {

            // If possible, find a point on the loop that is outside the level
            // set, to avoid putting the break in the circular contour at a
            // visible location
            while(move(i,j,vert,back,false)) {
                if(pval(i,j,vert,h,phi)>0) break;
                if(i==ii&&j==jj&&vert==vvert) break;
            }
            break;
        }
    }
    back=!back;

    // Print the first point of the path if it is inside the level set
    ii=i;jj=j;vvert=vert;
    double pp=pval(i,j,vert,h,phi),p=1;
    if(pp<0) print_pos(fp,i,j,vert,h);

    // Trace out the contour
    while(move(i,j,vert,back,true)) {
        p=pval(i,j,vert,h,phi);

        // If the level set switches sign over this segment, then add a point
        // to the file at the switching point
        if((pp<0&&p>=0)||(p<0&&pp>=0)) {
            double x2,y2,x3,y3,z=pp/(pp-p),fz=1-z;
            pos(x2,y2,ii,jj,vvert,h);
            pos(x3,y3,i,j,vert,h);
            put_point(fp,x2*fz+x3*z,y2*fz+y3*z);
            if(pp<0) end_segment(fp);
        }

        // If the point is inside the level set, then print it
        if(p<0) print_pos(fp,i,j,vert,h);
        ii=i;jj=j;vvert=vert;pp=p;
    }

    // If a contour was being printed, then add a newline to finish it
    if(p<0) end_segment(fp);
}

/** Outputs the contours of the field, tracing out each contour as a contiguous
 * line for plotting in Gnuplot, and optionally removing parts of the contours
 * in regions where a given level set function is positive.
 * \param[in] hm a pointer to an array of contour values to consider.
 * \param[in] hc the number of elements in the array.
 * \param[in] phi a pointer to the level set function, or NULL to output the
 *                complete contours.
 * \param[in] fp the file handle to write to. */
void gp_matrix::contours(float *hm,int hc,gp_matrix *phi,FILE *fp) {
    s=new int[mn];
    int i,j,l;

    // If multiple contours are requested, then compute the field limits to
    // skip any that lie outside them
    float zlo,zhi;
    if(hc>1) field_range(zlo,zhi);
    else {zhi=std::numeric_limits<float>::max();zlo=-zhi;}

    // Loop over the required contours
    for(float *hp=hm;hp<hm+hc;hp++) {
        float h=*hp;

        // Skip if out of range
        if(h<zlo||h>zhi) continue;

        // Set up block indicators
        block_indicators(h);

        // Output contours
        for(j=0;j<n-1;j++) for(i=0;i<m-1;i++) {
            l=s[i+m*j];
            if(l==1||l==3||l==4||l==6||l==8) trace(i,j,true,fp,h,phi);
            if(l==2||l==5) trace(i,j,false,fp,h,phi);
            if(l==7) trace(i+1,j,true,fp,h,phi);
        }
    }

    // Free the indicator array
    delete [] s;s=NULL;
}

/** Set up the block indicators array for tracing a contour. For each grid
 * block, store an integer corresponding to what contour segments pass through
 * the block. */
void gp_matrix::block_indicators(float h) {
    int i,j,ij,l;
    for(j=0;j<n-1;j++) for(i=0;i<m-1;i++) {
        ij=i+m*j;
        l=f[ij]>h?1:0;
        if(f[ij+1]>h) l|=2;
        if(f[ij+m]>h) l|=4;
        if(f[ij+m+1]>h) l^=7;
        if(l==6) {
            float x2=xsep(i,j,h),x3=xsep(i,j+1,h);
            float y2=ysep(i,j,h),y3=ysep(i+1,j,h);
            if(dis(x[i]-x2,y[j]-y2)+dis(x[i+1]-x3,y[j+1]-y3)>
               dis(x[i]-x3,y[j]-y3)+dis(x[i+1]-x2,y[j+1]-y2)) l=8;
        }
        s[ij]=l;
    }
}

/** Downsamples the field by a factor of two, handling both odd and even
 * numbers of grid points in each dimension. */
void gp_matrix::half_downsample() {
    int j2,m2=(m+1)>>1,n2=(n+1)>>1,mn2=m2*n2;

    // Downsample the two coordinate ranges
    ds_halve_range(x,m,m2);
    ds_halve_range(y,n,n2);

    // Downsample the grid, first taking care of when there an odd number of
    // rows
    float *f2=new float[mn2];
    if(n&1) {
        ds_row(1,f2,f,m2,false);
        for(j2=1;j2<n2-1;j2++) {
            float *fp2=f2+j2*m2,*fp=f+2*j2*m;
            ds_row(0.25,fp2,fp-m,m2,false);
            ds_row(0.5,fp2,fp,m2,true);
            ds_row(0.25,fp2,fp+m,m2,true);
        }
        ds_row(1,f2+mn2-m2,f+mn-m,m2,false);

    // Now deal with the case where there are an even number of rows
    } else for(j2=0;j2<n2;j2++) {
        float *fp2=f2+j2*m2,*fp=f+2*j2*m;
        ds_row(0.5,fp2,fp,m2,false);
        ds_row(0.5,fp2,fp+m,m2,true);
    }

    // Replace the field with the downsampled values and update the grid
    // dimensions and spacings. A direction reduced to a single point gets zero
    // spacing, as elsewhere.
    delete [] f;f=f2;
    m=m2;n=n2;mn=mn2;
    set_spacings();
}

/** Checks that the grid can be divided exactly into square blocks for
 * downsampling, quitting with an error if not.
 * \param[in] k the size of the blocks. */
void gp_matrix::check_downsample(int k) {
    if(k<1) fatal_error("Downsampling factor must be at least 1",1);
    if(m%k!=0||n%k!=0) {
        char buf[128];
        sprintf(buf,"Can't downsample a %d x %d grid by %d, which does not "
                "divide it exactly",m,n,k);
        fatal_error(buf,1);
    }
}

/** Downsamples the field by averaging square blocks of values. NaN values are
 * left out of the average, but if they make up more than half of a block then
 * the result is NaN, so that the edge of a cleaned region stays in place.
 * \param[in] k the size of the blocks, which must divide both dimensions of
 *              the grid exactly. */
void gp_matrix::downsample(int k) {
    check_downsample(k);
    if(k==1) return;
    int i,j,l,m2=m/k,n2=n/k;

    // Average the blocks of field values
    float *f2=new float[m2*n2],*fp2=f2;
    for(j=0;j<n;j+=k) for(i=0;i<m;i+=k,fp2++) {
        double sum=0;
        int c=0;
        for(l=0;l<k;l++) {
            float *fp=f+i+m*(j+l),*fe=fp+k;
            for(;fp<fe;fp++) if(!gp_isnan(*fp)) {sum+=*fp;c++;}
        }
        *fp2=c>=k*k-c?sum/c:std::numeric_limits<float>::quiet_NaN();
    }

    // Average the coordinates in the same way, and replace the grid
    ds_average_range(x,m2,k);
    ds_average_range(y,n2,k);
    delete [] f;f=f2;
    m=m2;n=n2;mn=m*n;
    set_spacings();
}

/** Downsamples a coordinate range by averaging blocks of values.
 * \param[in] z a reference to the coordinate range.
 * \param[in] d2 the new size of the coordinate range.
 * \param[in] k the size of the blocks. */
void gp_matrix::ds_average_range(float *&z,int d2,int k) {
    float *z2=new float[d2],*zp=z;
    for(int i=0;i<d2;i++) {
        double sum=0;
        for(int l=0;l<k;l++) sum+=*(zp++);
        z2[i]=sum/k;
    }
    delete [] z;z=z2;
}

/** Sets or adds to a row in the downsampled grid.
 * \param[in] pre a prefactor to apply to the new field values.
 * \param[in] f2 a pointer to the new row.
 * \param[in] fr a pointer to the old row.
 * \param[in] m2 the length of the new row.
 * \param[in] add whether to add to the new row rather than set it. */
void gp_matrix::ds_row(float pre,float *f2,float *fr,int m2,bool add) {
    float *fp=fr;
    if(m&1) {

        // With an odd number of columns, the end values are kept and the
        // others are smoothed. A single column is only an end value, and must
        // not be added twice.
        ds_put(*f2,pre*(*fr),add);fp+=2;
        for(int i2=1;i2<m2-1;i2++,fp+=2)
            ds_put(f2[i2],pre*(0.25*(fp[-1]+fp[1])+0.5*(*fp)),add);
        if(m2>1) ds_put(f2[m2-1],pre*fr[m-1],add);
    } else for(int i2=0;i2<m2;i2++,fp+=2) ds_put(f2[i2],0.5*pre*(*fp+fp[1]),add);
}

/** Cuts a coordinate range in half due to downsampling the field values.
 * \param[in] z a reference to the coordinate range to halve.
 * \param[in] d the current size of the coordinate range.
 * \param[in] d2 the new size of the coordinate range. */
void gp_matrix::ds_halve_range(float *&z,int d,int d2) {
    float *z2=new float[d2];
    if(d&1) {
        for(int i=0;i<d2;i++) z2[i]=z[2*i];
    } else {
        for(int i=0;i<d2;i++) z2[i]=0.5*(z[2*i]+z[2*i+1]);
    }
    delete [] z;z=z2;
}

/** Prints an error message and quits.
 * \param[in] p the message to print.
 * \param[in] status the error code to exit with. */
void gp_matrix::fatal_error(const char *p,int status) {
    fprintf(stderr,"%s\n",p);
    exit(status);
}

#ifdef HAS_PNG
/** Computes the reciprocal of the width of a color range, in double precision
 * so that the width of a range spanning most of the float values does not
 * overflow.
 * \param[in] (zlo,zhi) the range of field values, which must be finite.
 * \return The reciprocal of the width, or zero if the range has zero width. */
static inline double gp_izra(float zlo,float zhi) {
    return zhi==zlo?0:1.0/(double(zhi)-zlo);
}

/** Maps a field value to the [0,1] range of a palette.
 * \param[in] v the field value.
 * \param[in] zlo the field value at the start of the palette.
 * \param[in] izra the reciprocal of the width of the range, or zero if the
 *                 range has zero width.
 * \return The mapped value. When the range has zero width, values below it
 *         map to 0, values above it to 1, and values equal to it to 0.5. */
static inline float gp_unit(float v,float zlo,double izra) {
    return izra!=0?float((double(v)-zlo)*izra):(v<zlo?0:(v>zlo?1:0.5f));
}

/** Computes the PNG color of a field value. NaN values, which mark cells that
 * have been cleaned away, are given a fixed color rather than a palette color.
 * \param[in] v the field value.
 * \param[in] (zlo,izra) the start of the color range and the reciprocal of its
 *                       width, as for gp_unit.
 * \param[in] pal the palette to use.
 * \param[in] nan_col the color for NaN values, as 0xRRGGBB.
 * \param[in,out] rp a pointer to where to store the PNG color, incremented to
 *                   the next entry upon completion. */
static inline void gp_png_col(float v,float zlo,double izra,gp_palette &pal,
                              unsigned int nan_col,png_byte*& rp) {
    if(gp_isnan(v)) {
        *(rp++)=static_cast<png_byte>((nan_col>>16)&255);
        *(rp++)=static_cast<png_byte>((nan_col>>8)&255);
        *(rp++)=static_cast<png_byte>(nan_col&255);
    } else pal.col(gp_unit(v,zlo,izra),rp);
}

/** Converts an sRGB color component to linear light.
 * \param[in] v the component, from 0 to 1.
 * \return The linear value, from 0 to 1. */
static inline double gp_srgb_to_linear(double v) {
    return v<=0.04045?v/12.92:pow((v+0.055)/1.055,2.4);
}

/** Converts a color component in linear light to sRGB.
 * \param[in] v the linear value, from 0 to 1.
 * \return The component, from 0 to 1. */
static inline double gp_linear_to_srgb(double v) {
    return v<=0.0031308?v*12.92:1.055*pow(v,1/2.4)-0.055;
}
#endif

/** Outputs a color bitmap of the field information in PNG format, with one
 * pixel corresponding to each field value.
 * \param[in] filename the name of the file to write to.
 * \param[in] (zlo,zhi) the range of field values to use in the color
 *                    palette, which must be finite.
 * \param[in] p_ind the palette index. */
void gp_matrix::output_bitmap(const char* filename,float zlo,float zhi,int p_ind) {
#ifdef HAS_PNG
    if(gp_isinf(zlo)||gp_isinf(zhi)) fatal_error("The color range must be finite",1);

    // Create PNG bitmap array
    png_bytep *rowp=new png_bytep[n];

    // Assemble bitmap information
    int i,j;
    double izra=gp_izra(zlo,zhi);
    float *fp=f;
    for(j=n-1;j>=0;j--) {
        png_byte* rp=(rowp[j]=new png_byte[3*m]);
        for(i=0;i<m;i++,fp++) gp_png_col(*fp,zlo,izra,gp_pals[p_ind],nan_col,rp);
    }

    // Output the file
    gp_matrix_png_write(m,n,rowp,filename,png_level);

    // Free dynamically allocated memory
    for(j=0;j<n;j++) delete [] rowp[j];
    delete [] rowp;
#else

    // Report an error in the case where the code was compiled without the
    // PNG library
    fatal_error("No PNG support",1);
#endif
}

/** Outputs a color bitmap of the field information in PNG format, coloring
 * every field value and then averaging square blocks of the colors to make each
 * pixel. The average is taken in linear light, as when the eye blends pixels
 * too small to see; averaging the sRGB values makes fine bright detail too dark.
 * \param[in] filename the name of the file to write to.
 * \param[in] k the size of the blocks, which must divide both dimensions of
 *              the grid exactly.
 * \param[in] (zlo,zhi) the range of field values to use in the color
 *                    palette, which must be finite.
 * \param[in] p_ind the palette index. */
void gp_matrix::output_bitmap_downsample(const char* filename,int k,float zlo,float zhi,int p_ind) {
#ifdef HAS_PNG
    if(gp_isinf(zlo)||gp_isinf(zhi)) fatal_error("The color range must be finite",1);
    check_downsample(k);

    // Tabulate the linear light values of the color components, scaled so that
    // adding up a block gives its average
    int i,j,l,m2=m/k,n2=n/k;
    double lin[256],fac=1./(double(k)*k);
    for(i=0;i<256;i++) lin[i]=fac*gp_srgb_to_linear(i/255.);

    // Assemble bitmap information, one row of blocks at a time
    png_bytep *rowp=new png_bytep[n2];
    png_byte *row=new png_byte[3*k];
    double *acc=new double[3*m2],*ap,*ae=acc+3*m2,izra=gp_izra(zlo,zhi);
    float *fp=f;
    for(j=n2-1;j>=0;j--) {
        for(ap=acc;ap<ae;ap++) *ap=0;
        for(l=0;l<k;l++) for(ap=acc;ap<ae;ap+=3) {
            png_byte *rp=row,*re=row+3*k;
            for(i=0;i<k;i++,fp++) gp_png_col(*fp,zlo,izra,gp_pals[p_ind],nan_col,rp);
            for(rp=row;rp<re;rp+=3) {
                *ap+=lin[*rp];ap[1]+=lin[rp[1]];ap[2]+=lin[rp[2]];
            }
        }

        // Convert the averages back to sRGB. Rounding errors in the sum can
        // take white slightly over one, but by far less than half a level.
        png_byte *rp=(rowp[j]=new png_byte[3*m2]);
        for(ap=acc;ap<ae;ap++)
            *(rp++)=static_cast<png_byte>(255*gp_linear_to_srgb(*ap)+0.5);
    }

    // Output the file
    gp_matrix_png_write(m2,n2,rowp,filename,png_level);

    // Free dynamically allocated memory
    for(j=0;j<n2;j++) delete [] rowp[j];
    delete [] acc;
    delete [] row;
    delete [] rowp;
#else

    // Report an error in the case where the code was compiled without the
    // PNG library
    fatal_error("No PNG support",1);
#endif
}

/** Outputs a color bitmap of the field information in PNG format, with one
 * pixel corresponding to each field value.
 * \param[in] filename the name of the file to write to.
 * \param[in] ups the upsampling factor to use, so that each field value is
 *                represented by an ups by ups block of pixels.
 * \param[in] stagger whether to render a staggered field, where the field
 *                    values on the boundaries are halved in size; this works
 *                    best when ups is even, so that the halved blocks have a
 *                    clear size.
 * \param[in] (zlo,zhi) the range of field values to use in the color
 *                    palette, which must be finite.
 * \param[in] p_ind the palette index. */
void gp_matrix::output_bitmap_upsample(const char* filename,int ups,bool stagger,float zlo,float zhi,int p_ind) {
#ifdef HAS_PNG
    if(gp_isinf(zlo)||gp_isinf(zhi)) fatal_error("The color range must be finite",1);
    if(ups<1) fatal_error("Upsampling factor must be at least 1",1);
    if(stagger&&(m<2||n<2))
        fatal_error("Staggered output needs at least two grid points in each direction",1);
    if(ups>INT_MAX/3/m||ups>INT_MAX/n) fatal_error("Upsampled image too large",1);

    // Create PNG bitmap array image
    int sta=stagger?-(ups>>1):0,i,j,jj,lj,uj,
        sm=ups*(stagger?m-1:m),sn=ups*(stagger?n-1:n);
    png_bytep *rowp=new png_bytep[sn];

    // Assemble bitmap information
    double izra=gp_izra(zlo,zhi);
    float *fp=f;
    for(j=sta;j<sn;) {
        uj=j<=0?sn:sn-j;j+=ups;
        lj=j>=sn?0:sn-j;

        // Allocate memory for one row, and link any duplicate rows to this one
        rowp[lj]=new png_byte[3*sm];
        for(jj=lj+1;jj<uj;jj++) rowp[jj]=rowp[lj];

        // Assemble the bitmap information for one row
        png_byte *rp=rowp[lj],*re;
        for(i=sta;i<sm;fp++) {
            i+=ups;
            re=rowp[lj]+3*(i>=sm?sm:i);
            gp_png_col(*fp,zlo,izra,gp_pals[p_ind],nan_col,rp);
            while(rp<re) {*rp=rp[-3];rp++;}
        }
    }

    // Output the file
    gp_matrix_png_write(sm,sn,rowp,filename,png_level);

    // Free dynamically allocated memory
    for(j=sta;j<sn;j+=ups) delete [] rowp[j<0?0:j];
    delete [] rowp;
#else

    // Report an error in the case where the code was compiled without the
    // PNG library
    fatal_error("No PNG support",1);
#endif
}

/** Evaluates a level set function at each point of this field. The level set
 * can have the same dimensions as the field, or one fewer in each direction,
 * in which case the two are taken to be staggered, with the level set's points
 * at the centers of the field's grid cells, and it is interpolated.
 * \param[in] phi the level set function.
 * \param[out] pv an array of mn values in which to store the results.
 * \return Whether the dimensions are compatible; if not, pv is unchanged. */
bool gp_matrix::phi_values(gp_matrix &phi,float *pv) {
    if(m==phi.m&&n==phi.n) memcpy(pv,phi.f,mn*sizeof(float));
    else if(m==phi.m+1&&n==phi.n+1) {
        float *pp=pv;
        for(int j=0;j<n;j++) for(int i=0;i<m;i++) *(pp++)=phi.field_lp_int(i-0.5,j-0.5);
    } else return false;
    return true;
}

/** Calculates the extremal values of the field, ignoring NaN values, which
 * mark cells that have been cleaned away.
 * \param[out] zlo the minimum field value, or NaN if every value is skipped.
 * \param[out] zhi the maximum field value, or NaN if every value is skipped.
 * \param[in] finite whether to skip infinite values too, as is needed for a
 *                   color range. */
void gp_matrix::field_range(float &zlo,float &zhi,bool finite) {
    float *fp=f,*fe=f+mn;
    while(fp<fe&&(finite?!gp_isfinite(*fp):gp_isnan(*fp))) fp++;
    if(fp==fe) {zlo=zhi=std::numeric_limits<float>::quiet_NaN();return;}

    // Later NaN values fail both comparisons, so they are skipped
    zlo=zhi=*fp;
    for(fp++;fp<fe;fp++) if(!finite||gp_isfinite(*fp)) {
        if(*fp<zlo) zlo=*fp;
        if(*fp>zhi) zhi=*fp;
    }
}

/** Calculates the L1 and L2 norms of the field, ignoring NaN values. The sums
 * are accumulated in double precision.
 * \param[out] l1 the computed L1 norm, or NaN if every value is NaN.
 * \param[out] l2 the computed L2 norm, or NaN if every value is NaN. */
void gp_matrix::l1_l2_norm(float &l1,float &l2) {
    double s1=0,s2=0;int c=0;
    for(float *fp=f;fp<f+mn;fp++) if(!gp_isnan(*fp)) {
        s1+=fabs(*fp);s2+=double(*fp)*(*fp);c++;
    }
    if(c==0) {l1=l2=std::numeric_limits<float>::quiet_NaN();return;}
    l1=static_cast<float>(s1/c);l2=static_cast<float>(sqrt(s2/c));
}

/** Calculates the Lp norm of the field, ignoring NaN values. The values are
 * divided by the infinity norm before being raised to the power p, so that
 * each term is at most one: the sum cannot overflow for large values or
 * large p, and values far below the maximum, which may underflow, contribute
 * negligibly anyway.
 * \param[in] p the exponent to consider.
 * \return The computed norm, or NaN if every value is NaN. */
float gp_matrix::lp_norm(double p) {

    // A field that is zero, infinite or entirely NaN has that as its norm,
    // and cannot be rescaled
    double linf=linf_norm(),sum=0;
    if(!(linf>0&&linf<std::numeric_limits<double>::infinity())) return linf;

    // Sum the rescaled terms over the values that are not NaN
    int c=0;
    for(float *fp=f;fp<f+mn;fp++) if(!gp_isnan(*fp)) {
        sum+=pow(fabs(*fp)/linf,p);c++;
    }
    return static_cast<float>(linf*pow(sum/c,1./p));
}

/** Calculates the infinity norm of the field, the largest absolute value,
 * ignoring NaN values in the same way as field_range.
 * \return The computed norm, or NaN if every value is NaN. */
float gp_matrix::linf_norm() {
    float zlo,zhi;
    field_range(zlo,zhi);
    zlo=fabs(zlo);zhi=fabs(zhi);
    return zlo>zhi?zlo:zhi;
}

/** Calculates the mean value of the field, ignoring NaN values. The sum is
 * accumulated in double precision.
 * \return The mean value, or NaN if every value is NaN. */
float gp_matrix::average() {
    double av=0;int c=0;
    for(float *fp=f;fp<f+mn;fp++) if(!gp_isnan(*fp)) {av+=*fp;c++;}
    return c>0?static_cast<float>(av/c):std::numeric_limits<float>::quiet_NaN();
}

/** Reads an integer command-line argument, stopping with an error unless the
 * whole argument is an integer that fits in an int. Unlike atoi, this rejects
 * arguments such as "400x" or "".
 * \param[in] str the argument.
 * \return The integer. */
int gp_arg_int(const char *str) {
    char *e;
    errno=0;
    long v=strtol(str,&e,10);
    if(e==str||*e!='\0'||errno==ERANGE||v<INT_MIN||v>INT_MAX) {
        fprintf(stderr,"Can't read '%s' as an integer\n",str);
        exit(1);
    }
    return static_cast<int>(v);
}

/** Reads a numerical command-line argument, stopping with an error unless the
 * whole argument is a number. Unlike atof, this rejects arguments such as
 * "0.5x" or "".
 * \param[in] str the argument.
 * \return The number. */
double gp_arg_double(const char *str) {
    char *e;
    double v=strtod(str,&e);
    if(e==str||*e!='\0') {
        fprintf(stderr,"Can't read '%s' as a number\n",str);
        exit(1);
    }
    return v;
}

/** Opens a file, and checks the return value to ensure that the operation was
 * successful.
 * \param[in] filename the file to open.
 * \param[in] mode the cstdio fopen mode to use.
 * \return The file handle. */
FILE* gp_safe_fopen(const char *filename,const char *mode) {
    FILE *fp=fopen(filename,mode);
    if(fp==NULL) {
        fprintf(stderr,"Unable to open file '%s'\n",filename);
        exit(1);
    }
    return fp;
}

/** Finishes writing to a file and closes it, checking that every write
 * succeeded. Standard output is flushed but not closed. Since a stream's
 * error flag stays set, this catches any failed write since it was opened.
 * \param[in] fp the file handle to close. */
void gp_safe_fclose(FILE *fp) {
    bool err=ferror(fp)!=0;
    if(fp==stdout) err=fflush(fp)!=0||err;
    else err=fclose(fp)!=0||err;
    if(err) {
        fputs("Error writing output\n",stderr);
        exit(1);
    }
}
