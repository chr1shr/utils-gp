#ifndef GP_MATRIX_HH
#define GP_MATRIX_HH

#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <limits>

FILE* gp_safe_fopen(const char *filename,const char *mode);
void gp_safe_fclose(FILE *fp);
int gp_arg_int(const char *str);
double gp_arg_double(const char *str);

/** Tests whether a value is NaN. A NaN is the only value that differs from
 * itself; std::isnan is not available in C++98.
 * \param[in] v the value to test.
 * \return Whether the value is NaN. */
inline bool gp_isnan(float v) {return v!=v;}
/** Tests whether a float is finite, i.e. neither infinite nor NaN. */
inline bool gp_isfinite(float v) {return v-v==0;}
/** Tests whether a float is positive or negative infinity. */
inline bool gp_isinf(float v) {return v==v&&v-v!=0;}

class gp_matrix {
    public:
        /** The horizontal size of the grid. */
        int m;
        /** The vertical size of the grid. */
        int n;
        /** The total number of grid points. */
        int mn;
        /** The x coordinates of the grid. */
        float *x;
        /** The y coordinates of the grid. */
        float *y;
        /** The field values at the grid points. */
        float *f;
        /** The horizontal grid spacing, assuming that the grid x coordinates
         * are equally spaced. */
        float dx;
        /** The vertical grid spacing, assuming that the grid y coordinates are
         * equally spaced. */
        float dy;
        /** The reciprocal of the horizontal grid spacing. */
        float xsp;
        /** The reciprocal of the vertical grid spacing. */
        float ysp;
        /** The color used for NaN values in bitmaps, as 0xRRGGBB. It is black
         * by default. */
        unsigned int nan_col;
        /** The zlib compression level for PNG output, from 0 (none, fastest)
         * to 9 (smallest, slowest), or -1 for libpng's default, which is 6. */
        int png_level;
        /** Whether contours are written in binary rather than as text: each
         * point is a pair of 32-bit floats (x,y), and each segment ends with
         * a pair of NaNs, at which Gnuplot breaks the line. */
        bool bin_contours;
        explicit gp_matrix(const char* filename);
        gp_matrix(int m_,int n_);
        gp_matrix(const gp_matrix &gp);
        gp_matrix(gp_matrix &gp,float xmin,float xmax,float ymin,float ymax);
        ~gp_matrix();
        void read(const char* filename);
        void set_coordinate_ranges(double ax,double bx,double ay,double by);
        /** Returns a bilinear interpolation of the field at a given location.
         * \param[in] (xs,ys) the position at which to carry out the
         *                    interpolation.
         * \return The interpolated value. */
        inline float field_lp(float xs,float ys) {
            return field_lp_int((xs-*x)*xsp,(ys-*y)*ysp);
        }
        float field_lp_int(float xi,float yi);
        void x_transect(float ys,float *xt);
        void y_transect(float xs,float *yt);
        void y_extrema(float xs,float &fmin,float &fmax);
        float circle_average(double xc,double yc,double r);
        float circle_average(double xc,double yc,double r,double &mi,double &mx);
        void crop(int ilo,int ihi,int jlo,int jhi);
        void power(float gamma);
        void logarithm();
        float average();
        void zero_project();
        void half_downsample();
        void downsample(int k);
        /** Outputs the data in the Gnuplot matrix binary format.
         * \param[in] filename the name of the file to write to. */
        inline void output(const char* filename) {
            FILE *fp=gp_safe_fopen(filename,"wb");
            output(fp);
            gp_safe_fclose(fp);
        }
        void output(FILE *fp=stdout);
        /** Outputs a double-resolution file where each grid point is converted into
         * a rectangular step.
         * \param[in] filename the name of the file to write to. */
        inline void output_stepped(const char *filename) {
            FILE *fp=gp_safe_fopen(filename,"wb");
            output_stepped(fp);
            gp_safe_fclose(fp);
        }
        void output_stepped(FILE *fp=stdout);
        /** Outputs the contours of the field, tracing out each contour as a
         * contiguous line for plotting in Gnuplot.
         * \param[in] hm a pointer to an array of contour values to consider.
         * \param[in] hc the number of elements in the array.
         * \param[in] filename the name of the file to write to. */
        inline void output_contours(float *hm,int hc,const char *filename) {
            FILE *fp=gp_safe_fopen(filename,bin_contours?"wb":"w");
            output_contours(hm,hc,fp);
            gp_safe_fclose(fp);
        }
        /** Outputs the contours of the field, tracing out each contour as a
         * contiguous line for plotting in Gnuplot.
         * \param[in] hm a pointer to an array of contour values to consider.
         * \param[in] hc the number of elements in the array.
         * \param[in] fp the file handle to write to. */
        inline void output_contours(float *hm,int hc,FILE *fp=stdout) {
            contours(hm,hc,NULL,fp);
        }
        /** Outputs the contours of the field, tracing out each contour as a
         * contiguous line for plotting in Gnuplot, and removing parts of the
         * contours in regions where a given level set function is positive.
         * \param[in] hm a pointer to an array of contour values to consider.
         * \param[in] hc the number of elements in the array.
         * \param[in] phi a level set function in a gp_matrix class.
         * \param[in] filename the name of the file to write to. */
        inline void output_contours(float *hm,int hc,gp_matrix &phi,const char *filename) {
            FILE *fp=gp_safe_fopen(filename,bin_contours?"wb":"w");
            output_contours(hm,hc,phi,fp);
            gp_safe_fclose(fp);
        }
        /** Outputs the contours of the field, tracing out each contour as a
         * contiguous line for plotting in Gnuplot, and removing parts of the
         * contours in regions where a given level set function is positive.
         * \param[in] hm a pointer to an array of contour values to consider.
         * \param[in] hc the number of elements in the array.
         * \param[in] phi a level set function in a gp_matrix class.
         * \param[in] fp the file handle to write to. */
        inline void output_contours(float *hm,int hc,gp_matrix &phi,FILE *fp=stdout) {
            contours(hm,hc,&phi,fp);
        }
        void output_bitmap(const char* filename,float zlo,float zhi,int p_ind=0);
        /** Outputs a color bitmap of the field information in PNG format, with
         * one pixel corresponding to each field value. The range of the color
         * palette is automatically calculated based on the minimum and
         * maximum field values.
         * \param[in] filename the name of the file to write to. */
        inline void output_bitmap(const char* filename,int p_ind=0) {
            float zlo,zhi;
            field_range(zlo,zhi,true);
            output_bitmap(filename,zlo,zhi,p_ind);
        }
        void output_bitmap_downsample(const char* filename,int k,float zlo,float zhi,int p_ind=0);
        void output_bitmap_upsample(const char* filename,int ups,bool stagger,float zlo,float zhi,int p_ind=0);
        inline void output_bitmap_upsample(const char* filename,int ups,bool stagger,int p_ind=0) {
            float zlo,zhi;
            field_range(zlo,zhi,true);
            output_bitmap_upsample(filename,ups,stagger,zlo,zhi,p_ind);
        }
        void field_range(float &zlo,float &zhi,bool finite=false);
        bool phi_values(gp_matrix &phi,float *pv);
        void l1_l2_norm(float &l1,float &l2);
        float lp_norm(double p);
        float linf_norm();
    private:
        /** The indicator field for constructing contours, allocated only
         * while they are being traced, and NULL otherwise. */
        int *s;
        /** Assignment is not supported: it is declared but not defined, so
         * that an accidental assignment fails to compile rather than
         * sharing arrays between two matrices. */
        gp_matrix& operator=(const gp_matrix &gp);
        /** Determines if a grid index is out of bounds.
         * \param[in] (i,j) the grid index to consider.
         * \return Whether the index is out of bounds or not. */
        inline bool oob(int i,int j) {return i<0||j<0||i>=m-1||j>=n-1;}
        /** Finds the grid interval to use for linear interpolation in one
         * direction. Positions outside the grid use the nearest interval,
         * so that they are extrapolated.
         * \param[in,out] t the position in grid index units; on exit, the
         *                  fractional position within the interval.
         * \param[in] d the number of grid points in this direction.
         * \return The index of the interval. With a single grid point there
         *         is no interval, and the index and fraction are zero. A NaN
         *         position uses the first interval, and stays NaN. */
        static inline int interval(float &t,int d) {
            if(d<2) {t=0;return 0;}

            // Clamp before converting to int, since the conversion is
            // undefined for NaN and for values beyond the range of int
            int k=t>=d-2?d-2:(t>=1?int(t):0);
            t-=k;return k;
        }
        static int bisection_search(const float *q,float t,int lo,int hi);
        bool move(int &i,int &j,bool &vert,bool &back,bool rem);
        void trace_path(int i,int j,bool vert,FILE *fp,float h);
        void trace_path(int i,int j,bool vert,FILE *fp,float h,gp_matrix &phi);
        /** Traces out a single contour, removing the parts where a level set
         * function is positive if one is given.
         * \param[in] (i,j) the starting location to consider.
         * \param[in] vert whether to start on a vertical edge.
         * \param[in] fp a file handle to write to.
         * \param[in] h the contour value to consider.
         * \param[in] phi a pointer to the level set function, or NULL. */
        inline void trace(int i,int j,bool vert,FILE *fp,float h,gp_matrix *phi) {
            if(phi==NULL) trace_path(i,j,vert,fp,h);
            else trace_path(i,j,vert,fp,h,*phi);
        }
        void contours(float *hm,int hc,gp_matrix *phi,FILE *fp);
        void check_downsample(int k);
        void ds_row(float pre,float *f2,float *fr,int m2,bool add);
        /** Sets or adds to one value in the downsampled grid.
         * \param[in,out] d the value to change.
         * \param[in] v the value to set or add.
         * \param[in] add whether to add rather than set. */
        static inline void ds_put(float &d,double v,bool add) {
            if(add) d+=v;else d=v;
        }
        static void ds_average_range(float *&z,int d2,int k);
        static void ds_halve_range(float *&z,int d,int d2);
        float xsep(int i,int j,float h);
        float ysep(int i,int j,float h);
        static inline void general_read(float *ff,int sz,FILE *fp) {
            if(fread(ff,sizeof(float),sz,fp)!=(unsigned int) sz) fatal_error("File input error",3);
        }

        static void fatal_error(const char *p,int status);
        void block_indicators(float h);
        void allocate();
        void set_spacings();
        /** Calculates the norm of a given vector.
         * \param[in] (vx,vy) the vector coordinates.
         * \return The computed norm. */
        static inline float dis(float vx,float vy) {
            return sqrt(vx*vx+vy*vy);
        }
        /** Calculates the value of a level set function in another gp_matrix
         * class at an edge position within the contour algorithm.
         * \param[in] (i,j) the grid index associated with the edge.
         * \param[in] vert whether the edge is vertical or not.
         * \param[in] h the value of the contour being plotted. */
        inline float pval(int i,int j,bool vert,float h,gp_matrix &phi) {
            return vert?phi.field_lp(x[i],ysep(i,j,h))
                   :phi.field_lp(xsep(i,j,h),y[j]);
        }
        /** Calculates the position vector on a grid edge associated with a
         * contour.
         * \param[out] (xx,yy) the position vector.
         * \param[in] (i,j) the grid index associated with the edge.
         * \param[in] vert whether the edge is vertical or not.
         * \param[in] h the value of the contour being plotted. */
        inline void pos(double &xx,double &yy,int i,int j,bool vert,float h) {
            if(vert) {xx=x[i];yy=ysep(i,j,h);} else {xx=xsep(i,j,h);yy=y[j];}
        }
        /** Prints the position vector on a grid edge associated with a
         * contour.
         * \param[in] fp the file handle to print to.
         * \param[in] (i,j) the grid index associated with the edge.
         * \param[in] vert whether the edge is vertical or not.
         * \param[in] h the value of the contour being plotted. */
        inline void print_pos(FILE *fp,int i,int j,bool vert,float h) {
            double xx,yy;
            pos(xx,yy,i,j,vert,h);
            put_point(fp,xx,yy);
        }
        /** Writes a point of a contour, as text or binary according to
         * bin_contours.
         * \param[in] fp the file handle to write to.
         * \param[in] (xx,yy) the coordinates of the point. */
        inline void put_point(FILE *fp,double xx,double yy) {
            if(bin_contours) {
                float q[2];*q=static_cast<float>(xx);q[1]=static_cast<float>(yy);
                fwrite(q,sizeof(float),2,fp);
            } else fprintf(fp,"%g %g\n",xx,yy);
        }
        /** Ends a segment of a contour: two blank lines in text, or a pair
         * of NaNs in binary.
         * \param[in] fp the file handle to write to. */
        inline void end_segment(FILE *fp) {
            if(bin_contours) {
                float q[2];*q=q[1]=std::numeric_limits<float>::quiet_NaN();
                fwrite(q,sizeof(float),2,fp);
            } else fputs("\n\n",fp);
        }
};

#endif
