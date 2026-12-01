/******************************************************************************
 *
 * File:        regrid_ll.c
 *
 * Created:     19/07/2024
 *
 * Authors:     Pavel Sakov
 *              Bureau of Meteorology
 *
 * Description: REGRID_LL is a utility for interpolating geophysical layered
 *              fields onto a different horizontal grid. It targets geographic
 *              grids with nodes defined in lat/lon and provides robust
 *              interpolation on sphere, including topologically complicated
 *              cases (e.g. tripolar grids, grids with discontinuities in
 *              node coordinates etc.). The source and destination horizontal
 *              grids can be either structured ([j][i]) or unstructured ([i]).
 *              The vertical layers are interpolated sequentially (or in
 *              parallel batches when compiled with MPI).
 *
 *              The data is assumed to be in NetCDF format.
 *
 * Dependence:  For triangulation related matters the code uses nn library
 *              available from https://github.com.
 *
 * Revisions:   PS 20261201 Parallelised; added multi-variable support.
 *
 *****************************************************************************/

#include <stdio.h>
#include <stdlib.h>
#include <stdarg.h>
#include <string.h>
#include <limits.h>
#include <float.h>
#include <stdint.h>
#include <math.h>
#include <assert.h>
#include <unistd.h>
#if defined(MPI)
#include <mpi.h>
#endif
#include <nn.h>
#include <delaunay.h>
#include "version.h"
#include "ncw.h"
#include "ncutils.h"
#include "utils.h"

#define PROGRAM_NAME "regrid_ll"
#define PROGRAM_VERSION "0.19"

#define VERBOSE_DEF 1
#define DEG2RAD (M_PI / 180.0)

#define GRIDTYPE_UNDEF 0
#define GRIDTYPE_CURV 1
#define GRIDTYPE_RECT 2
#define GRIDTYPE_VECT 3

#define HEMI_SOUTH 0
#define HEMI_NORTH 1
#define NHEMI 2

#define NVAR_INC 10

#define IDX0 0
#define IDX1 1
#define IDX2 2
#define NDIMS2 2
#define NDIMS3 3
#define NDIMS4 4

#define POLAR_EPS 1.0e-10

int nprocesses = 1;
int rank = 0;

typedef struct {
    char* name;
    int varid_src;
    int varid_dst;
    int ndims_src;
    size_t dimlen_src[NDIMS4];
    int dimids_src[NDIMS4];
    int unlimdimid_src;
    nc_type nctype;
    size_t nk;
    int k1;
    int k2;
    int npoint_filled_tot;
    float* vdst_last;
} varinfo_t;

typedef struct {
    int type;
    size_t ni;
    size_t nj;
    size_t nij;
    float* x;
    float* y;
    int* nk;
} grid_t;

typedef struct {
    int active;
    double sign;                /* -1.0 for south projection (lat > 0), +1.0
                                 * for north */
    int max_points;
    float* xsrc;
    float* ysrc;
    float* xdst;
    float* ydst;
    point* points;
    int* idx;
    int* prev_idx;
    int prev_npoint;
    delaunay* d;
    void* interp;
} hemi_t;

/**
 */
static void printlog(const char* format, ...)
{
    va_list args;

    if (rank == 0) {
        va_start(args, format);
        (void) vprintf(format, args);
        va_end(args);
        fflush(stdout);
    }
}

/**
 */
static void hemi_reset_cache(hemi_t* h)
{
    if (h->interp != NULL) {
        lpi_destroy(h->interp);
        h->interp = NULL;
    }
    if (h->d != NULL) {
        delaunay_destroy(h->d);
        h->d = NULL;
    }
    h->prev_npoint = -1;
}

/**
 */
static void usage(int status)
{
#if defined(MPI)
    printf("  Usage: [mpirun -np <ncpu>] %s -i <src> -o <dst> -v <var1> [var2 ...] -gi <src grid> <lon> <lat> [<numlayers>] -go <dst grid> <lon> <lat> [<numlayers>] [-k k1 [k2]] [-b] [-d <level>] [-m] [-n] [-s] [-t] [-V <level>]\n", PROGRAM_NAME);
#else
    printf("  Usage: %s -i <src> -o <dst> -v <var1> [var2 ...] -gi <src grid> <lon> <lat> [<numlayers>] -go <dst grid> <lon> <lat> [<numlayers>] [-k k1 [k2]] [-b] [-d <level>] [-m] [-n] [-s] [-t] [-V <level>]\n", PROGRAM_NAME);
#endif
    printf("         %s -v\n", PROGRAM_NAME);
    printf("  Options:\n");
    printf("    -i <src> -- source file\n");
    printf("    -o <dst> -- destination file (clobbed)\n");
    printf("    -v <var1> [var2 ...] -- variable(s) to interpolate (must share the\n");
    printf("                            same horizontal grid)\n");
    printf("    -gi <src grid> <lon> <lat> [<numlayers>] -- source grid\n");
    printf("    -go <dst grid> <lon> <lat> [<numlayers>] -- destination grid\n");
    printf("    -k k1 [k2] -- interpolate from level k1 to level k2 only\n");
    printf("    -b -- flag: do not use the first and last columns of the source field\n");
    printf("    -d <level> -- deflation level (default = as in source)\n");
    printf("    -m -- flag: use NaN for filling (default = use zero)\n");
    printf("    -n -- flag: use the deepest valid value for filling the rest of the column\n");
    printf("    -s -- flag: do not use data from the opposite hemisphere (e.g. when\n");
    printf("          interpolating sea-ice data)\n");
    printf("    -t -- geographically apply source mask to destination\n");
    printf("          (e.g. when interpolating from ORCA to geographic grids)\n");
    printf("    -V <level> -- set verbosity to 0, 1, or 2 (default = 1)\n");
    printf("    -v -- print version and exit\n");
    printf("  Note: for best efficiency the inputs should be chunked by layers\n");
#if defined(MPI)
    printf("  Note: \"-d 0\" recommended when run on multiple CPUs\n");
#endif
    exit(status);
}

/**
 */
static void parse_commandline(int argc, char* argv[], char** fname_src, char** fname_dst, int* nvar, char*** varnames, char** grdname_src, char** xname_src, char** yname_src, char** nkname_src, char** grdname_dst, char** xname_dst, char** yname_dst, char** nkname_dst, int* k1, int* k2, int* deflate, int* propagatedown, int* nanfill, int* skipfirstlast, int* transfermask, int* separate, int* verbose)
{
    int i;

    if (argc == 1)
        usage(0);

    if (argc == 2 && argv[IDX1][IDX0] == '-' && argv[IDX1][IDX1] == 'v' && argv[IDX1][IDX2] == '\0') {
        printf("  %s v%s\n", PROGRAM_NAME, PROGRAM_VERSION);
        printf("  GFU v%s\n", VERSION);
        exit(0);
    }

    i = 1;
    while (i < argc) {
        if (argv[i][IDX0] != '-') {
            printf("  error: argument \"%s\" does not follow usage\n", argv[i]);
            usage(1);
        }
        if (strcmp(&argv[i][IDX1], "i") == 0) {
            i++;
            if (i == argc || argv[i][IDX0] == '-')
                quit("no file name found after \"-i\"");
            *fname_src = argv[i++];
        } else if (strcmp(&argv[i][IDX1], "o") == 0) {
            i++;
            if (i == argc || argv[i][IDX0] == '-')
                quit("no file name found after \"-o\"");
            *fname_dst = argv[i++];
        } else if (strcmp(&argv[i][IDX1], "v") == 0) {
            i++;
            if (i == argc || argv[i][IDX0] == '-')
                quit("no variable name found after \"-v\"");
            while (i < argc && argv[i][IDX0] != '-') {
                if (*nvar % NVAR_INC == 0)
                    *varnames = realloc(*varnames, (size_t) (*nvar + NVAR_INC) * sizeof(char*));
                (*varnames)[*nvar] = argv[i++];
                (*nvar)++;
            }
        } else if (strcmp(&argv[i][IDX1], "gi") == 0) {
            i++;
            if (i == argc || argv[i][IDX0] == '-')
                quit("no file name found after \"-gi\"");
            *grdname_src = argv[i++];
            if (i == argc || argv[i][IDX0] == '-')
                quit("no X coordinate name found after \"-gi\"");
            *xname_src = argv[i++];
            if (i == argc || argv[i][IDX0] == '-')
                quit("no Y coordinate name found after \"-gi\"");
            *yname_src = argv[i++];
            if (i < argc && argv[i][IDX0] != '-')
                *nkname_src = argv[i++];
        } else if (strcmp(&argv[i][IDX1], "go") == 0) {
            i++;
            if (i == argc || argv[i][IDX0] == '-')
                quit("no file name found after \"-go\"");
            *grdname_dst = argv[i++];
            if (i == argc || argv[i][IDX0] == '-')
                quit("no X coordinate name found after \"-go\"");
            *xname_dst = argv[i++];
            if (i == argc || argv[i][IDX0] == '-')
                quit("no Y coordinate name found after \"-go\"");
            *yname_dst = argv[i++];
            if (i < argc && argv[i][IDX0] != '-')
                *nkname_dst = argv[i++];
        } else if (strcmp(&argv[i][IDX1], "k") == 0) {
            i++;
            if (i == argc || argv[i][IDX0] == '-')
                quit("no level found after \"-k\"");
            *k1 = atoi(argv[i++]);
            if (i < argc && argv[i][IDX0] != '-')
                *k2 = atoi(argv[i++]);
        } else if (strcmp(&argv[i][IDX1], "d") == 0) {
            i++;
            if (i == argc || argv[i][IDX0] == '-')
                quit("no deflation level found after \"-d\"");
            *deflate = atoi(argv[i++]);
        } else if (strcmp(&argv[i][IDX1], "V") == 0) {
            i++;
            if (i == argc || argv[i][IDX0] == '-')
                quit("no verbosity level found after \"-V\"");
            *verbose = atoi(argv[i++]);
        } else if (strcmp(&argv[i][IDX1], "b") == 0) {
            *skipfirstlast = 1;
            i++;
        } else if (strcmp(&argv[i][IDX1], "m") == 0) {
            *nanfill = 1;
            i++;
        } else if (strcmp(&argv[i][IDX1], "n") == 0) {
            *propagatedown = 1;
            i++;
        } else if (strcmp(&argv[i][IDX1], "t") == 0) {
            *transfermask = 1;
            i++;
        } else if (strcmp(&argv[i][IDX1], "s") == 0) {
            *separate = 1;
            i++;
        } else
            quit("unknown option \"%s\"", argv[i]);
    }
}

/** Converts from geographic to cartesian coordinates.
 * @param lon Longitude in degrees
 * @param lat Latitude in degrees
 * @param out Output: {x, y, z}
 */
static void ll2xyz(double lon, double lat, double out[NDIMS3])
{
    double rlon = lon * DEG2RAD;
    double rlat = lat * DEG2RAD;
    double coslat = cos(rlat);

    out[IDX0] = sin(rlon) * coslat;
    out[IDX1] = cos(rlon) * coslat;
    out[IDX2] = sin(rlat);
}

/** Reads horizontal grid coordinates and optional vertical layer mask.
 * If expected_ni > 0 or expected_nj > 0, validates grid dimensions against them.
 */
static void read_grid(char* grdname, char* xname, char* yname, char* nkname, char* fname_var, char* varname, size_t expected_ni, size_t expected_nj, int verbose, grid_t* g)
{
    int ncid, varid_x, varid_y, ndims;
    size_t dimlen[NDIMS2];

    memset(g, 0, sizeof(*g));
    ncw_open(grdname, NC_NOWRITE, &ncid);
    ncw_inq_varid(ncid, xname, &varid_x);
    ncw_inq_varid(ncid, yname, &varid_y);
    ncw_inq_varndims(ncid, varid_x, &ndims);

    if (ndims == 2) {
        g->type = GRIDTYPE_CURV;
        ncw_inq_vardims(ncid, varid_x, 2, NULL, dimlen);
        if ((expected_nj > 0 && dimlen[IDX0] != expected_nj) || (expected_ni > 0 && dimlen[IDX1] != expected_ni))
            quit("%s,%s: dimensions of variable \"%s\" do not match grid dimensions of coordinate \"%s\"", fname_var, grdname, varname, xname);

        g->ni = dimlen[IDX1];
        g->nj = dimlen[IDX0];
        g->nij = g->ni * g->nj;
        g->x = malloc(g->nij * sizeof(float));
        g->y = malloc(g->nij * sizeof(float));
        ncu_readvarfloat(ncid, varid_x, g->nij, g->x);
        ncu_readvarfloat(ncid, varid_y, g->nij, g->y);
    } else if (ndims == 1) {
        ncw_inq_vardims(ncid, varid_x, 1, NULL, &dimlen[IDX1]);
        ncw_inq_vardims(ncid, varid_y, 1, NULL, &dimlen[IDX0]);

        if (expected_nj > 0) {
            if (dimlen[IDX1] != expected_ni || dimlen[IDX0] != expected_nj)
                quit("%s,%s: dimensions of variable \"%s\" do not match grid coordinate(s) \"%s\" or(and) \"%s\"", fname_var, grdname, varname, xname, yname);
            g->type = GRIDTYPE_RECT;
        } else if (expected_ni > 0) {
            if (dimlen[IDX0] != expected_ni || dimlen[IDX1] != expected_ni)
                quit("%s,%s: dimensions of variable \"%s\" do not match grid coordinate(s) \"%s\" or(and) \"%s\"", fname_var, grdname, varname, xname, yname);
            g->type = GRIDTYPE_VECT;
        } else {
            g->type = (dimlen[IDX0] != dimlen[IDX1]) ? GRIDTYPE_RECT : GRIDTYPE_VECT;
        }

        if (g->type == GRIDTYPE_RECT) {
            size_t i, j, ii;

            g->ni = dimlen[IDX1];
            g->nj = dimlen[IDX0];
            g->nij = g->ni * g->nj;
            g->x = malloc(g->nij * sizeof(float));
            g->y = malloc(g->nij * sizeof(float));
            ncu_readvarfloat(ncid, varid_x, g->ni, g->x);
            ncu_readvarfloat(ncid, varid_y, g->nj, g->y);

            for (ii = 0, j = 0; j < g->nj; ++j)
                for (i = 0; i < g->ni; ++i, ++ii)
                    g->x[ii] = g->x[i];
            for (ii = 0, j = 0; j < g->nj; ++j, ii += g->ni)
                g->y[ii] = g->y[j];
            for (ii = 0, j = 0; j < g->nj; ++j)
                for (i = 0; i < g->ni; ++i, ++ii)
                    g->y[ii] = g->y[j * g->ni];
        } else {
            g->ni = dimlen[IDX0];
            g->nj = 0;
            g->nij = g->ni;
            g->x = malloc(g->nij * sizeof(float));
            g->y = malloc(g->nij * sizeof(float));
            ncu_readvarfloat(ncid, varid_x, g->nij, g->x);
            ncu_readvarfloat(ncid, varid_y, g->nij, g->y);
        }
    } else {
        quit("%s: coordinate \"%s\" has unsupported number of dimensions (%d)", grdname, xname, ndims);
    }

    if (nkname != NULL) {
        int varid;

        ncw_inq_varid(ncid, nkname, &varid);
        if (g->nj > 0) {
            size_t nkdims[NDIMS2] = { g->nj, g->ni };

            ncw_check_vardims(ncid, varid, 2, nkdims);
        } else {
            size_t nkdims = g->ni;

            ncw_check_vardims(ncid, varid, 1, &nkdims);
        }
        g->nk = malloc(g->nij * sizeof(int));
        ncw_get_var_int(ncid, varid, g->nk);
    }
    ncw_close(ncid);

    if (verbose) {
        if (g->type == GRIDTYPE_CURV)
            printlog("    type = curvilinear\n");
        else if (g->type == GRIDTYPE_RECT)
            printlog("    type = rectangular\n");
        else if (g->type == GRIDTYPE_VECT)
            printlog("    type = vector (unstructured)\n");
        else
            quit("programming error");
    }
}

#if defined(MPI)
/** Broadcasts grid metadata and coordinate/mask arrays from rank 0 to all ranks.
 */
static void bcast_grid(grid_t* g)
{
    int meta[NDIMS3];
    int has_nk = 0;

    if (rank == 0) {
        meta[IDX0] = g->type;
        meta[IDX1] = (int) g->ni;
        meta[IDX2] = (int) g->nj;
        has_nk = (g->nk != NULL) ? 1 : 0;
    }

    MPI_Bcast(meta, NDIMS3, MPI_INT, 0, MPI_COMM_WORLD);
    MPI_Bcast(&has_nk, 1, MPI_INT, 0, MPI_COMM_WORLD);

    if (rank != 0) {
        memset(g, 0, sizeof(*g));
        g->type = meta[IDX0];
        g->ni = (size_t) meta[IDX1];
        g->nj = (size_t) meta[IDX2];
        g->nij = (g->nj > 0) ? g->ni * g->nj : g->ni;
        g->x = malloc(g->nij * sizeof(float));
        g->y = malloc(g->nij * sizeof(float));
        if (has_nk)
            g->nk = malloc(g->nij * sizeof(int));
    }

    MPI_Bcast(g->x, (int) g->nij, MPI_FLOAT, 0, MPI_COMM_WORLD);
    MPI_Bcast(g->y, (int) g->nij, MPI_FLOAT, 0, MPI_COMM_WORLD);
    if (has_nk)
        MPI_Bcast(g->nk, (int) g->nij, MPI_INT, 0, MPI_COMM_WORLD);
}
#endif

/** Projects source coordinates onto stereographic planes for each hemisphere
 * and records the maximum candidate points per hemisphere.
 */
static void project_src(grid_t* src, int separate, hemi_t hemi[NHEMI])
{
    int h;
    size_t i;

    for (h = 0; h < NHEMI; ++h) {
        hemi[h].xsrc = malloc(src->nij * sizeof(float));
        hemi[h].ysrc = malloc(src->nij * sizeof(float));
        hemi[h].max_points = 0;
    }

    for (i = 0; i < src->nij; ++i) {
        for (h = 0; h < NHEMI; ++h) {
            int in_hemi = !separate || (h == HEMI_SOUTH ? src->y[i] >= 0.0f : src->y[i] <= 0.0f);

            if (in_hemi && isfinite(src->x[i]) && isfinite(src->y[i])) {
                double xyz[NDIMS3];

                ll2xyz(src->x[i], hemi[h].sign * src->y[i], xyz);
                hemi[h].xsrc[i] = (float) (xyz[IDX0] / (1.0 - xyz[IDX2]));
                hemi[h].ysrc[i] = (float) (xyz[IDX1] / (1.0 - xyz[IDX2]));
                if (isfinite(hemi[h].xsrc[i]) && isfinite(hemi[h].ysrc[i]))
                    hemi[h].max_points++;
            } else {
                hemi[h].xsrc[i] = NAN;
                hemi[h].ysrc[i] = NAN;
            }
        }
    }
}

/** Projects destination coordinates onto active stereographic planes.
 */
static void project_dst(grid_t* dst, hemi_t hemi[NHEMI])
{
    int h;
    size_t i;

    for (h = 0; h < NHEMI; ++h) {
        if (!hemi[h].active)
            continue;
        hemi[h].xdst = malloc(dst->nij * sizeof(float));
        hemi[h].ydst = malloc(dst->nij * sizeof(float));

        for (i = 0; i < dst->nij; ++i) {
            double xyz[NDIMS3];

            ll2xyz(dst->x[i], hemi[h].sign * dst->y[i], xyz);
            hemi[h].xdst[i] = (float) (xyz[IDX0] / (1.0 - xyz[IDX2]));
            hemi[h].ydst[i] = (float) (xyz[IDX1] / (1.0 - xyz[IDX2]));
        }
    }
}

/** Packs valid source points for a given hemisphere into `hemi->points`
 * and records their source indices in `hemi->idx`.
 * If `vals` is NULL, packs `src->nk[i]` (used for mask transfer).
 * Returns the number of packed points.
 */
static int pack_points(grid_t* src, hemi_t* hemi, float* vals, int k, int skipfirstlast)
{
    int npoint = 0;
    int have_polar = 0;
    size_t i;

    if (!hemi->active)
        return 0;

    for (i = 0; i < src->nij; ++i) {
        point* p;

        if (skipfirstlast && (i % src->ni == 0 || i % src->ni == src->ni - 1))
            continue;
        if (vals != NULL) {
            if (src->nk != NULL && k >= src->nk[i])
                continue;
            if (!isfinite(vals[i]))
                continue;
        }
        if (!isfinite(hemi->xsrc[i]) || !isfinite(hemi->ysrc[i]))
            continue;

        if (hypot(hemi->xsrc[i], hemi->ysrc[i]) < POLAR_EPS) {
            if (have_polar)
                continue;
            have_polar = 1;
        }

        hemi->idx[npoint] = (int) i;
        p = &hemi->points[npoint++];
        p->x = hemi->xsrc[i];
        p->y = hemi->ysrc[i];
        p->z = (vals != NULL) ? vals[i] : src->nk[i];
    }

    return npoint;
}

/** Builds or reuses Delaunay triangulations for active hemispheres and
 * interpolates onto dst. If `is_mask` is non-zero, rounds interpolated values
 * into `dst->nk`. Otherwise writes interpolated values to `vdst` (leaving
 * uninterpolated cells as NAN for post-processing on rank 0).
 */
static void interpolate_hemispheres(grid_t* dst, hemi_t hemi[NHEMI], int npoints[NHEMI], int is_mask, int k, float* vdst, int* npoint_dst_out)
{
    int h;
    size_t i;
    int npoint_dst = 0;

    for (h = 0; h < NHEMI; ++h) {
        int n = npoints[h];

        if (!hemi[h].active || n == 0) {
            hemi_reset_cache(&hemi[h]);
            continue;
        }

        if (n == hemi[h].prev_npoint && hemi[h].d != NULL && memcmp(hemi[h].idx, hemi[h].prev_idx, (size_t) n * sizeof(int)) == 0) {
            if (hemi[h].interp != NULL)
                lpi_destroy(hemi[h].interp);
            hemi[h].interp = lpi_build(hemi[h].d);
        } else {
            hemi_reset_cache(&hemi[h]);
            hemi[h].d = delaunay_build(n, hemi[h].points, 0, NULL, 0, NULL);
            hemi[h].interp = lpi_build(hemi[h].d);
            memcpy(hemi[h].prev_idx, hemi[h].idx, (size_t) n * sizeof(int));
            hemi[h].prev_npoint = n;
        }
    }
    for (i = 0; i < dst->nij; ++i) {
        int hi = (dst->y[i] > 0.0f) ? HEMI_SOUTH : HEMI_NORTH;
        point p;

        if (!is_mask && dst->nk != NULL && k >= dst->nk[i])
            continue;
        npoint_dst++;
        p.z = NAN;
        if (hemi[hi].interp != NULL) {
            p.x = hemi[hi].xdst[i];
            p.y = hemi[hi].ydst[i];
            lpi_interpolate_point(hemi[hi].interp, &p);
        }
        if (is_mask) {
            if (isfinite(p.z))
                dst->nk[i] = (int) (p.z + 0.5);
        } else if (isfinite(p.z)) {
            vdst[i] = (float) p.z;
        }
    }
    if (npoint_dst_out != NULL)
        *npoint_dst_out = npoint_dst;
}

/**
 */
int main(int argc, char* argv[])
{
    char* fname_src = NULL;
    char* fname_dst = NULL;
    int nvar = 0;
    char** varnames = NULL;
    varinfo_t* vars = NULL;
    char* grdname_src = NULL;
    char* xname_src = NULL;
    char* yname_src = NULL;
    char* nkname_src = NULL;
    char* grdname_dst = NULL;
    char* xname_dst = NULL;
    char* yname_dst = NULL;
    char* nkname_dst = NULL;
    int k1 = -1, k2 = -1;
    int deflate = -1;
    int propagatedown = 0;
    int nanfill = 0;
    int skipfirstlast = 0;
    int transfermask = 0;
    int separate = 0;
    int verbose = VERBOSE_DEF;

    int ncid_src;
    grid_t src, dst;
    hemi_t hemi[NHEMI] = {
        {0, -1.0, 0, NULL, NULL, NULL, NULL, NULL, NULL, NULL, -1, NULL, NULL},
        {0, 1.0, 0, NULL, NULL, NULL, NULL, NULL, NULL, NULL, -1, NULL, NULL}
    };

    char fname_dst_tmp[MAXSTRLEN];
    int ncid_dst = -1;

    float* vsrc = NULL;
    float* vdst = NULL;
    float* vrecv = NULL;

    size_t max_nk = 0;
    int max_k2 = 0;
    size_t i;
    int v, h;

    parse_commandline(argc, argv, &fname_src, &fname_dst, &nvar, &varnames, &grdname_src, &xname_src, &yname_src, &nkname_src, &grdname_dst, &xname_dst, &yname_dst, &nkname_dst, &k1, &k2, &deflate, &propagatedown, &nanfill, &skipfirstlast, &transfermask, &separate, &verbose);

    if (fname_src == NULL)
        quit("no input file specified");
    if (fname_dst == NULL)
        quit("no output file specified");
    if (nvar == 0)
        quit("no variable name specified");
    if (grdname_src == NULL)
        quit("no input grid file specified");
    if (grdname_dst == NULL)
        quit("no output grid file specified");
    if (transfermask && nkname_src == NULL)
        quit("can not transfer source mask to destination (\"-t\") because source mask is not specified (\"<numlayers>\")");
    if (transfermask && nkname_dst != NULL)
        quit("can not both specify destination mask (\"%s\") and ask to transfer it from the source grid (\"-t\")", nkname_dst);
    if (k1 >= 0 && k2 >= 0 && k2 < k1)
        quit("nothing to do: k2 < k1");
    if (snprintf(fname_dst_tmp, MAXSTRLEN, "%s.tmp", fname_dst) >= MAXSTRLEN)
        quit("output file name \"%s\" exceeds maximum length", fname_dst);

#if defined(MPI)
    MPI_Init(&argc, &argv);
    MPI_Comm_size(MPI_COMM_WORLD, &nprocesses);
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
#endif

    if (verbose) {
        printlog("  %s v%s\n", PROGRAM_NAME, PROGRAM_VERSION);
        printlog("  GFU v%s\n", VERSION);
        if (verbose > 1 && rank == 0) {
            print_command(argc, argv);
            print_time("  ");
            fflush(stdout);
        }
#if defined(MPI)
        printlog("  MPI: initialised %d process(es)\n", nprocesses);
#endif
        printlog("  src = \"%s\"\n", fname_src);
        printlog("    varnames =");
        for (v = 0; v < nvar; ++v)
            printlog(" \"%s\"", varnames[v]);
        printlog("\n");
    }

    ncw_set_quitfn(quit);
    ncu_set_quitfn(quit);

    /*
     * src metadata for all variables
     */
    vars = calloc((size_t) nvar, sizeof(varinfo_t));
    ncw_open(fname_src, NC_NOWRITE, &ncid_src);

    for (v = 0; v < nvar; ++v) {
        varinfo_t* vi = &vars[v];

        vi->name = varnames[v];
        vi->unlimdimid_src = -1;
        vi->k1 = k1;
        vi->k2 = k2;

        ncw_inq_varid(ncid_src, vi->name, &vi->varid_src);
        ncw_inq_vardims(ncid_src, vi->varid_src, NDIMS4, &vi->ndims_src, vi->dimlen_src);
        ncw_inq_var(ncid_src, vi->varid_src, NULL, &vi->nctype, NULL, vi->dimids_src, NULL);

        if (ncw_var_hasunlimdim(ncid_src, vi->varid_src)) {
            ncw_inq_unlimdim(ncid_src, &vi->unlimdimid_src);
            if (vi->dimlen_src[IDX0] != 1)
                quit("%s: %s: %s can not handle more than one record yet", fname_src, vi->name, PROGRAM_NAME);
        } else if (vi->ndims_src == NDIMS4) {
            if (vi->dimlen_src[IDX0] != 1)
                quit("%s: %s: %s requires the first dimension of a 4-dimensional variable to have size 1", fname_src, vi->name, PROGRAM_NAME);
            vi->unlimdimid_src = vi->dimids_src[IDX0];
        }

        if (verbose) {
            int d;

            printlog("    %s: size = ", vi->name);
            for (d = 0; d < vi->ndims_src; ++d)
                printlog("%zu%s", vi->dimlen_src[d], d < vi->ndims_src - 1 ? " x " : "\n");
        }
    }

    /*
     * read source & destination grids on rank 0 and broadcast
     */
    if (verbose)
        printlog("  src grid = \"%s\"\n", grdname_src);
    if (rank == 0)
        read_grid(grdname_src, xname_src, yname_src, nkname_src, fname_src, vars[IDX0].name, vars[IDX0].dimlen_src[vars[IDX0].ndims_src - 1], (vars[IDX0].ndims_src >= 2) ? vars[IDX0].dimlen_src[vars[IDX0].ndims_src - 2] : 0, verbose, &src);
#if defined(MPI)
    if (nprocesses > 1)
        bcast_grid(&src);
#endif

    /*
     * verify all variables match the source horizontal grid
     */
    for (v = 0; v < nvar; ++v) {
        varinfo_t* vi = &vars[v];

        if (src.nj > 0) {
            if (vi->ndims_src < 2 || vi->dimlen_src[vi->ndims_src - 1] != src.ni || vi->dimlen_src[vi->ndims_src - 2] != src.nj)
                quit("%s,%s: horizontal dimensions of variable \"%s\" do not match source grid (%zu x %zu)", fname_src, grdname_src, vi->name, src.nj, src.ni);
        } else {
            if (vi->ndims_src < 1 || vi->dimlen_src[vi->ndims_src - 1] != src.ni)
                quit("%s,%s: horizontal dimension of variable \"%s\" does not match source grid (%zu)", fname_src, grdname_src, vi->name, src.ni);
        }
    }

    if (verbose) {
        printlog("  dst = \"%s\"\n", fname_dst);
        printlog("  dst grid = \"%s\"\n", grdname_dst);
    }
    if (rank == 0)
        read_grid(grdname_dst, xname_dst, yname_dst, nkname_dst, fname_dst, vars[IDX0].name, 0, 0, verbose, &dst);
#if defined(MPI)
    if (nprocesses > 1)
        bcast_grid(&dst);
#endif

    /*
     * create destination file and define all variables on rank 0
     */
    if (rank == 0) {
        ncw_create(fname_dst_tmp, NC_CLOBBER | NC_NETCDF4, &ncid_dst);
        ncw_copy_atts(ncid_src, NC_GLOBAL, ncid_dst, NC_GLOBAL);
        {
            char* cmd = get_command(argc, argv);
            char attname[NC_MAX_NAME];
            char cwd[MAXSTRLEN];

            snprintf(attname, NC_MAX_NAME, "%s: command", PROGRAM_NAME);
            ncw_put_att_text(ncid_dst, NC_GLOBAL, attname, cmd);
            free(cmd);
            if (getcwd(cwd, MAXSTRLEN) != NULL) {
                snprintf(attname, NC_MAX_NAME, "%s: wdir", PROGRAM_NAME);
                ncw_put_att_text(ncid_dst, NC_GLOBAL, attname, cwd);
            }
        }
    }

    for (v = 0; v < nvar; ++v) {
        varinfo_t* vi = &vars[v];
        int ndims_dst;
        size_t dimlen_dst[NDIMS4];
        int dimids_dst[NDIMS4];
        int d, isrc;

        if ((src.nj == 0) == (dst.nj == 0))
            ndims_dst = vi->ndims_src;
        else if (src.nj > 0)
            ndims_dst = vi->ndims_src - 1;
        else
            ndims_dst = vi->ndims_src + 1;

        for (d = ndims_dst - 1, isrc = vi->ndims_src - 1; d >= 0; --d) {
            char dimname[NC_MAX_NAME];

            if (rank == 0)
                ncw_inq_dimname(ncid_src, vi->dimids_src[isrc], dimname);
            if (d == ndims_dst - 1) {
                dimlen_dst[d] = dst.ni;
                isrc--;
            } else if (d == ndims_dst - 2 && dst.nj > 0) {
                dimlen_dst[d] = dst.nj;
                if (src.nj > 0) {
                    isrc--;
                } else if (rank == 0) {
                    ncw_inq_dimname(ncid_src, vi->dimids_src[vi->ndims_src - 1], dimname);
                    if (strcmp(dimname, "i") == 0)
                        strcpy(dimname, "j");
                    else if (strcmp(dimname, "x") == 0)
                        strcpy(dimname, "y");
                    else if (strcmp(dimname, "lon") == 0)
                        strcpy(dimname, "lat");
                    else
                        strcpy(dimname, "dim1");
                }
            } else {
                if (d == ndims_dst - 2 && src.nj > 0) {
                    isrc--;
                    if (rank == 0)
                        ncw_inq_dimname(ncid_src, vi->dimids_src[isrc], dimname);
                }
                if (vi->dimids_src[isrc] == vi->unlimdimid_src) {
                    dimlen_dst[d] = 1;
                } else {
                    vi->nk = vi->dimlen_src[isrc];
                    if (vi->k1 < 0) {
                        dimlen_dst[d] = vi->dimlen_src[isrc];
                        vi->k1 = 0;
                        vi->k2 = (int) vi->nk - 1;
                    } else {
                        if (vi->k2 < 0)
                            vi->k2 = vi->k1;
                        if (vi->k2 >= (int) vi->nk)
                            quit("%s: %s: requested level k2 = %d exceeds nk = %zu", fname_src, vi->name, vi->k2, vi->nk);
                        dimlen_dst[d] = vi->k2 - vi->k1 + 1;
                    }
                }
                isrc--;
            }

            if (rank == 0) {
                if (!ncw_dim_exists(ncid_dst, dimname)) {
                    ncw_def_dim(ncid_dst, dimname, dimlen_dst[d], &dimids_dst[d]);
                } else {
                    size_t existing_len;

                    ncw_inq_dimid(ncid_dst, dimname, &dimids_dst[d]);
                    ncw_inq_dimlen(ncid_dst, dimids_dst[d], &existing_len);
                    if (existing_len != dimlen_dst[d])
                        quit("%s: dimension \"%s\" length mismatch (%zu vs %zu) across variables", fname_dst, dimname, existing_len, dimlen_dst[d]);
                }
            }
        }

        if (vi->nk == 0) {
            if (vi->k1 > 0)
                quit("%s: %s: requested level k1 = %d for a 2D variable", fname_src, vi->name, vi->k1);
            vi->nk = 1;
            vi->k1 = 0;
            vi->k2 = 0;
        }

        if (vi->nk > max_nk)
            max_nk = vi->nk;
        if (vi->k2 > max_k2)
            max_k2 = vi->k2;

        if (verbose) {
            printlog("    %s: dst size = ", vi->name);
            for (d = 0; d < ndims_dst; ++d)
                printlog("%zu%s", dimlen_dst[d], d < ndims_dst - 1 ? " x " : "\n");
        }

        if (rank == 0) {
            ncw_def_var(ncid_dst, vi->name, vi->nctype, ndims_dst, dimids_dst, &vi->varid_dst);
            ncw_copy_atts(ncid_src, vi->varid_src, ncid_dst, vi->varid_dst);
            if (deflate > 0)
                ncw_def_deflate(ncid_dst, 0, 1, deflate);
            else if (deflate == 0)
                ncw_def_deflate(ncid_dst, 0, 0, 0);
        }
    }

    if (rank == 0)
        ncw_enddef(ncid_dst);

    /*
     * adjust the layer mask if necessary
     */
    if (src.nk != NULL && max_nk > 1) {
        int doadjust = 1;

        for (i = 0; i < src.nij; ++i) {
            if (src.nk[i] > 1) {
                doadjust = 0;
                break;
            }
        }
        if (doadjust)
            for (i = 0; i < src.nij; ++i)
                if (src.nk[i] != 0)
                    src.nk[i] = (int) max_nk;
    }

    /*
     * stereographic projections
     */
    if (verbose)
        printlog("  converting src lon/lat to stereographic projections:\n");
    project_src(&src, separate, hemi);
    free(src.x);
    free(src.y);

    if (verbose)
        printlog("  converting dst lon/lat to stereographic projections:");
    for (i = 0; i < dst.nij; ++i) {
        if (dst.y[i] > 0.0f)
            hemi[HEMI_SOUTH].active = 1;
        else
            hemi[HEMI_NORTH].active = 1;
        if (hemi[HEMI_SOUTH].active && hemi[HEMI_NORTH].active)
            break;
    }
    if (verbose && !hemi[HEMI_NORTH].active)
        printlog("\n    (south only)");
    if (verbose && !hemi[HEMI_SOUTH].active)
        printlog("\n    (north only)");

    project_dst(&dst, hemi);
    free(dst.x);
    if (verbose)
        printlog("\n");

    for (h = 0; h < NHEMI; ++h) {
        if (hemi[h].active && hemi[h].max_points > 0) {
            size_t cap = (size_t) hemi[h].max_points;

            hemi[h].points = malloc(cap * sizeof(point));
            hemi[h].idx = malloc(cap * sizeof(int));
            hemi[h].prev_idx = malloc(cap * sizeof(int));
        }
    }

    /*
     * optional mask transfer (-t) on rank 0, then broadcast dst.nk
     */
    if (transfermask && dst.nk == NULL) {
        if (verbose)
            printlog("  building mask from src:");

        dst.nk = calloc(dst.nij, sizeof(int));
        if (rank == 0) {
            int npoints[NHEMI];

            for (h = 0; h < NHEMI; ++h)
                npoints[h] = pack_points(&src, &hemi[h], NULL, 0, skipfirstlast);
            interpolate_hemispheres(&dst, hemi, npoints, 1, 0, NULL, NULL);
        }
#if defined(MPI)
        MPI_Bcast(dst.nk, (int) dst.nij, MPI_INT, 0, MPI_COMM_WORLD);
#endif
        if (verbose)
            printlog("\n");
    }

    /*
     * layer-by-layer interpolation (outer k batch, inner variable loop)
     */
    if (verbose)
        printlog("  interpolating:");

    vsrc = malloc(src.nij * sizeof(float));
    vdst = malloc(dst.nij * sizeof(float));
    if (rank == 0) {
        if (nprocesses > 1)
            vrecv = malloc(dst.nij * sizeof(float));
        if (propagatedown) {
            for (v = 0; v < nvar; ++v) {
                if (vars[v].nk > 1) {
                    vars[v].vdst_last = malloc(dst.nij * sizeof(float));
                    for (i = 0; i < dst.nij; ++i)
                        vars[v].vdst_last[i] = NAN;
                }
            }
        }
    }

    {
        int min_k1 = vars[IDX0].k1;
        int k_base;

        for (v = 1; v < nvar; ++v)
            if (vars[v].k1 < min_k1)
                min_k1 = vars[v].k1;

        for (k_base = min_k1; k_base <= max_k2; k_base += nprocesses) {
            int my_k = k_base + rank;

            for (v = 0; v < nvar; ++v) {
                varinfo_t* vi = &vars[v];
                int my_active = (my_k >= vi->k1 && my_k <= vi->k2);
                int my_npoint_in = 0;
                int my_npoint_dst = 0;

                if (my_active) {
                    int npoints[NHEMI];

                    ncu_readfield_id(ncid_src, fname_src, vi->name, vi->varid_src, my_k, (int) src.ni, (int) src.nj, (int) vi->nk, vsrc);
                    for (h = 0; h < NHEMI; ++h)
                        npoints[h] = pack_points(&src, &hemi[h], vsrc, my_k, skipfirstlast);

                    for (i = 0; i < dst.nij; ++i)
                        vdst[i] = NAN;

                    my_npoint_in = npoints[HEMI_SOUTH] + npoints[HEMI_NORTH];
                    if (my_npoint_in > 0)
                        interpolate_hemispheres(&dst, hemi, npoints, 0, my_k, vdst, &my_npoint_dst);
                }

                if (rank == 0) {
                    int r;
                    int batch_end = k_base + nprocesses;

                    if (batch_end > max_k2 + 1)
                        batch_end = max_k2 + 1;

                    for (r = 0; k_base + r < batch_end; ++r) {
                        int cur_k = k_base + r;
                        float* vwrite = vdst;
                        int stats[NDIMS2] = { my_npoint_in, my_npoint_dst };
                        int npoint_filled = 0;

                        if (cur_k < vi->k1 || cur_k > vi->k2)
                            continue;

                        if (r > 0) {
#if defined(MPI)
                            MPI_Recv(vrecv, (int) dst.nij, MPI_FLOAT, r, cur_k * 2, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
                            MPI_Recv(stats, NDIMS2, MPI_INT, r, cur_k * 2 + 1, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
#endif
                            vwrite = vrecv;
                        }

                        for (i = 0; i < dst.nij; ++i) {
                            int active_dst = (dst.nk == NULL || cur_k < dst.nk[i]);

                            if (active_dst && isfinite(vwrite[i])) {
                                if (vi->vdst_last != NULL)
                                    vi->vdst_last[i] = vwrite[i];
                            } else if (active_dst && vi->vdst_last != NULL && isfinite(vi->vdst_last[i])) {
                                vwrite[i] = vi->vdst_last[i];
                                vi->npoint_filled_tot++;
                                npoint_filled++;
                            } else if (!nanfill) {
                                vwrite[i] = 0.0f;
                            }
                        }

                        ncu_writefield_id(ncid_dst, fname_dst_tmp, vi->name, vi->varid_dst, cur_k - vi->k1, (int) dst.ni, (int) dst.nj, vi->k2 - vi->k1 + 1, vwrite);
                        if (verbose == 1) {
                            printlog("%c", (cur_k + 1) % 10 ? '.' : '|');
                        } else if (verbose > 1) {
                            printlog("\n    %s: k = %d: %d in, %d out", vi->name, cur_k, stats[IDX0], stats[IDX1]);
                            if (npoint_filled > 0)
                                printlog(" (%d filled)", npoint_filled);
                        }
                    }
                } else if (my_active) {
#if defined(MPI)
                    int stats[NDIMS2] = { my_npoint_in, my_npoint_dst };

                    MPI_Send(vdst, (int) dst.nij, MPI_FLOAT, 0, my_k * 2, MPI_COMM_WORLD);
                    MPI_Send(stats, NDIMS2, MPI_INT, 0, my_k * 2 + 1, MPI_COMM_WORLD);
#endif
                }
            }
        }
    }
    ncw_close(ncid_src);
    if (rank == 0) {
        ncw_close(ncid_dst);
        file_rename(fname_dst_tmp, fname_dst);
    }
    if (verbose) {
        printlog("\n");
        printlog(" -> %s\n", fname_dst);
        if (verbose > 1) {
            for (v = 0; v < nvar; ++v)
                printlog(" %s: # cells filled = %d\n", vars[v].name, vars[v].npoint_filled_tot);
        }
        printlog(" finished\n");
    }
    for (h = 0; h < NHEMI; ++h) {
        hemi_reset_cache(&hemi[h]);
        free(hemi[h].points);
        free(hemi[h].idx);
        free(hemi[h].prev_idx);
        free(hemi[h].xsrc);
        free(hemi[h].ysrc);
        free(hemi[h].xdst);
        free(hemi[h].ydst);
    }
    for (v = 0; v < nvar; ++v)
        free(vars[v].vdst_last);
    free(vars);
    free(varnames);
    free(vsrc);
    free(vdst);
    free(vrecv);
    free(dst.y);
    free(src.nk);
    free(dst.nk);
#if defined(MPI)
    MPI_Finalize();
#endif
    return 0;
}
