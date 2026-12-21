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
#define PROGRAM_VERSION "0.20"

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

#define POLAR_EPS 1.0e-10

int nprocesses = 1;
int rank = 0;

typedef struct {
    char* name;
    int varid_src;
    int varid_dst;
    int ndims_src;
    size_t dimlen_src[4];
    int dimids_src[4];
    int recid_src;
    nc_type nctype;
    size_t nr;
    size_t nk;
    int r1;
    int r2;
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

typedef struct {
    int v;
    int r;
    int k;
} job_t;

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

static void usage(int status)
{
#if defined(MPI)
    printf("  Usage: [mpirun -np <ncpu>] %s -i <src> -o <dst> -v <var1> [<var2> ...] -gi <src grid> <lon> <lat> [<numlayers>] -go <dst grid> <lon> <lat> [<numlayers>] [-r r1 [r2]] [-k k1 [k2]] [-b] [-d <level>] [-m] [-n] [-s] [-t] [-V <level>]\n", PROGRAM_NAME);
#else
    printf("  Usage: %s -i <src> -o <dst> -v <var> [...] -gi <src grid> <lon> <lat> [<numlayers>] -go <dst grid> <lon> <lat> [<numlayers>] [-r r1 [r2]] [-k k1 [k2]] [-b] [-d <level>] [-m] [-n] [-s] [-t] [-V <level>]\n", PROGRAM_NAME);
#endif
    printf("         %s -v\n", PROGRAM_NAME);
    printf("  Options:\n");
    printf("    -i <src> -- source file\n");
    printf("    -o <dst> -- destination file (clobbed)\n");
    printf("    -v <var1> [var2 ...] -- variable(s) to interpolate (must share the\n");
    printf("                            same horizontal grid)\n");
    printf("    -gi <src grid> <lon> <lat> [<numlayers>] -- source grid\n");
    printf("    -go <dst grid> <lon> <lat> [<numlayers>] -- destination grid\n");
    printf("    -r r1 [r2] -- interpolate from record r1 to record r2 only\n");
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

static void parse_commandline(int argc, char* argv[], char** fname_src, char** fname_dst, int* nvar, char*** varnames, char** grdname_src, char** xname_src, char** yname_src, char** nkname_src, char** grdname_dst, char** xname_dst, char** yname_dst, char** nkname_dst, int* r1, int* r2, int* k1, int* k2, int* deflate, int* propagatedown, int* nanfill, int* skipfirstlast, int* transfermask, int* separate, int* verbose)
{
    int i;

    if (argc == 1)
        usage(0);

    if (argc == 2 && argv[1][0] == '-' && argv[1][1] == 'v' && argv[1][2] == '\0') {
        printf("  %s v%s\n", PROGRAM_NAME, PROGRAM_VERSION);
        printf("  GFU v%s\n", VERSION);
        exit(0);
    }

    i = 1;
    while (i < argc) {
        if (argv[i][0] != '-') {
            printf("  error: argument \"%s\" does not follow usage\n", argv[i]);
            usage(1);
        }
        if (strcmp(&argv[i][1], "i") == 0) {
            i++;
            if (i == argc || argv[i][0] == '-')
                quit("no file name found after \"-i\"");
            *fname_src = argv[i++];
        } else if (strcmp(&argv[i][1], "o") == 0) {
            i++;
            if (i == argc || argv[i][0] == '-')
                quit("no file name found after \"-o\"");
            *fname_dst = argv[i++];
        } else if (strcmp(&argv[i][1], "v") == 0) {
            i++;
            if (i == argc || argv[i][0] == '-')
                quit("no variable name found after \"-v\"");
            while (i < argc && argv[i][0] != '-') {
                if (*nvar % NVAR_INC == 0)
                    *varnames = realloc(*varnames, (size_t) (*nvar + NVAR_INC) * sizeof(char*));
                (*varnames)[*nvar] = argv[i++];
                (*nvar)++;
            }
        } else if (strcmp(&argv[i][1], "gi") == 0) {
            i++;
            if (i == argc || argv[i][0] == '-')
                quit("no file name found after \"-gi\"");
            *grdname_src = argv[i++];
            if (i == argc || argv[i][0] == '-')
                quit("no X coordinate name found after \"-gi\"");
            *xname_src = argv[i++];
            if (i == argc || argv[i][0] == '-')
                quit("no Y coordinate name found after \"-gi\"");
            *yname_src = argv[i++];
            if (i < argc && argv[i][0] != '-')
                *nkname_src = argv[i++];
        } else if (strcmp(&argv[i][1], "go") == 0) {
            i++;
            if (i == argc || argv[i][0] == '-')
                quit("no file name found after \"-go\"");
            *grdname_dst = argv[i++];
            if (i == argc || argv[i][0] == '-')
                quit("no X coordinate name found after \"-go\"");
            *xname_dst = argv[i++];
            if (i == argc || argv[i][0] == '-')
                quit("no Y coordinate name found after \"-go\"");
            *yname_dst = argv[i++];
            if (i < argc && argv[i][0] != '-')
                *nkname_dst = argv[i++];
        } else if (strcmp(&argv[i][1], "r") == 0) {
            i++;
            if (i == argc || argv[i][0] == '-')
                quit("no record found after \"-r\"");
            if (!str2int(argv[i++], r1))
                quit("could not convert \"%s\" to int", argv[i - 1]);
            if (i < argc && argv[i][0] != '-') {
                if (!str2int(argv[i++], r2))
                    quit("could not convert \"%s\" to int", argv[i - 1]);
            }
        } else if (strcmp(&argv[i][1], "k") == 0) {
            i++;
            if (i == argc || argv[i][0] == '-')
                quit("no level found after \"-k\"");
            if (!str2int(argv[i++], k1))
                quit("could not convert \"%s\" to int", argv[i - 1]);
            if (i < argc && argv[i][0] != '-') {
                if (!str2int(argv[i++], k2))
                    quit("could not convert \"%s\" to int", argv[i - 1]);
            }
        } else if (strcmp(&argv[i][1], "d") == 0) {
            i++;
            if (i == argc || argv[i][0] == '-')
                quit("no deflation level found after \"-d\"");
            if (!str2int(argv[i++], deflate))
                quit("could not convert \"%s\" to int", argv[i - 1]);
        } else if (strcmp(&argv[i][1], "V") == 0) {
            i++;
            if (i == argc || argv[i][0] == '-')
                quit("no verbosity level found after \"-V\"");
            if (!str2int(argv[i++], verbose))
                quit("could not convert \"%s\" to int", argv[i - 1]);
        } else if (strcmp(&argv[i][1], "b") == 0) {
            *skipfirstlast = 1;
            i++;
        } else if (strcmp(&argv[i][1], "m") == 0) {
            *nanfill = 1;
            i++;
        } else if (strcmp(&argv[i][1], "n") == 0) {
            *propagatedown = 1;
            i++;
        } else if (strcmp(&argv[i][1], "t") == 0) {
            *transfermask = 1;
            i++;
        } else if (strcmp(&argv[i][1], "s") == 0) {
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
static void ll2xyz(double lon, double lat, double out[3])
{
    double rlon = lon * DEG2RAD;
    double rlat = lat * DEG2RAD;
    double coslat = cos(rlat);

    out[0] = sin(rlon) * coslat;
    out[1] = cos(rlon) * coslat;
    out[2] = sin(rlat);
}

/** Reads horizontal grid coordinates and optional vertical layer mask.
 * If expected_ni > 0 or expected_nj > 0, validates grid dimensions against them.
 */
static void read_grid(char* grdname, char* xname, char* yname, char* nkname, char* fname_var, char* varname, size_t expected_ni, size_t expected_nj, int verbose, grid_t* g)
{
    int ncid, varid_x, varid_y, ndims;
    size_t dimlen[2];

    memset(g, 0, sizeof(*g));
    ncw_open(grdname, NC_NOWRITE, &ncid);
    ncw_inq_varid(ncid, xname, &varid_x);
    ncw_inq_varid(ncid, yname, &varid_y);
    ncw_inq_varndims(ncid, varid_x, &ndims);

    if (ndims == 2) {
        g->type = GRIDTYPE_CURV;
        ncw_inq_vardims(ncid, varid_x, 2, NULL, dimlen);
        if ((expected_nj > 0 && dimlen[0] != expected_nj) || (expected_ni > 0 && dimlen[1] != expected_ni))
            quit("%s,%s: dimensions of variable \"%s\" do not match grid dimensions of coordinate \"%s\"", fname_var, grdname, varname, xname);

        g->ni = dimlen[1];
        g->nj = dimlen[0];
        g->nij = g->ni * g->nj;
        g->x = malloc(g->nij * sizeof(float));
        g->y = malloc(g->nij * sizeof(float));
        ncu_readvarfloat(ncid, varid_x, g->nij, g->x);
        ncu_readvarfloat(ncid, varid_y, g->nij, g->y);
    } else if (ndims == 1) {
        ncw_inq_vardims(ncid, varid_x, 1, NULL, &dimlen[1]);
        ncw_inq_vardims(ncid, varid_y, 1, NULL, &dimlen[0]);

        if (expected_nj > 0) {
            if (dimlen[1] != expected_ni || dimlen[0] != expected_nj)
                quit("%s,%s: dimensions of variable \"%s\" do not match grid coordinate(s) \"%s\" or(and) \"%s\"", fname_var, grdname, varname, xname, yname);
            g->type = GRIDTYPE_RECT;
        } else if (expected_ni > 0) {
            if (dimlen[0] != expected_ni || dimlen[1] != expected_ni)
                quit("%s,%s: dimensions of variable \"%s\" do not match grid coordinate(s) \"%s\" or(and) \"%s\"", fname_var, grdname, varname, xname, yname);
            g->type = GRIDTYPE_VECT;
        } else {
            g->type = (dimlen[0] != dimlen[1]) ? GRIDTYPE_RECT : GRIDTYPE_VECT;
        }

        if (g->type == GRIDTYPE_RECT) {
            size_t i, j, ii;

            g->ni = dimlen[1];
            g->nj = dimlen[0];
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
            g->ni = dimlen[0];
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
            size_t nkdims[2] = { g->nj, g->ni };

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
    int meta[3];
    int has_nk = 0;

    if (rank == 0) {
        meta[0] = g->type;
        meta[1] = (int) g->ni;
        meta[2] = (int) g->nj;
        has_nk = (g->nk != NULL) ? 1 : 0;
    }

    MPI_Bcast(meta, 3, MPI_INT, 0, MPI_COMM_WORLD);
    MPI_Bcast(&has_nk, 1, MPI_INT, 0, MPI_COMM_WORLD);

    if (rank != 0) {
        memset(g, 0, sizeof(*g));
        g->type = meta[0];
        g->ni = (size_t) meta[1];
        g->nj = (size_t) meta[2];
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
                double xyz[3];

                ll2xyz(src->x[i], hemi[h].sign * src->y[i], xyz);
                hemi[h].xsrc[i] = (float) (xyz[0] / (1.0 - xyz[2]));
                hemi[h].ysrc[i] = (float) (xyz[1] / (1.0 - xyz[2]));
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
            double xyz[3];

            ll2xyz(dst->x[i], hemi[h].sign * dst->y[i], xyz);
            hemi[h].xdst[i] = (float) (xyz[0] / (1.0 - xyz[2]));
            hemi[h].ydst[i] = (float) (xyz[1] / (1.0 - xyz[2]));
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

static void copy_record_coords(int ncid_src, int ncid_dst, int recid_src, int r1, int r2)
{
    int nvars, vid;
    char recname[NC_MAX_NAME];
    int recid_dst;

    if (recid_src < 0)
        return;
    ncw_inq_dimname(ncid_src, recid_src, recname);
    if (!ncw_dim_exists(ncid_dst, recname))
        return;
    ncw_inq_dimid(ncid_dst, recname, &recid_dst);

    ncw_inq_nvars(ncid_src, &nvars);
    for (vid = 0; vid < nvars; ++vid) {
        char varname[NC_MAX_NAME];
        nc_type vtype;
        int ndims;
        int dimids[NC_MAX_DIMS];

        ncw_inq_var(ncid_src, vid, varname, &vtype, &ndims, dimids, NULL);
        if (ndims == 1 && dimids[0] == recid_src && !ncw_var_exists(ncid_dst, varname)) {
            int vid_dst;
            size_t tsize = ncw_sizeof(vtype);
            size_t start_src = (size_t) r1;
            size_t start_dst = 0;
            size_t count = (size_t) (r2 - r1 + 1);
            void* buf = malloc(count * tsize);

            ncw_redef(ncid_dst);
            ncw_def_var(ncid_dst, varname, vtype, 1, &recid_dst, &vid_dst);
            ncw_copy_atts(ncid_src, vid, ncid_dst, vid_dst);
            ncw_enddef(ncid_dst);

            ncw_get_vara(ncid_src, vid, &start_src, &count, buf);
            ncw_put_vara(ncid_dst, vid_dst, &start_dst, &count, buf);
            free(buf);
        }
    }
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
    int r1 = -1, r2 = -1;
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
    size_t i;
    int v, h;

    parse_commandline(argc, argv, &fname_src, &fname_dst, &nvar, &varnames, &grdname_src, &xname_src, &yname_src, &nkname_src, &grdname_dst, &xname_dst, &yname_dst, &nkname_dst, &r1, &r2, &k1, &k2, &deflate, &propagatedown, &nanfill, &skipfirstlast, &transfermask, &separate, &verbose);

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
    if (r1 >= 0 && r2 >= 0 && r2 < r1)
        quit("nothing to do: r2 < r1");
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

    vars = calloc((size_t) nvar, sizeof(varinfo_t));
    ncw_open(fname_src, NC_NOWRITE, &ncid_src);

    for (v = 0; v < nvar; ++v) {
        varinfo_t* vi = &vars[v];

        vi->name = varnames[v];
        vi->recid_src = -1;
        vi->r1 = r1;
        vi->r2 = r2;
        vi->k1 = k1;
        vi->k2 = k2;

        ncw_inq_varid(ncid_src, vi->name, &vi->varid_src);
        ncw_inq_vardims(ncid_src, vi->varid_src, 4, &vi->ndims_src, vi->dimlen_src);
        ncw_inq_var(ncid_src, vi->varid_src, NULL, &vi->nctype, NULL, vi->dimids_src, NULL);

        if (ncw_var_hasunlimdim(ncid_src, vi->varid_src) || vi->ndims_src == 4) {
            vi->recid_src = vi->dimids_src[0];
            vi->nr = vi->dimlen_src[0];
            if (vi->nr == 0)
                quit("%s: %s: empty record dimension", fname_src, vi->name);
        }

        if (verbose) {
            int d;

            printlog("    %s: size = ", vi->name);
            for (d = 0; d < vi->ndims_src; ++d)
                printlog("%zu%s", vi->dimlen_src[d], d < vi->ndims_src - 1 ? " x " : "\n");
        }
    }

    if (verbose)
        printlog("  src grid = \"%s\"\n", grdname_src);
    if (rank == 0)
        read_grid(grdname_src, xname_src, yname_src, nkname_src, fname_src, vars[0].name, vars[0].dimlen_src[vars[0].ndims_src - 1], (vars[0].ndims_src >= 2) ? vars[0].dimlen_src[vars[0].ndims_src - 2] : 0, verbose, &src);
#if defined(MPI)
    if (nprocesses > 1)
        bcast_grid(&src);
#endif

    for (v = 0; v < nvar; ++v) {
        varinfo_t* vi = &vars[v];

        if (src.nj > 0) {
            if (vi->ndims_src < 2 || vi->dimlen_src[vi->ndims_src - 1] != src.ni || vi->dimlen_src[vi->ndims_src - 2] != src.nj)
                quit("%s,%s: horizontal dimensions of variable \"%s\" do not match source grid (%zu x %zu)", fname_src, grdname_src, vi->name, src.nj, src.ni);
            if (vi->ndims_src == 3 && vi->recid_src < 0 && vi->dimlen_src[0] == 1) {
                /* Check if another variable treats dimids_src[0] as a record dimension */
                int v2;

                for (v2 = 0; v2 < nvar; ++v2)
                    if (vars[v2].recid_src == vi->dimids_src[0]) {
                        vi->recid_src = vi->dimids_src[0];
                        vi->nr = 1;
                        break;
                    }
            }
        } else {
            if (vi->ndims_src < 1 || vi->dimlen_src[vi->ndims_src - 1] != src.ni)
                quit("%s,%s: horizontal dimension of variable \"%s\" do not match source grid (%zu)", fname_src, grdname_src, vi->name, src.ni);
            if (vi->ndims_src == 3 && vi->recid_src < 0) {
                vi->recid_src = vi->dimids_src[0];
                vi->nr = vi->dimlen_src[0];
            }
        }
    }

    if (verbose) {
        printlog("  dst = \"%s\"\n", fname_dst);
        printlog("  dst grid = \"%s\"\n", grdname_dst);
    }
    if (rank == 0)
        read_grid(grdname_dst, xname_dst, yname_dst, nkname_dst, fname_dst, vars[0].name, 0, 0, verbose, &dst);
#if defined(MPI)
    if (nprocesses > 1)
        bcast_grid(&dst);
#endif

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
        size_t dimlen_dst[4];
        int dimids_dst[4];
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
                if (vi->dimids_src[isrc] == vi->recid_src) {
                    if (vi->r1 < 0) {
                        vi->r1 = 0;
                        vi->r2 = (int) vi->nr - 1;
                    } else {
                        if (vi->r2 < 0)
                            vi->r2 = vi->r1;
                        if (vi->r2 >= (int) vi->nr)
                            quit("%s: %s: requested record r2 = %d exceeds nr = %zu", fname_src, vi->name, vi->r2, vi->nr);
                    }
                    dimlen_dst[d] = (size_t) (vi->r2 - vi->r1 + 1);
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
                        dimlen_dst[d] = (size_t) (vi->k2 - vi->k1 + 1);
                    }
                }
                isrc--;
            }

            if (rank == 0) {
                if (!ncw_dim_exists(ncid_dst, dimname)) {
                    size_t def_len = (vi->recid_src >= 0 && d == 0 && ncw_var_hasunlimdim(ncid_src, vi->varid_src)) ? NC_UNLIMITED : dimlen_dst[d];

                    ncw_def_dim(ncid_dst, dimname, def_len, &dimids_dst[d]);
                } else {
                    size_t existing_len;
                    int unlim_dst = -1;

                    ncw_inq_dimid(ncid_dst, dimname, &dimids_dst[d]);
                    ncw_inq_unlimdim(ncid_dst, &unlim_dst);
                    if (dimids_dst[d] != unlim_dst) {
                        ncw_inq_dimlen(ncid_dst, dimids_dst[d], &existing_len);
                        if (existing_len != dimlen_dst[d])
                            quit("%s: dimension \"%s\" length mismatch (%zu vs %zu) across variables", fname_dst, dimname, existing_len, dimlen_dst[d]);
                    }
                }
            }
        }

        if (vi->nr == 0) {
            if (vi->r1 > 0)
                quit("%s: %s: requested record r1 = %d for a non-record variable", fname_src, vi->name, vi->r1);
            vi->nr = 1;
            vi->r1 = 0;
            vi->r2 = 0;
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

    if (rank == 0) {
        ncw_enddef(ncid_dst);
        for (v = 0; v < nvar; ++v)
            if (vars[v].recid_src >= 0)
                copy_record_coords(ncid_src, ncid_dst, vars[v].recid_src, vars[v].r1, vars[v].r2);
    }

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
     * flattened (v, r, k) interpolation across all MPI ranks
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
        int njobs = 0;
        job_t* jobs = NULL;
        int jid = 0;
        int job_base;
        int prev_r = -1;

        for (v = 0; v < nvar; ++v)
            njobs += (vars[v].r2 - vars[v].r1 + 1) * (vars[v].k2 - vars[v].k1 + 1);

        jobs = malloc((size_t) njobs * sizeof(job_t));
        for (v = 0; v < nvar; ++v) {
            int r_idx, k_idx;

            for (r_idx = vars[v].r1; r_idx <= vars[v].r2; ++r_idx) {
                for (k_idx = vars[v].k1; k_idx <= vars[v].k2; ++k_idx) {
                    jobs[jid].v = v;
                    jobs[jid].r = r_idx;
                    jobs[jid].k = k_idx;
                    jid++;
                }
            }
        }

        for (job_base = 0; job_base < njobs; job_base += nprocesses) {
            int my_job = job_base + rank;
            int my_npoint_in = 0;
            int my_npoint_dst = 0;

            if (my_job < njobs) {
                job_t* jb = &jobs[my_job];
                varinfo_t* vi = &vars[jb->v];
                int npoints[NHEMI];
                int rec_arg = (vi->recid_src >= 0) ? jb->r : -1;

                ncu_readfield_record_id(ncid_src, fname_src, vi->name, vi->varid_src, rec_arg, jb->k, (int) src.ni, (int) src.nj, (int) vi->nk, vsrc);
                for (h = 0; h < NHEMI; ++h)
                    npoints[h] = pack_points(&src, &hemi[h], vsrc, jb->k, skipfirstlast);

                for (i = 0; i < dst.nij; ++i)
                    vdst[i] = NAN;

                my_npoint_in = npoints[HEMI_SOUTH] + npoints[HEMI_NORTH];
                if (my_npoint_in > 0)
                    interpolate_hemispheres(&dst, hemi, npoints, 0, jb->k, vdst, &my_npoint_dst);
            }

            if (rank == 0) {
                int slot;
                int batch_end = job_base + nprocesses;

                if (batch_end > njobs)
                    batch_end = njobs;

                for (slot = 0; job_base + slot < batch_end; ++slot) {
                    int cur_job = job_base + slot;
                    job_t* jb = &jobs[cur_job];
                    varinfo_t* vi = &vars[jb->v];
                    float* vwrite = vdst;
                    int stats[2] = { my_npoint_in, my_npoint_dst };
                    int npoint_filled = 0;
                    int rec_dst = (vi->recid_src >= 0) ? (jb->r - vi->r1) : -1;

                    if (slot > 0) {
#if defined(MPI)
                        MPI_Recv(vrecv, (int) dst.nij, MPI_FLOAT, slot, cur_job * 2, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
                        MPI_Recv(stats, 2, MPI_INT, slot, cur_job * 2 + 1, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
#endif
                        vwrite = vrecv;
                    }

                    if (vi->vdst_last != NULL && jb->r != prev_r) {
                        for (i = 0; i < dst.nij; ++i)
                            vi->vdst_last[i] = NAN;
                        prev_r = jb->r;
                    }

                    for (i = 0; i < dst.nij; ++i) {
                        int active_dst = (dst.nk == NULL || jb->k < dst.nk[i]);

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

                    ncu_writefield_record_id(ncid_dst, fname_dst_tmp, vi->name, vi->varid_dst, rec_dst, jb->k - vi->k1, (int) dst.ni, (int) dst.nj, vi->k2 - vi->k1 + 1, vwrite);
                    if (verbose == 1) {
                        printlog("%c", (cur_job + 1) % 10 ? '.' : '|');
                    } else if (verbose > 1) {
                        if (vi->recid_src >= 0)
                            printlog("\n    %s: r = %d, k = %d: %d in, %d out", vi->name, jb->r, jb->k, stats[0], stats[1]);
                        else
                            printlog("\n    %s: k = %d: %d in, %d out", vi->name, jb->k, stats[0], stats[1]);
                        if (npoint_filled > 0)
                            printlog(" (%d filled)", npoint_filled);
                    }
                }
            } else if (my_job < njobs) {
#if defined(MPI)
                int stats[2] = { my_npoint_in, my_npoint_dst };

                MPI_Send(vdst, (int) dst.nij, MPI_FLOAT, 0, my_job * 2, MPI_COMM_WORLD);
                MPI_Send(stats, 2, MPI_INT, 0, my_job * 2 + 1, MPI_COMM_WORLD);
#endif
            }
        }
        free(jobs);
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
