/******************************************************************************
 *
 * File:        calc_orcavel.c
 *
 * Created:     05/12/2026
 *
 * Authors:     Pavel Sakov
 *              Bureau of Meteorology
 *
 * Description: CALC_ORCAVEL interpolates NEMO ORCA C-grid (U, V) velocity
 *              components onto the T-grid and outputs either speed |V| or
 *              (u, v) components.
 *
 *****************************************************************************/

#include <stdio.h>
#include <stdlib.h>
#include <stdarg.h>
#include <string.h>
#include <assert.h>
#include <math.h>
#include <stdint.h>
#include <limits.h>
#include "ncw.h"
#include "ncutils.h"
#include "utils.h"
#include "version.h"

#define PROGRAM_NAME "calc_orcavel"
#define PROGRAM_VERSION "0.01"

/**
 */
static void usage(int status)
{
    printf("  Usage: %s -u <u dump> -v <v dump> -o <output> [-k <level>] [-m <mask dump> <var>] [-c] [-f]\n", PROGRAM_NAME);
    printf("         %s -v\n", PROGRAM_NAME);
    printf("  Options:\n");
    printf("    -u <u dump>           -- input U dump on ORCA u-grid\n");
    printf("    -v <v dump>           -- input V dump on ORCA v-grid\n");
    printf("    -o <output>           -- output file name\n");
    printf("    -k <level>            -- at this level only\n");
    printf("    -m <mask dump> <var>  -- T-grid layer mask (where var(j,i) <= k set output to 0)\n");
    printf("    -c                    -- output U and V components on t-grid (default: |V|)\n");
    printf("    -f                    -- overwrite the output file if exists\n");
    printf("    -v                    -- print version and exit\n");
    exit(status);
}

/**
 */
static void parse_commandline(int argc, char* argv[], char** ufname, char** vfname, char** ofname, int* force, int* K, int* docomponents, char** maskfname, char** maskvarname)
{
    int i;

    if (argc == 1)
        usage(0);

    if (argc == 2 && strcmp(argv[1], "-v") == 0) {
        printf("  %s v%s\n", PROGRAM_NAME, PROGRAM_VERSION);
        printf("  GFU v%s\n", VERSION);
        exit(0);
    }

    i = 1;
    while (i < argc) {
        if (argv[i][0] != '-')
            usage(1);
        if (strcmp(argv[i], "-u") == 0) {
            i++;
            if (i >= argc || argv[i][0] == '-')
                quit("no file name specified after \"-u\"");
            *ufname = argv[i++];
        } else if (strcmp(argv[i], "-v") == 0) {
            i++;
            if (i >= argc || argv[i][0] == '-')
                quit("no file name specified after \"-v\"");
            *vfname = argv[i++];
        } else if (strcmp(argv[i], "-k") == 0) {
            i++;
            if (i >= argc || argv[i][0] == '-')
                quit("no level specified after \"-k\"");
            if (!str2int(argv[i++], K))
                quit("could not convert \"%s\" to int", argv[i - 1]);
        } else if (strcmp(argv[i], "-o") == 0) {
            i++;
            if (i >= argc || argv[i][0] == '-')
                quit("no output file specified after \"-o\"");
            *ofname = argv[i++];
        } else if (strcmp(argv[i], "-f") == 0) {
            *force = 1;
            i++;
        } else if (strcmp(argv[i], "-c") == 0) {
            *docomponents = 1;
            i++;
        } else if (strcmp(argv[i], "-m") == 0) {
            i++;
            if (i >= argc || argv[i][0] == '-')
                quit("no mask file specified after \"-m\"");
            *maskfname = argv[i++];
            if (i >= argc || argv[i][0] == '-')
                quit("no mask variable specified after \"-m\"");
            *maskvarname = argv[i++];
        } else
            usage(1);
    }
}

/** Interpolates C-grid (u, v) onto T-grid for layer `k`, applying ORCA E-W
 ** cyclic halos and T-pivot North Fold boundary conditions.
 */
static void interp_layer(size_t ni, size_t nj, int k, float** u, float** v, int** mask, int docomponents, float** vabs, float** uout, float** vout)
{
    size_t i, j;

    /*
     * Populate input E-W cyclic halo columns (i = 0 mirrors ni - 2, i = ni - 
     * 1 mirrors 1) 
     */
    for (j = 0; j < nj; ++j) {
        u[j][0] = u[j][ni - 2];
        u[j][ni - 1] = u[j][1];
        v[j][0] = v[j][ni - 2];
        v[j][ni - 1] = v[j][1];
    }

    /*
     * Interior domain: j = 1 .. nj - 2, i = 1 .. ni - 2 
     */
    for (j = 1; j < nj - 1; ++j) {
        for (i = 1; i < ni - 1; ++i) {
            float uu = 0.0f;
            float vv = 0.0f;

            if (mask == NULL) {
                uu = 0.5f * (u[j][i - 1] + u[j][i]);
                vv = 0.5f * (v[j - 1][i] + v[j][i]);
            } else if (mask[j][i] > k) {
                float uw = (mask[j][i - 1] > k && isfinite(u[j][i - 1])) ? u[j][i - 1] : 0.0f;
                float ue = (mask[j][i + 1] > k && isfinite(u[j][i])) ? u[j][i] : 0.0f;
                float vs = (mask[j - 1][i] > k && isfinite(v[j - 1][i])) ? v[j - 1][i] : 0.0f;
                float vn = (mask[j + 1][i] > k && isfinite(v[j][i])) ? v[j][i] : 0.0f;

                uu = 0.5f * (uw + ue);
                vv = 0.5f * (vs + vn);
            }

            if (!docomponents) {
                vabs[j][i] = hypotf(uu, vv);
            } else {
                uout[j][i] = uu;
                vout[j][i] = vv;
            }
        }
    }

    /*
     * Southern boundary (j = 0): solid land on global ORCA grids 
     */
    for (i = 0; i < ni; ++i) {
        if (!docomponents) {
            vabs[0][i] = 0.0f;
        } else {
            uout[0][i] = 0.0f;
            vout[0][i] = 0.0f;
        }
    }

    /*
     * East-West cyclic halo columns on interior rows 
     */
    for (j = 1; j < nj - 1; ++j) {
        if (!docomponents) {
            vabs[j][0] = vabs[j][ni - 2];
            vabs[j][ni - 1] = vabs[j][1];
        } else {
            uout[j][0] = uout[j][ni - 2];
            uout[j][ni - 1] = uout[j][1];
            vout[j][0] = vout[j][ni - 2];
            vout[j][ni - 1] = vout[j][1];
        }
    }

    /*
     * Northern boundary (j = nj - 1): ORCA T-pivot North Fold across j = nj
     * - 3 
     */
    if (nj >= 3 && ni >= 3) {
        size_t top = nj - 1;
        size_t fold = nj - 3;

        for (i = 1; i < ni; ++i) {
            if (!docomponents) {
                vabs[top][i] = vabs[fold][ni - i];
            } else {
                uout[top][i] = -uout[fold][ni - i];
                vout[top][i] = -vout[fold][ni - i];
            }
        }
        if (!docomponents) {
            vabs[top][0] = vabs[top][ni - 2];
        } else {
            uout[top][0] = uout[top][ni - 2];
            vout[top][0] = vout[top][ni - 2];
        }
    }
}

/**
 */
int main(int argc, char* argv[])
{
    char* ufname = NULL;
    char* vfname = NULL;
    char* ofname = NULL;
    int K = -1;
    int force = 0;
    int docomponents = 0;
    char* maskfname = NULL;
    char* maskvarname = NULL;

    int ncid_u, varid_u, ndims_u;
    size_t dimlen_u[4];

    int ncid_v, varid_v, ndims_v;
    size_t dimlen_v[4];

    int shuffle, deflate, deflate_level;

    size_t ni = 0, nj = 0, nk = 0;

    int ncid_o, varid_o, varid_o2 = -1;
    int dimids_o[3];

    float** v = NULL;
    float** u = NULL;
    float** vabs = NULL;
    float** uout = NULL;
    float** vout = NULL;
    int** mask = NULL;

    int k, k1, k2;

    parse_commandline(argc, argv, &ufname, &vfname, &ofname, &force, &K, &docomponents, &maskfname, &maskvarname);
    if (ufname == NULL)
        quit("u dump not defined");
    if (vfname == NULL)
        quit("v dump not defined");
    if (ofname == NULL)
        quit("output file not defined");

    ncw_set_quitfn(quit);
    ncu_set_quitfn(quit);

    printf("  %s v%s\n", PROGRAM_NAME, PROGRAM_VERSION);
    printf("  GFU v%s\n", VERSION);
    printf("    u fname = %s\n", ufname);
    printf("    v fname = %s\n", vfname);
    printf("    output fname = %s\n", ofname);

    printf("  getting grid size:");

    ncw_open(ufname, NC_NOWRITE, &ncid_u);
    ncw_inq_varid(ncid_u, "u", &varid_u);
    ncw_inq_vardims(ncid_u, varid_u, 4, &ndims_u, dimlen_u);
    assert(ndims_u >= 3);
    if (ndims_u == 4)
        assert(dimlen_u[0] == 1);
    ni = dimlen_u[ndims_u - 1];
    nj = dimlen_u[ndims_u - 2];
    nk = dimlen_u[ndims_u - 3];

    ncw_open(vfname, NC_NOWRITE, &ncid_v);
    ncw_inq_varid(ncid_v, "v", &varid_v);
    ncw_inq_vardims(ncid_v, varid_v, 4, &ndims_v, dimlen_v);
    assert(ndims_v >= 3);
    if (ndims_v == 4)
        assert(dimlen_v[0] == 1);
    assert(dimlen_v[ndims_v - 1] == ni);
    assert(dimlen_v[ndims_v - 2] == nj);
    assert(dimlen_v[ndims_v - 3] == nk);

    ncw_inq_var_deflate(ncid_u, varid_u, &shuffle, &deflate, &deflate_level);

    printf(" %zu x %zu x %zu\n", nk, nj, ni);

    if (maskfname != NULL) {
        int ncid_m, varid_m;

        ncw_open(maskfname, NC_NOWRITE, &ncid_m);
        ncw_inq_varid(ncid_m, maskvarname, &varid_m);
        ncw_check_varsize(ncid_m, varid_m, ni * nj);
        mask = alloc2d(nj, ni, sizeof(int));
        ncw_get_var_int(ncid_m, varid_m, mask[0]);
        ncw_close(ncid_m);
    }

    if (K >= (int) nk)
        quit("requested level k = %d exceeds nk = %zu", K, nk);

    ncw_create(ofname, ((force) ? NC_CLOBBER : NC_NOCLOBBER) | NC_NETCDF4, &ncid_o);
    if (K < 0) {
        ncw_def_dim(ncid_o, "s_rho", nk, &dimids_o[0]);
        ncw_def_dim(ncid_o, "eta_rho", nj, &dimids_o[1]);
        ncw_def_dim(ncid_o, "xi_rho", ni, &dimids_o[2]);
        if (!docomponents) {
            ncw_def_var(ncid_o, "vabs", NC_FLOAT, 3, dimids_o, &varid_o);
        } else {
            ncw_def_var(ncid_o, "u", NC_FLOAT, 3, dimids_o, &varid_o);
            ncw_def_var(ncid_o, "v", NC_FLOAT, 3, dimids_o, &varid_o2);
        }
    } else {
        ncw_def_dim(ncid_o, "j", nj, &dimids_o[0]);
        ncw_def_dim(ncid_o, "i", ni, &dimids_o[1]);
        if (!docomponents) {
            ncw_def_var(ncid_o, "vabs", NC_FLOAT, 2, dimids_o, &varid_o);
        } else {
            ncw_def_var(ncid_o, "u", NC_FLOAT, 2, dimids_o, &varid_o);
            ncw_def_var(ncid_o, "v", NC_FLOAT, 2, dimids_o, &varid_o2);
        }
    }

    ncw_def_var_deflate(ncid_o, varid_o, shuffle, deflate, deflate_level);
    if (docomponents)
        ncw_def_var_deflate(ncid_o, varid_o2, shuffle, deflate, deflate_level);

    {
        size_t dimlen[NC_MAX_DIMS];
        size_t cachesize, cachesize_needed;
        int ndims;
        float preemption;
        size_t chunksize[NC_MAX_DIMS];
        int i;

        ncw_inq_vardims(ncid_o, varid_o, NC_MAX_DIMS, &ndims, dimlen);
        if (dimlen[ndims - 1] > 1 && dimlen[ndims - 2] > 1 && dimlen[ndims - 1] * dimlen[ndims - 2] > 512 * 512) {
            cachesize_needed = dimlen[ndims - 1] * dimlen[ndims - 2] * ncw_sizeof(NC_FLOAT);
            nc_get_chunk_cache(&cachesize, NULL, &preemption);
            if (cachesize < cachesize_needed) {
                nc_set_var_chunk_cache(ncid_o, varid_o, cachesize_needed, 1, preemption);
                if (docomponents)
                    nc_set_var_chunk_cache(ncid_o, varid_o2, cachesize_needed, 1, preemption);
            }
            chunksize[ndims - 1] = dimlen[ndims - 1];
            chunksize[ndims - 2] = dimlen[ndims - 2];
            for (i = ndims - 3; i >= 0; i--)
                chunksize[i] = 1;
            nc_def_var_chunking(ncid_o, varid_o, NC_CHUNKED, chunksize);
            if (docomponents)
                nc_def_var_chunking(ncid_o, varid_o2, NC_CHUNKED, chunksize);
        }
    }
    ncw_enddef(ncid_o);

    u = alloc2d(nj, ni, sizeof(float));
    v = alloc2d(nj, ni, sizeof(float));
    if (!docomponents) {
        vabs = alloc2d(nj, ni, sizeof(float));
    } else {
        uout = alloc2d(nj, ni, sizeof(float));
        vout = alloc2d(nj, ni, sizeof(float));
    }

    printf("  writing:");
    fflush(stdout);
    if (K < 0) {
        k1 = 0;
        k2 = (int) nk - 1;
    } else {
        k1 = K;
        k2 = K;
    }

    for (k = k1; k <= k2; ++k) {
        int k_out = (K < 0) ? k : 0;
        int nk_out = (K < 0) ? (int) nk : 0;

        ncu_readfield_id(ncid_u, ufname, "u", varid_u, k, (int) ni, (int) nj, (int) nk, u[0]);
        ncu_readfield_id(ncid_v, vfname, "v", varid_v, k, (int) ni, (int) nj, (int) nk, v[0]);

        interp_layer(ni, nj, k, u, v, mask, docomponents, vabs, uout, vout);

        if (!docomponents) {
            ncu_writefield_id(ncid_o, ofname, "vabs", varid_o, k_out, (int) ni, (int) nj, nk_out, vabs[0]);
        } else {
            ncu_writefield_id(ncid_o, ofname, "u", varid_o, k_out, (int) ni, (int) nj, nk_out, uout[0]);
            ncu_writefield_id(ncid_o, ofname, "v", varid_o2, k_out, (int) ni, (int) nj, nk_out, vout[0]);
        }
        printf(".");
        fflush(stdout);
    }
    printf("\n");

    ncw_close(ncid_u);
    ncw_close(ncid_v);
    ncw_close(ncid_o);

    free(mask);
    free(u);
    free(v);
    if (!docomponents) {
        free(vabs);
    } else {
        free(uout);
        free(vout);
    }

    return 0;
}
