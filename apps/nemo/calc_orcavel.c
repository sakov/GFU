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
 *              components onto the T-grid and outputs speed |V|, grid-aligned
 *              components (u, v), and/or rotated geographic zonal/meridional
 *              components (u1, v1).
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
#define PROGRAM_VERSION "0.04"

#define DEG2RAD (3.14159265358979323846 / 180.0)

/**
 */
static void usage(int status)
{
    printf("  Usage: %s -u <u dump> -v <v dump> -o <output> [-k <level>] [-m <mask dump> <var>]\n", PROGRAM_NAME);
    printf("                      [-g <grid file> [<lon> <lat>]] [-c] [-r] [-f]\n");
    printf("         %s -v\n", PROGRAM_NAME);
    printf("  Options:\n");
    printf("    -u <u dump>                  -- input U dump on ORCA u-grid\n");
    printf("    -v <v dump>                  -- input V dump on ORCA v-grid\n");
    printf("    -o <output>                  -- output file name\n");
    printf("    -k <level>                   -- at this level only\n");
    printf("    -m <mask dump> <var>         -- T-grid layer mask (where var(j,i) <= k set output to 0)\n");
    printf("    -g <grid file> [<lon> <lat>] -- output geographic zonal (u1) and meridional (v1) velocities\n");
    printf("                                    on t-grid (default coords: glamt/gphit or nav_lon/nav_lat)\n");
    printf("    -c                           -- output grid-aligned U and V components on t-grid\n");
    printf("    -r                           -- regional (non-periodic) C-grid; disable ORCA wrap and North Fold\n");
    printf("    -f                           -- overwrite the output file if exists\n");
    exit(status);
}

/**
 */
static void parse_commandline(int argc, char* argv[], char** ufname, char** vfname, char** ofname, int* force, int* K, int* docomponents, int* dozonal, int* regional, char** maskfname, char** maskvarname, char** gridfname, char** lonname, char** latname)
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
        } else if (strcmp(argv[i], "-r") == 0) {
            *regional = 1;
            i++;
        } else if (strcmp(argv[i], "-m") == 0) {
            i++;
            if (i >= argc || argv[i][0] == '-')
                quit("no mask file specified after \"-m\"");
            *maskfname = argv[i++];
            if (i >= argc || argv[i][0] == '-')
                quit("no mask variable specified after \"-m\"");
            *maskvarname = argv[i++];
        } else if (strcmp(argv[i], "-g") == 0) {
            i++;
            if (i >= argc || argv[i][0] == '-')
                quit("no grid file specified after \"-g\"");
            *dozonal = 1;
            *gridfname = argv[i++];
            if (i < argc && argv[i][0] != '-') {
                *lonname = argv[i++];
                if (i >= argc || argv[i][0] == '-')
                    quit("both <lon> and <lat> variable names must be specified after \"-g <grid file>\"");
                *latname = argv[i++];
            }
        } else
            usage(1);
    }
}

/** Computes cos(theta) and sin(theta) at every T-grid point `(j, i)`, where
 * `theta` is the local angle between the ORCA i-axis and geographic East.
 */
static void compute_rotation_angles(size_t ni, size_t nj, int regional, double** lon, double** lat, float** cost, float** sint)
{
    size_t i, j;

    if (!regional) {
        for (j = 0; j < nj; ++j) {
            lon[j][0] = lon[j][ni - 2];
            lon[j][ni - 1] = lon[j][1];
            lat[j][0] = lat[j][ni - 2];
            lat[j][ni - 1] = lat[j][1];
        }
    }

    for (j = 0; j < nj; ++j) {
        for (i = 0; i < ni; ++i) {
            size_t im = (i > 0) ? i - 1 : 0;
            size_t ip = (i + 1 < ni) ? i + 1 : ni - 1;
            double dlon, dlat, ex, ey, norm;

            if (!regional && (i == 0 || i == ni - 1))
                continue;

            dlon = lon[j][ip] - lon[j][im];
            dlat = lat[j][ip] - lat[j][im];

            while (dlon > 180.0)
                dlon -= 360.0;
            while (dlon < -180.0)
                dlon += 360.0;

            ex = dlon * cos(lat[j][i] * DEG2RAD);
            ey = dlat;
            norm = hypot(ex, ey);
            if (norm > 0.0) {
                cost[j][i] = (float) (ex / norm);
                sint[j][i] = (float) (ey / norm);
            } else {
                cost[j][i] = 1.0f;
                sint[j][i] = 0.0f;
            }
        }
        if (!regional) {
            cost[j][0] = cost[j][ni - 2];
            cost[j][ni - 1] = cost[j][1];
            sint[j][0] = sint[j][ni - 2];
            sint[j][ni - 1] = sint[j][1];
        }
    }
}

/** Interpolates C-grid (u, v) onto T-grid for layer `k`, applying ORCA E-W
 * cyclic halos and T-pivot North Fold boundary conditions (unless `regional`
 * is set), and optional rotation into geographic zonal (u1) and meridional
 * (v1) components.
 */
static void interp_layer(size_t ni, size_t nj, int k, int regional, float** u, float** v, int** mask, int docomponents, int dozonal, float** cost, float** sint, float** vabs, float** uout, float** vout, float** u1out, float** v1out)
{
    size_t i, j;

    if (!regional) {
        for (j = 0; j < nj; ++j) {
            u[j][0] = u[j][ni - 2];
            u[j][ni - 1] = u[j][1];
            v[j][0] = v[j][ni - 2];
            v[j][ni - 1] = v[j][1];
        }
    }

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

            if (!docomponents && !dozonal)
                vabs[j][i] = hypotf(uu, vv);
            if (docomponents) {
                uout[j][i] = uu;
                vout[j][i] = vv;
            }
            if (dozonal) {
                u1out[j][i] = uu * cost[j][i] - vv * sint[j][i];
                v1out[j][i] = uu * sint[j][i] + vv * cost[j][i];
            }
        }
    }

    for (i = 0; i < ni; ++i) {
        if (!docomponents && !dozonal)
            vabs[0][i] = 0.0f;
        if (docomponents) {
            uout[0][i] = 0.0f;
            vout[0][i] = 0.0f;
        }
        if (dozonal) {
            u1out[0][i] = 0.0f;
            v1out[0][i] = 0.0f;
        }
    }

    if (regional) {
        size_t top = nj - 1;

        for (i = 0; i < ni; ++i) {
            if (!docomponents && !dozonal)
                vabs[top][i] = 0.0f;
            if (docomponents) {
                uout[top][i] = 0.0f;
                vout[top][i] = 0.0f;
            }
            if (dozonal) {
                u1out[top][i] = 0.0f;
                v1out[top][i] = 0.0f;
            }
        }
        for (j = 1; j < nj - 1; ++j) {
            if (!docomponents && !dozonal) {
                vabs[j][0] = 0.0f;
                vabs[j][ni - 1] = 0.0f;
            }
            if (docomponents) {
                uout[j][0] = 0.0f;
                uout[j][ni - 1] = 0.0f;
                vout[j][0] = 0.0f;
                vout[j][ni - 1] = 0.0f;
            }
            if (dozonal) {
                u1out[j][0] = 0.0f;
                u1out[j][ni - 1] = 0.0f;
                v1out[j][0] = 0.0f;
                v1out[j][ni - 1] = 0.0f;
            }
        }
    } else {
        for (j = 1; j < nj - 1; ++j) {
            if (!docomponents && !dozonal) {
                vabs[j][0] = vabs[j][ni - 2];
                vabs[j][ni - 1] = vabs[j][1];
            }
            if (docomponents) {
                uout[j][0] = uout[j][ni - 2];
                uout[j][ni - 1] = uout[j][1];
                vout[j][0] = vout[j][ni - 2];
                vout[j][ni - 1] = vout[j][1];
            }
            if (dozonal) {
                u1out[j][0] = u1out[j][ni - 2];
                u1out[j][ni - 1] = u1out[j][1];
                v1out[j][0] = v1out[j][ni - 2];
                v1out[j][ni - 1] = v1out[j][1];
            }
        }

        if (nj >= 3 && ni >= 3) {
            size_t top = nj - 1;
            size_t fold = nj - 3;

            for (i = 1; i < ni; ++i) {
                if (!docomponents && !dozonal)
                    vabs[top][i] = vabs[fold][ni - i];
                if (docomponents) {
                    uout[top][i] = -uout[fold][ni - i];
                    vout[top][i] = -vout[fold][ni - i];
                }
                if (dozonal) {
                    u1out[top][i] = u1out[fold][ni - i];
                    v1out[top][i] = v1out[fold][ni - i];
                }
            }
            if (!docomponents && !dozonal)
                vabs[top][0] = vabs[top][ni - 2];
            if (docomponents) {
                uout[top][0] = uout[top][ni - 2];
                vout[top][0] = vout[top][ni - 2];
            }
            if (dozonal) {
                u1out[top][0] = u1out[top][ni - 2];
                v1out[top][0] = v1out[top][ni - 2];
            }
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
    int dozonal = 0;
    int regional = 0;
    char* maskfname = NULL;
    char* maskvarname = NULL;
    char* gridfname = NULL;
    char* lonname = NULL;
    char* latname = NULL;

    int ncid_u, varid_u, ndims_u;
    size_t dimlen_u[4];
    int ncid_v, varid_v, ndims_v;
    size_t dimlen_v[4];
    int shuffle, deflate, deflate_level;
    size_t ni = 0, nj = 0, nk = 0;

    int ncid_o, varid_vabs = -1, varid_u_o = -1, varid_v_o = -1, varid_u1 = -1, varid_v1 = -1;
    int dimids_o[3];

    float** v = NULL;
    float** u = NULL;
    float** vabs = NULL;
    float** uout = NULL;
    float** vout = NULL;
    float** u1out = NULL;
    float** v1out = NULL;
    float** cost = NULL;
    float** sint = NULL;
    int** mask = NULL;

    int k, k1, k2;

    parse_commandline(argc, argv, &ufname, &vfname, &ofname, &force, &K, &docomponents, &dozonal, &regional, &maskfname, &maskvarname, &gridfname, &lonname, &latname);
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

    if (dozonal) {
        int ncid_g, varid_lon, varid_lat;
        double** lon = alloc2d(nj, ni, sizeof(double));
        double** lat = alloc2d(nj, ni, sizeof(double));

        ncw_open(gridfname, NC_NOWRITE, &ncid_g);
        if (lonname == NULL) {
            if (ncw_var_exists(ncid_g, "glamt") && ncw_var_exists(ncid_g, "gphit")) {
                lonname = "glamt";
                latname = "gphit";
            } else {
                lonname = "nav_lon";
                latname = "nav_lat";
            }
        }
        ncw_inq_varid(ncid_g, lonname, &varid_lon);
        ncw_inq_varid(ncid_g, latname, &varid_lat);
        ncu_readvardouble(ncid_g, varid_lon, ni * nj, lon[0]);
        ncu_readvardouble(ncid_g, varid_lat, ni * nj, lat[0]);
        ncw_close(ncid_g);

        cost = alloc2d(nj, ni, sizeof(float));
        sint = alloc2d(nj, ni, sizeof(float));
        compute_rotation_angles(ni, nj, regional, lon, lat, cost, sint);
        free(lon);
        free(lat);
    }

    if (K >= (int) nk)
        quit("requested level k = %d exceeds nk = %zu", K, nk);

    ncw_create(ofname, ((force) ? NC_CLOBBER : NC_NOCLOBBER) | NC_NETCDF4, &ncid_o);
    {
        int out_ndims = (K < 0) ? 3 : 2;

        if (K < 0) {
            ncw_def_dim(ncid_o, "s_rho", nk, &dimids_o[0]);
            ncw_def_dim(ncid_o, "eta_rho", nj, &dimids_o[1]);
            ncw_def_dim(ncid_o, "xi_rho", ni, &dimids_o[2]);
        } else {
            ncw_def_dim(ncid_o, "j", nj, &dimids_o[0]);
            ncw_def_dim(ncid_o, "i", ni, &dimids_o[1]);
        }
        if (!docomponents && !dozonal) {
            ncw_def_var(ncid_o, "vabs", NC_FLOAT, out_ndims, dimids_o, &varid_vabs);
            ncw_def_var_deflate(ncid_o, varid_vabs, shuffle, deflate, deflate_level);
        }
        if (docomponents) {
            ncw_def_var(ncid_o, "u", NC_FLOAT, out_ndims, dimids_o, &varid_u_o);
            ncw_def_var(ncid_o, "v", NC_FLOAT, out_ndims, dimids_o, &varid_v_o);
            ncw_def_var_deflate(ncid_o, varid_u_o, shuffle, deflate, deflate_level);
            ncw_def_var_deflate(ncid_o, varid_v_o, shuffle, deflate, deflate_level);
        }
        if (dozonal) {
            ncw_def_var(ncid_o, "u1", NC_FLOAT, out_ndims, dimids_o, &varid_u1);
            ncw_def_var(ncid_o, "v1", NC_FLOAT, out_ndims, dimids_o, &varid_v1);
            ncw_def_var_deflate(ncid_o, varid_u1, shuffle, deflate, deflate_level);
            ncw_def_var_deflate(ncid_o, varid_v1, shuffle, deflate, deflate_level);
        }
    }
    ncw_enddef(ncid_o);

    u = alloc2d(nj, ni, sizeof(float));
    v = alloc2d(nj, ni, sizeof(float));
    if (!docomponents && !dozonal)
        vabs = alloc2d(nj, ni, sizeof(float));
    if (docomponents) {
        uout = alloc2d(nj, ni, sizeof(float));
        vout = alloc2d(nj, ni, sizeof(float));
    }
    if (dozonal) {
        u1out = alloc2d(nj, ni, sizeof(float));
        v1out = alloc2d(nj, ni, sizeof(float));
    }

    printf("  writing:");
    fflush(stdout);
    k1 = (K < 0) ? 0 : K;
    k2 = (K < 0) ? (int) nk - 1 : K;

    for (k = k1; k <= k2; ++k) {
        int k_out = (K < 0) ? k : 0;
        int nk_out = (K < 0) ? (int) nk : 0;

        ncu_readfield_id(ncid_u, ufname, "u", varid_u, k, (int) ni, (int) nj, (int) nk, u[0]);
        ncu_readfield_id(ncid_v, vfname, "v", varid_v, k, (int) ni, (int) nj, (int) nk, v[0]);

        interp_layer(ni, nj, k, regional, u, v, mask, docomponents, dozonal, cost, sint, vabs, uout, vout, u1out, v1out);

        if (!docomponents && !dozonal) {
            ncu_writefield_id(ncid_o, ofname, "vabs", varid_vabs, k_out, (int) ni, (int) nj, nk_out, vabs[0]);
        }
        if (docomponents) {
            ncu_writefield_id(ncid_o, ofname, "u", varid_u_o, k_out, (int) ni, (int) nj, nk_out, uout[0]);
            ncu_writefield_id(ncid_o, ofname, "v", varid_v_o, k_out, (int) ni, (int) nj, nk_out, vout[0]);
        }
        if (dozonal) {
            ncu_writefield_id(ncid_o, ofname, "u1", varid_u1, k_out, (int) ni, (int) nj, nk_out, u1out[0]);
            ncu_writefield_id(ncid_o, ofname, "v1", varid_v1, k_out, (int) ni, (int) nj, nk_out, v1out[0]);
        }
        printf(".");
        fflush(stdout);
    }
    printf("\n");

    ncw_close(ncid_u);
    ncw_close(ncid_v);
    ncw_close(ncid_o);

    free(mask);
    free(cost);
    free(sint);
    free(u);
    free(v);
    free(vabs);
    free(uout);
    free(vout);
    free(u1out);
    free(v1out);

    return 0;
}
