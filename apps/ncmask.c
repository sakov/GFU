/******************************************************************************
 *
 * File:        ncmask.c
 *
 * Created:     02/05/2025
 *
 * Authors:     Pavel Sakov
 *              Bureau of Meteorology
 *
 * Description: NCMASK writes 0, NaN, or fill value to areas defined by a layer
 *              mask.
 *             
 * Revisions:
 *
 *****************************************************************************/

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#include <unistd.h>
#include <errno.h>
#include "version.h"
#include "ncw.h"
#include "utils.h"

#define PROGRAM_NAME "ncmask"
#define PROGRAM_VERSION "0.09"
#define VERBOSE_DEF 1
#define NVAR_INC 10
#define COPY_BUFSIZE (1024 * 1024)

#define MASKTYPE_NONE 0
#define MASKTYPE_BINARY 1
#define MASKTYPE_NLAYERS 2

#define FILL_ZERO 0
#define FILL_NAN 1
#define FILL_FILLVALUE 2

#define MAXNDIMS 4

static int verbose = VERBOSE_DEF;

/**
 */
static void copy_file(const char* src, const char* dst)
{
    FILE* fin = fopen(src, "rb");
    FILE* fout;
    char* buf;
    size_t n;

    if (fin == NULL)
        quit("could not open \"%s\" for reading: %s", src, strerror(errno));
    fout = fopen(dst, "wb");
    if (fout == NULL) {
        fclose(fin);
        quit("could not open \"%s\" for writing: %s", dst, strerror(errno));
    }
    buf = malloc(COPY_BUFSIZE);
    if (buf == NULL) {
        fclose(fin);
        fclose(fout);
        quit("could not allocate %d bytes", COPY_BUFSIZE);
    }
    while ((n = fread(buf, 1, COPY_BUFSIZE, fin)) > 0) {
        if (fwrite(buf, 1, n, fout) != n) {
            free(buf);
            fclose(fin);
            fclose(fout);
            quit("error writing to \"%s\": %s", dst, strerror(errno));
        }
    }
    if (ferror(fin)) {
        free(buf);
        fclose(fin);
        fclose(fout);
        quit("error reading from \"%s\": %s", src, strerror(errno));
    }
    free(buf);
    fclose(fin);
    if (fclose(fout) != 0)
        quit("error closing \"%s\": %s", dst, strerror(errno));
}

/**
 */
static void usage(int status)
{
    printf("  Usage: %s <file> <var> [...] [0*|nan|fillvalue] -m <file> <var> [-o <dst>] [-v {0|1*|2}]\n", PROGRAM_NAME);
    printf("         %s -v\n", PROGRAM_NAME);
    printf("  Options:\n");
    printf("    <file> <var> [...] [0*|nan|fillvalue] - data file, variables and the fill value\n");
    printf("    -m <file> <var> -- land mask (for 2D or 3D variables: either 2D with 0s and 1s;\n");
    printf("       or 2D with number of valid layers in a column)\n");
    printf("    -o <dst> -- output file (default: modify input file in place)\n");
    printf("    -v {0|1*|2} -- verbosity level | print version and exit\n");
    exit(status);
}

/**
 */
static void parse_commandline(int argc, char* argv[], char** fname, int* nvar, char*** vars, char** mfname, char** mvarname, char** outname, int* fill)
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
        if (argv[i][0] == '-') {
            if (argv[i][1] == 'v' && argv[i][2] == '\0') {
                i++;
                if (i == argc || argv[i][0] == '-')
                    quit("no verbosity level specified after \"-v\"");
                if (!str2int(argv[i], &verbose))
                    quit("could not convert \"%s\" to int", argv[i]);
                i++;
            } else if (argv[i][1] == 'm' && argv[i][2] == '\0') {
                i++;
                if (i >= argc || argv[i][0] == '-')
                    quit("no mask file name specified after \"-m\"");
                if (*mfname != NULL)
                    quit("-m: mask file name already specified");
                *mfname = argv[i++];
                if (i >= argc || argv[i][0] == '-')
                    quit("no mask variable name specified after \"-m\"");
                *mvarname = argv[i++];
            } else if (argv[i][1] == 'o' && argv[i][2] == '\0') {
                i++;
                if (i >= argc || argv[i][0] == '-')
                    quit("no output file name specified after \"-o\"");
                if (*outname != NULL)
                    quit("-o: output file name already specified");
                *outname = argv[i++];
            } else
                quit("unknown option \"%s\"", argv[i]);
        } else if (*fname == NULL) {
            *fname = argv[i++];
            if (i == argc || argv[i][0] == '-')
                quit("no variable name specified");
            while (i < argc && argv[i][0] != '-') {
                if (*nvar % NVAR_INC == 0)
                    *vars = realloc(*vars, (size_t) (*nvar + NVAR_INC) * sizeof(char*));
                (*vars)[*nvar] = argv[i++];
                (*nvar)++;
            }
            if (*nvar > 1) {
                (*nvar)--;
                if (strcmp(argv[i - 1], "0") == 0)
                    *fill = FILL_ZERO;
                else if (strcasecmp(argv[i - 1], "nan") == 0)
                    *fill = FILL_NAN;
                else if (strcmp(argv[i - 1], "fillvalue") == 0)
                    *fill = FILL_FILLVALUE;
                else
                    (*nvar)++;
            }
        } else
            usage(1);
    }
}

/**
 */
int main(int argc, char* argv[])
{
    char* fname = NULL;
    int nvar = 0;
    char** vars = NULL;
    char* mfname = NULL;
    char* mvarname = NULL;
    char* outname = NULL;
    char outname_tmp[MAXSTRLEN] = "";
    char* target = NULL;
    int fill = FILL_ZERO;

    int ncid = -1;

    void* fillvalue = NULL;
    int64_t zerovalue = 0;

    int mncid = -1, mvarid = -1;
    size_t msize;

    void* v = NULL;
    int* mask = NULL;
    int masktype = MASKTYPE_NONE;

    int i, vid, k, r;

    parse_commandline(argc, argv, &fname, &nvar, &vars, &mfname, &mvarname, &outname, &fill);
    if (fname == NULL)
        quit("no data file specified");
    if (mfname == NULL)
        quit("no mask specified");

    ncw_set_quitfn(quit);

    if (outname != NULL && strcmp(fname, outname) != 0) {
        if (snprintf(outname_tmp, MAXSTRLEN, "%s.tmp", outname) >= MAXSTRLEN)
            quit("output file name \"%s\" exceeds maximum length", outname);
        copy_file(fname, outname_tmp);
        target = outname_tmp;
    } else {
        target = fname;
    }

    /*
     * data
     */
    if (verbose > 1) {
        printf("  data = %s\n", fname);
        if (outname != NULL)
            printf("  output = %s\n", outname);
        printf("    variable%s =", (nvar == 1) ? "" : "s");
        for (vid = 0; vid < nvar; ++vid)
            printf(" %s", vars[vid]);
        printf("\n");
    }
    ncw_open(target, NC_WRITE, &ncid);

    /*
     * mask
     */
    if (verbose > 1) {
        printf("  mask = %s\n", mfname);
        printf("    variable = %s\n", mvarname);
    }
    ncw_open(mfname, NC_NOWRITE, &mncid);
    ncw_inq_varid(mncid, mvarname, &mvarid);
    if (verbose > 1) {
        int ndims;
        size_t dimlens[NC_MAX_DIMS];

        ncw_inq_vardims(mncid, mvarid, MAXNDIMS, &ndims, dimlens);
        printf("    size = ");
        for (i = 0; i < ndims; ++i)
            printf("%zu%s", dimlens[i], i < ndims - 1 ? " x " : "\n");
    }
    msize = ncw_get_varsize(mncid, mvarid);
    mask = calloc(msize, sizeof(int));
    ncw_get_var_int(mncid, mvarid, mask);
    ncw_close(mncid);

    for (vid = 0; vid < nvar; ++vid) {
        int varid = -1, ndims = -1;
        nc_type vtype;
        size_t dimlens[NC_MAX_DIMS];
        int ndims_essential = -1;
        int dimids_essential[MAXNDIMS];
        int ni = 1, nj = 1, nk = 1, nr = 1;

        ncw_inq_varid(ncid, vars[vid], &varid);
        ncw_inq_vartype(ncid, varid, &vtype);
        if (fill == FILL_NAN && vtype != NC_FLOAT && vtype != NC_DOUBLE)
            quit("%s: fill value can not be set to \"nan\" for data of type \"%s\"", vars[vid], ncw_nctype2str(vtype));
        ncw_inq_varndims(ncid, varid, &ndims);
        ncw_inq_vardims(ncid, varid, MAXNDIMS, &ndims, dimlens);
        if (verbose > 1) {
            printf("  %s:\n", vars[vid]);
            printf("    size = ");
            for (i = 0; i < ndims; ++i)
                printf("%zu%s", dimlens[i], i < ndims - 1 ? " x " : "\n");
        }
        for (i = 0, ndims_essential = 0; i < ndims; ++i)
            if (dimlens[i] > 1)
                dimids_essential[ndims_essential++] = i;
        if (ndims_essential == 4) {
            nr = (int) dimlens[0];
            nk = (int) dimlens[1];
            nj = (int) dimlens[2];
            ni = (int) dimlens[3];
            if (verbose > 1) {
                printf("    %d records\n", nr);
                printf("    %d layers\n", nk);
            }
        } else if (ndims_essential == 3) {
            nk = (int) dimlens[dimids_essential[0]];
            nj = (int) dimlens[dimids_essential[1]];
            ni = (int) dimlens[dimids_essential[2]];
            if (verbose > 1)
                printf("    %d layers\n", nk);
        } else if (ndims_essential == 2) {
            nj = (int) dimlens[dimids_essential[0]];
            ni = (int) dimlens[dimids_essential[1]];
        } else if (ndims_essential == 1) {
            ni = (int) dimlens[dimids_essential[0]];
        }

        if (msize != (size_t) ni * (size_t) nj)
            quit("mask size %zu is not equal layer size %zu", msize, (size_t) ni * (size_t) nj);

        masktype = MASKTYPE_BINARY;
        if (nk > 1) {
            for (i = 0; i < (int) msize; ++i) {
                if (mask[i] > 1) {
                    masktype = MASKTYPE_NLAYERS;
                    break;
                }
            }
        }
        if (verbose > 1)
            printf("    mask type = %s\n", (masktype == MASKTYPE_NLAYERS) ? "no. of valid layers" : "binary");

        if (verbose > 1) {
            printf("  applying:");
            fflush(stdout);
        }

        v = malloc((size_t) ni * (size_t) nj * ncw_sizeof(vtype));

        zerovalue = 0;
        if (fill == FILL_FILLVALUE) {
            fillvalue = malloc(ncw_sizeof(vtype));
            ncw_inq_var_fill(ncid, varid, NULL, fillvalue);
        } else if (fill == FILL_ZERO && vtype != NC_DOUBLE && vtype != NC_FLOAT) {
            if (ncw_att_exists(ncid, varid, "scale_factor") || ncw_att_exists(ncid, varid, "add_offset")) {
                double scale_factor = 1.0;
                double add_offset = 0.0;

                if (ncw_att_exists(ncid, varid, "scale_factor")) {
                    ncw_check_attlen(ncid, varid, "scale_factor", 1);
                    ncw_get_att_double(ncid, varid, "scale_factor", &scale_factor);
                }
                if (ncw_att_exists(ncid, varid, "add_offset")) {
                    ncw_check_attlen(ncid, varid, "add_offset", 1);
                    ncw_get_att_double(ncid, varid, "add_offset", &add_offset);
                }

                zerovalue = -(int64_t) round(add_offset / scale_factor);
            }
        }

        for (r = 0; r < nr; ++r) {
            for (k = 0; k < nk; ++k) {
                size_t start[MAXNDIMS] = { 0, 0, 0, 0 };
                size_t count[MAXNDIMS] = { 1, 1, 1, 1 };

                if (ndims_essential == 4) {
                    start[0] = (size_t) r;
                    start[1] = (size_t) k;
                    count[2] = (size_t) nj;
                    count[3] = (size_t) ni;
                } else if (ndims_essential == 3) {
                    start[dimids_essential[0]] = (size_t) k;
                    count[dimids_essential[1]] = (size_t) nj;
                    count[dimids_essential[2]] = (size_t) ni;
                } else if (ndims_essential == 2) {
                    count[dimids_essential[0]] = (size_t) nj;
                    count[dimids_essential[1]] = (size_t) ni;
                } else if (ndims_essential == 1) {
                    count[dimids_essential[0]] = (size_t) ni;
                }

                ncw_get_vara(ncid, varid, start, count, v);
                if (vtype == NC_DOUBLE) {
                    double* vv = (double*) v;

                    for (i = 0; i < ni * nj; ++i) {
                        int nvalid = (masktype == MASKTYPE_BINARY && mask[i] != 0) ? nk : mask[i];

                        if (nvalid <= k) {
                            if (fill == FILL_ZERO)
                                vv[i] = 0.0;
                            else if (fill == FILL_NAN)
                                vv[i] = NAN;
                            else if (fill == FILL_FILLVALUE)
                                vv[i] = ((double*) fillvalue)[0];
                        }
                    }
                } else if (vtype == NC_FLOAT) {
                    float* vv = (float*) v;

                    for (i = 0; i < ni * nj; ++i) {
                        int nvalid = (masktype == MASKTYPE_BINARY && mask[i] != 0) ? nk : mask[i];

                        if (nvalid <= k) {
                            if (fill == FILL_ZERO)
                                vv[i] = 0.0f;
                            else if (fill == FILL_NAN)
                                vv[i] = NAN;
                            else if (fill == FILL_FILLVALUE)
                                vv[i] = ((float*) fillvalue)[0];
                        }
                    }
                } else if (ncw_sizeof(vtype) == 1) {
                    int8_t* vv = (int8_t*) v;

                    for (i = 0; i < ni * nj; ++i) {
                        int nvalid = (masktype == MASKTYPE_BINARY && mask[i] != 0) ? nk : mask[i];

                        if (nvalid <= k)
                            vv[i] = (fill == FILL_FILLVALUE) ? ((int8_t*) fillvalue)[0] : (int8_t) zerovalue;
                    }
                } else if (ncw_sizeof(vtype) == 2) {
                    int16_t* vv = (int16_t*) v;

                    for (i = 0; i < ni * nj; ++i) {
                        int nvalid = (masktype == MASKTYPE_BINARY && mask[i] != 0) ? nk : mask[i];

                        if (nvalid <= k)
                            vv[i] = (fill == FILL_FILLVALUE) ? ((int16_t*) fillvalue)[0] : (int16_t) zerovalue;
                    }
                } else if (ncw_sizeof(vtype) == 4) {
                    int32_t* vv = (int32_t*) v;

                    for (i = 0; i < ni * nj; ++i) {
                        int nvalid = (masktype == MASKTYPE_BINARY && mask[i] != 0) ? nk : mask[i];

                        if (nvalid <= k)
                            vv[i] = (fill == FILL_FILLVALUE) ? ((int32_t*) fillvalue)[0] : (int32_t) zerovalue;
                    }
                } else if (ncw_sizeof(vtype) == 8) {
                    int64_t* vv = (int64_t*) v;

                    for (i = 0; i < ni * nj; ++i) {
                        int nvalid = (masktype == MASKTYPE_BINARY && mask[i] != 0) ? nk : mask[i];

                        if (nvalid <= k)
                            vv[i] = (fill == FILL_FILLVALUE) ? ((int64_t*) fillvalue)[0] : (int64_t) zerovalue;
                    }
                }
                ncw_put_vara(ncid, varid, start, count, v);
                if (verbose && nk > 1) {
                    printf(".");
                    fflush(stdout);
                }
            }
        }

        free(v);
        if (fillvalue != NULL) {
            free(fillvalue);
            fillvalue = NULL;
        }

        if (verbose && nk > 1)
            printf("\n");
    }
    /*
     * copy command line and wdir to dst
     */
    {
        char* cmd = get_command(argc, argv);
        char attname[NC_MAX_NAME];
        char cwd[MAXSTRLEN];

        ncw_redef(ncid);
        snprintf(attname, NC_MAX_NAME, "%s: command", PROGRAM_NAME);
        ncw_put_att_text(ncid, NC_GLOBAL, attname, cmd);
        free(cmd);
        if (getcwd(cwd, MAXSTRLEN) != NULL) {
            snprintf(attname, NC_MAX_NAME, "%s: wdir", PROGRAM_NAME);
            ncw_put_att_text(ncid, NC_GLOBAL, attname, cwd);
        }
        ncw_close(ncid);
    }

    if (outname_tmp[0] != '\0')
        file_rename(outname_tmp, outname);

    free(mask);
    free(vars);

    return 0;
}
