/******************************************************************************
 *
 * File:        ncave.c        
 *
 * Created:     28/09/2022
 *
 * Authors:     Pavel Sakov
 *              Bureau of Meteorology
 *
 * Description: NCAVE targets averaging very large ensemble dumps. Compared to
 *              NCEA/NCRA it (1) conserves memory by averaging on layer-by-layer
 *              basis, and (2) when run on multiple CPUs processes layers in
 *              parallel. Note that for optimal efficiency the input dumps must
 *              be chunked by layers.
 *
 *****************************************************************************/

#include <stdio.h>
#include <stdlib.h>
#include <stdarg.h>
#include <string.h>
#include <assert.h>
#include <math.h>
#include <stdint.h>
#include <unistd.h>
#if defined(MPI)
#include <mpi.h>
#endif
#include "ncw.h"
#include "ncutils.h"
#include "version.h"
#include "utils.h"

#define PROGRAM_NAME "ncave"
#define PROGRAM_VERSION "0.07"

#define NSRC_INC 10
#define NVAR_INC 10
#define NFIELD_INC 100
#define MAX_OPEN_SRCS 512

#define IDX0 0
#define IDX1 1
#define IDX2 2
#define NDIMS4 4

int verbose = 0;
int force = 0;
int copytherest = 0;

int nprocesses = 1;
int rank = 0;

typedef struct {
    int fid;
    char* varname;
    int ni, nj, nk;
    int k;
    size_t n;
} field;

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
static void usage(int exitstatus)
{
#if defined(MPI)
    printf("  Usage: [mpirun -np <ncpu>] ncave [-a <var> [...]] [-c [<var> [...]]] -i <src> [...] -o <dst> [-f] [-v]\n");
#else
    printf("  Usage: ncave [-a <var> [...]] [-c [<var> [...]]] -i <src> [...] -o <dst> [-f] [-v]\n");
#endif
    printf("         ncave -v\n");
    printf("  Parameters:\n");
    printf("    -a <var> [...] -- variable to be averaged (default: all variables with\n");
    printf("                      2 or more dimensions)\n");
    printf("    -c <var> [...] -- variables to be copied from the first input file\n");
    printf("    -c             -- copy all non-averaged variables from the first input file\n");
    printf("    -i <src> [...] -- list of input files\n");
    printf("    -o <dst>       -- output file\n");
    printf("    -f             -- overwrite destination if exists\n");
    printf("    -v             -- verbose/version\n");
    printf("  Note: 0- or 1-dimensional variables can be copied only (and are copied\n");
    printf("        by default from the first input file)\n");
    printf("  Note: for best efficiency the inputs should be chunked by layers\n");
    exit(exitstatus);
}

/**
 */
static void parse_commandline(int argc, char* argv[], int* nsrc, char*** srcs, char** dst, int* nvar, char*** vars, int* ncvar, char*** cvars)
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
        if (argv[i][IDX0] == '-') {
            if (argv[i][IDX1] == 'v' && argv[i][IDX2] == '\0') {
                verbose = 1;
                i++;
            } else if (argv[i][IDX1] == 'f' && argv[i][IDX2] == '\0') {
                force = 1;
                i++;
            } else if (argv[i][IDX1] == 'a' && argv[i][IDX2] == '\0') {
                i++;
                if (i >= argc || argv[i][IDX0] == '-')
                    quit("no variable specified after \"-a\"\n");
                while (i < argc && argv[i][IDX0] != '-') {
                    if (*nvar % NVAR_INC == 0)
                        *vars = realloc(*vars, (*nvar + NVAR_INC) * sizeof(void*));
                    (*vars)[*nvar] = strdup(argv[i]);
                    (*nvar)++;
                    i++;
                }
            } else if (argv[i][IDX1] == 'c' && argv[i][IDX2] == '\0') {
                i++;
                while (i < argc && argv[i][IDX0] != '-') {
                    if (*ncvar % NVAR_INC == 0)
                        *cvars = realloc(*cvars, (*ncvar + NVAR_INC) * sizeof(void*));
                    (*cvars)[*ncvar] = strdup(argv[i]);
                    (*ncvar)++;
                    i++;
                }
                if (*ncvar == 0)
                    copytherest = 1;
            } else if (argv[i][IDX1] == 'i' && argv[i][IDX2] == '\0') {
                i++;
                if (i >= argc || argv[i][IDX0] == '-')
                    quit("no input files \"-i\"\n");
                while (i < argc && argv[i][IDX0] != '-') {
                    if (*nsrc % NSRC_INC == 0)
                        *srcs = realloc(*srcs, (*nsrc + NSRC_INC) * sizeof(void*));
                    (*srcs)[*nsrc] = argv[i];
                    (*nsrc)++;
                    i++;
                }
            } else if (argv[i][IDX1] == 'o' && argv[i][IDX2] == '\0') {
                i++;
                if (i >= argc || argv[i][IDX0] == '-')
                    quit("no output file specified after \"-o\"");
                *dst = argv[i];
                i++;
            } else {
                printf("  ncave: ERROR: unknown option \"%s\"\n", argv[i]);
                usage(1);
            }
        } else
            usage(1);
    }
    if (*nsrc == 0)
        quit("no input specified");
    if (*dst == NULL)
        quit("no output specified");
    if (*nvar > 0 && *ncvar > 0) {
        for (i = 0; i < *nvar; ++i) {
            int j;

            for (j = 0; j < *ncvar; ++j)
                if (strcmp((*vars)[i], (*cvars)[j]) == 0)
                    quit("variable \"%s\" is specified to be both averaged and copied", (*vars)[i]);
        }
    }
}

/**
 */
static void getvars(char* fname, int* nvar, char*** vars, int* ncvar, char*** cvars)
{
    int ncid;
    int nvartotal, vid;

    ncw_open(fname, NC_NOWRITE, &ncid);
    ncw_inq_nvars(ncid, &nvartotal);
    assert(nvartotal > 0);
    *vars = malloc(nvartotal * sizeof(char*));
    *cvars = malloc(nvartotal * sizeof(char*));
    for (vid = 0; vid < nvartotal; ++vid) {
        int ndims, nd;
        size_t dimlen[NDIMS4];
        char varname[NC_MAX_NAME];
        int i, i1;

        ncw_inq_varname(ncid, vid, varname);
        ncw_inq_vardims(ncid, vid, NDIMS4, &ndims, dimlen);
        i1 = 0;
        if (ndims > NDIMS4)
            quit("%s: %s: do not know how to treat a %d-dimensional variable", fname, varname, ndims);
        if (ncw_var_hasunlimdim(ncid, vid)) {
            if (dimlen[IDX0] != 1)
                quit("%s: %s: unlimited dimension length is allowed to be 1 only", fname, varname);
            i1 = 1;
        }
        for (i = i1; i < ndims; ++i)
            if (dimlen[i] > 1)
                break;
        nd = ndims - i;

        if (nd >= 2) {
            (*vars)[*nvar] = strdup(varname);
            (*nvar)++;
        } else {
            (*cvars)[*ncvar] = strdup(varname);
            (*ncvar)++;
        }
    }
    ncw_close(ncid);
}

/** Adds all variables in the file that are not in `vars' (averaged) to 'cvars'
 ** (copied).
 */
static void getcvars(char* fname, int nvar, char** vars, int* ncvar, char*** cvars)
{
    int ncid;
    int nvartotal, vid;

    ncw_open(fname, NC_NOWRITE, &ncid);
    ncw_inq_nvars(ncid, &nvartotal);
    assert(nvartotal > 0);
    *cvars = malloc(nvartotal * sizeof(char*));
    for (vid = 0; vid < nvartotal; ++vid) {
        int ndims;
        size_t dimlen[NDIMS4];
        char varname[NC_MAX_NAME];
        int i;

        ncw_inq_varname(ncid, vid, varname);
        for (i = 0; i < nvar; ++i)
            if (strcmp(varname, vars[i]) == 0)
                break;
        if (i < nvar)
            continue;

        ncw_inq_vardims(ncid, vid, NDIMS4, &ndims, dimlen);
        if (ndims > NDIMS4)
            quit("%s: %s: do not know how to treat a %d-dimensional variable", fname, varname, ndims);
        if (ncw_var_hasunlimdim(ncid, vid)) {
            if (dimlen[IDX0] != 1)
                quit("%s: %s: unlimited dimension length is allowed to be 1 only", fname, varname);
        }
        (*cvars)[*ncvar] = strdup(varname);
        (*ncvar)++;
    }
    ncw_close(ncid);
}

/**
 */
static void getfields(char* fname, int nvar, char** vars, int* nfield, field** fields)
{
    int ncid;
    int v;

    ncw_open(fname, NC_NOWRITE, &ncid);
    for (v = 0; v < nvar; ++v) {
        int varid;
        int ndim, nd;
        size_t dimlen[NDIMS4];
        int i, i1;

        ncw_inq_varid(ncid, vars[v], &varid);
        ncw_inq_vardims(ncid, varid, NDIMS4, &ndim, dimlen);
        i1 = 0;
        if (ncw_var_hasunlimdim(ncid, varid))
            i1 = 1;
        for (i = i1; i < ndim; ++i)
            if (dimlen[i] > 1)
                break;
        nd = ndim - i;

        if (nd <= 2) {
            field* f;

            if (nd < 2) {
                if (verbose)
                    printlog("    warning: %s: %d-dimensional variable: can be copied only (-c option); skipped\n", vars[v], nd);
                vars[v][IDX0] = 0;      /* mark as bad */
                continue;
            }
            if (*nfield % NFIELD_INC == 0)
                *fields = realloc(*fields, (*nfield + NFIELD_INC) * sizeof(field));
            f = &(*fields)[*nfield];
            f->fid = *nfield;
            f->varname = vars[v];
            f->nj = (int) dimlen[i];
            f->ni = (int) dimlen[i + 1];
            f->nk = 0;
            f->k = 0;
            f->n = (size_t) f->ni * (size_t) f->nj;
            (*nfield)++;
        } else {
            field* f;
            int k;

            for (k = 0; k < (int) dimlen[i]; ++k) {
                if (*nfield % NFIELD_INC == 0)
                    *fields = realloc(*fields, (*nfield + NFIELD_INC) * sizeof(field));
                f = &(*fields)[*nfield];
                f->fid = *nfield;
                f->varname = vars[v];
                f->nk = (int) dimlen[i];
                f->nj = (int) dimlen[i + 1];
                f->ni = (int) dimlen[i + 2];
                f->k = k;
                f->n = (size_t) f->ni * (size_t) f->nj;
                (*nfield)++;
            }
        }
    }
    ncw_close(ncid);
}

/** Reads one horizontal field `f` across all `nsrc` input files, verifies
 * that every file has the exact same valid/missing mask as `srcs[0]`,
 * accumulates in double precision, and writes the mean into `vout`.
 */
static void average_field(field* f, int nsrc, char** srcs, int* src_ncids, float* vin, double* sum, float* vout)
{
    int j;
    size_t ij;

    for (j = 0; j < nsrc; ++j) {
        if (src_ncids != NULL) {
            int varid;

            ncw_inq_varid(src_ncids[j], f->varname, &varid);
            ncu_readfield_id(src_ncids[j], srcs[j], f->varname, varid, f->k, f->ni, f->nj, f->nk, vin);
        } else {
            ncu_readfield(srcs[j], f->varname, f->k, f->ni, f->nj, f->nk, vin);
        }

        if (j == 0) {
            for (ij = 0; ij < f->n; ++ij)
                sum[ij] = (double) vin[ij];
        } else {
            for (ij = 0; ij < f->n; ++ij) {
                int valid0 = isfinite(sum[ij]);
                int validj = isfinite(vin[ij]);

                if (valid0 != validj)
                    quit("%s: %s (k = %d): mask mismatch at element %zu compared to \"%s\"", srcs[j], f->varname, f->k, ij, srcs[IDX0]);
                if (valid0)
                    sum[ij] += (double) vin[ij];
            }
        }
    }

    for (ij = 0; ij < f->n; ++ij)
        vout[ij] = (float) (sum[ij] / (double) nsrc);
}

/**
 */
int main(int argc, char* argv[])
{
    int nsrc = 0;
    char** srcs = NULL;
    char* dst = NULL;

    /*
     * variables to average
     */
    int nvar = 0;
    char** vars = NULL;

    /*
     * variables to copy
     */
    int ncvar = 0;
    char** cvars = NULL;
    int nfield = 0;
    field* fields = NULL;
    int i;

    parse_commandline(argc, argv, &nsrc, &srcs, &dst, &nvar, &vars, &ncvar, &cvars);

#if defined(MPI)
    MPI_Init(&argc, &argv);
    MPI_Comm_size(MPI_COMM_WORLD, &nprocesses);
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
#endif

    if (rank == 0 && file_exists(dst) && !force)
        quit("destination \"%s\" exists", dst);
#if defined(MPI)
    MPI_Barrier(MPI_COMM_WORLD);
#endif

    if (verbose) {
        printlog("  %s v%s\n", PROGRAM_NAME, PROGRAM_VERSION);
        printlog("  GFU v%s\n", VERSION);
        printlog("  MPI: initialised %d process(es)\n", nprocesses);
    }
#if defined(DEBUG)
    if (verbose)
        printlog("  master PID = %3d\n", getpid());
#endif

    ncw_set_quitfn(quit);
    ncu_set_quitfn(quit);

    if (verbose) {
        printlog("  input = %s\n", srcs[IDX0]);
        for (i = 1; i < nsrc; ++i)
            printlog("          %s\n", srcs[i]);
        printlog("          (total %d files)\n", nsrc);
        printlog("  output = %s\n", dst);
    }

    if (nvar == 0) {
        if (ncvar == 0) {
            getvars(srcs[IDX0], &nvar, &vars, &ncvar, &cvars);
            if (verbose)
                printlog("  found %d variable(s) to average:", nvar);
        }
    } else {
        if (verbose)
            printlog("  averaging %d variable(s):", nvar);
        if (copytherest)
            getcvars(srcs[IDX0], nvar, vars, &ncvar, &cvars);
    }
    if (nvar == 0 && ncvar == 0)
        quit("no variables to average");
    if (verbose) {
        for (i = 0; i < nvar; ++i)
            printlog(" %s", vars[i]);
        printlog("\n");
    }
    if (ncvar > 0 && verbose) {
        printlog("  copying %d variable(s):", ncvar);
        for (i = 0; i < ncvar; ++i)
            printlog(" %s", cvars[i]);
        printlog("\n");
    }

    getfields(srcs[IDX0], nvar, vars, &nfield, &fields);
    if (verbose)
        printlog("  %d field(s)\n", nfield);

    /*
     * create destination file and copy definitions/copied variables on rank 0
     */
    {
        char dst_tmp[MAXSTRLEN];
        int ncid_dst = -1;
        int* src_ncids = NULL;
        size_t max_n = 0;

        if (rank == 0) {
            int ncid_src;

            if (snprintf(dst_tmp, MAXSTRLEN, "%s.tmp", dst) >= MAXSTRLEN)
                quit("destination too long");

            ncw_open(srcs[IDX0], NC_NOWRITE, &ncid_src);
            ncw_create(dst_tmp, NC_CLOBBER | NC_NETCDF4, &ncid_dst);
            ncw_copy_atts(ncid_src, NC_GLOBAL, ncid_dst, NC_GLOBAL);

            for (i = 0; i < nvar; ++i) {
                int varid_src;

                if (vars[i][IDX0] == 0)
                    continue;
                ncw_inq_varid(ncid_src, vars[i], &varid_src);
                ncw_copy_vardef(ncid_src, varid_src, ncid_dst);
            }
            for (i = 0; i < ncvar; ++i) {
                int varid_src;

                ncw_inq_varid(ncid_src, cvars[i], &varid_src);
                ncw_copy_vardef(ncid_src, varid_src, ncid_dst);
            }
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
            ncw_enddef(ncid_dst);

            for (i = 0; i < ncvar; ++i) {
                int varid_src;

                ncw_inq_varid(ncid_src, cvars[i], &varid_src);
                ncw_copy_vardata(ncid_src, varid_src, ncid_dst);
            }
            ncw_close(ncid_src);
        }

        for (i = 0; i < nfield; ++i)
            if (fields[i].n > max_n)
                max_n = fields[i].n;

        if (nfield > 0 && nsrc <= MAX_OPEN_SRCS) {
            int j;

            src_ncids = malloc((size_t) nsrc * sizeof(int));
            for (j = 0; j < nsrc; ++j)
                ncw_open(srcs[j], NC_NOWRITE, &src_ncids[j]);
        }

        if (nfield > 0) {
            float* vin = malloc(max_n * sizeof(float));
            double* sum = malloc(max_n * sizeof(double));
            float* vout = malloc(max_n * sizeof(float));
            float* vrecv = (rank == 0) ? malloc(max_n * sizeof(float)) : NULL;
            int i_base;

            if (verbose)
                printlog("  averaging:");

            for (i_base = 0; i_base < nfield; i_base += nprocesses) {
                int my_idx = i_base + rank;

                if (my_idx < nfield)
                    average_field(&fields[my_idx], nsrc, srcs, src_ncids, vin, sum, vout);

                if (rank == 0) {
                    int r;
                    int batch_end = i_base + nprocesses;

                    if (batch_end > nfield)
                        batch_end = nfield;

                    for (r = 0; i_base + r < batch_end; ++r) {
                        field* f = &fields[i_base + r];
                        float* vwrite = vout;
                        int varid_dst;

                        if (r > 0) {
#if defined(MPI)
                            MPI_Recv(vrecv, (int) f->n, MPI_FLOAT, r, i_base + r, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
#endif
                            vwrite = vrecv;
                        }

                        ncw_inq_varid(ncid_dst, f->varname, &varid_dst);
                        ncu_writefield_id(ncid_dst, dst_tmp, f->varname, varid_dst, f->k, f->ni, f->nj, f->nk, vwrite);
                        if (verbose)
                            printlog(".");
                    }
                } else if (my_idx < nfield) {
#if defined(MPI)
                    MPI_Send(vout, (int) fields[my_idx].n, MPI_FLOAT, 0, my_idx, MPI_COMM_WORLD);
#endif
                }
            }

            if (verbose)
                printlog("\n");

            free(vin);
            free(sum);
            free(vout);
            free(vrecv);
        }

        if (src_ncids != NULL) {
            int j;

            for (j = 0; j < nsrc; ++j)
                ncw_close(src_ncids[j]);
            free(src_ncids);
        }

        if (rank == 0) {
            ncw_close(ncid_dst);
            file_rename(dst_tmp, dst);
        }
    }

    /*
     * clean up
     */
    if (nfield > 0)
        free(fields);
    free(srcs);
    if (nvar > 0) {
        for (i = 0; i < nvar; ++i)
            free(vars[i]);
        free(vars);
    }
    if (ncvar > 0) {
        for (i = 0; i < ncvar; ++i)
            free(cvars[i]);
        free(cvars);
    }
#if defined(MPI)
    MPI_Barrier(MPI_COMM_WORLD);
#endif
    if (verbose)
        printlog("  finished\n");
#if defined(MPI)
    MPI_Finalize();
#endif

    return 0;
}
