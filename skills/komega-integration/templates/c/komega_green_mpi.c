/*
 * Template: komega_green.c for a host code whose vectors are distributed
 * over MPI processes. Komega never moves vector data: the host's product
 * does all the exchange, the library only sums the inner products over the
 * communicator it is given.
 *
 * What changes with MPI:
 *   - ndim is the LOCAL dimension, the vectors are the local parts
 *     (ndim = 0 on a process is allowed);
 *   - komega_bicg_set_comm() gives the communicator: <mpi.h> must be
 *     included BEFORE komega_wrap.h, and the library must have been built
 *     with --with-mpi. Without the communicator the library sums locally
 *     only and the result is wrong without any message;
 *   - the projection must return the value reduced over all the processes;
 *   - all the processes call komega_bicg_solve() together.
 *
 * Public domain (CC0). Parts to replace are marked "HOST:".
 *
 * Build:
 *   mpicc -O2 -I$KOMEGA/include -c komega_green_mpi.c
 *   mpif90 -fopenmp -o komega_green_mpi komega_green_mpi.o -L$KOMEGA/lib -lkomega -lblas -lm \
 *       -Wl,-rpath,$KOMEGA/lib
 * Run:  mpirun -np 1 ./komega_green_mpi 12; mpirun -np 3 ./komega_green_mpi 12
 *       (the printed values must not depend on the number of processes)
 */
#include <complex.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <mpi.h>
#include "komega_wrap.h"

/* ---------------------------------------------------------------- HOST: --
 * Demonstration: the open chain, sites distributed in contiguous blocks.
 * The product exchanges one boundary value with each neighbour.
 * As in the serial template, "out" must be OVERWRITTEN with H v (clear it
 * first if the host routine accumulates). */
typedef struct {
  MPI_Comm comm;
  int rank, nproc;
  int nsite;  /* global dimension */
  int first;  /* global index of the first local site */
  int nlocal; /* local dimension */
  double hopping;
} host_t;

static void host_matvec(const double _Complex *v, double _Complex *out, void *ctx) {
  host_t *h = (host_t *)ctx;
  int i, n = h->nlocal, left = MPI_PROC_NULL, right = MPI_PROC_NULL;
  double _Complex from_left = 0.0, from_right = 0.0, mine_first = 0.0, mine_last = 0.0;
  /* neighbours = nearest processes with a non-empty block */
  if (n > 0) {
    int r;
    mine_first = v[0];
    mine_last = v[n - 1];
    if (h->first > 0)
      for (r = h->rank - 1; r >= 0; r--)
        if (((long)h->nsite * (r + 1)) / h->nproc - ((long)h->nsite * r) / h->nproc > 0) { left = r; break; }
    if (h->first + n < h->nsite)
      for (r = h->rank + 1; r < h->nproc; r++)
        if (((long)h->nsite * (r + 1)) / h->nproc - ((long)h->nsite * r) / h->nproc > 0) { right = r; break; }
  }
  MPI_Sendrecv(&mine_last, 1, MPI_C_DOUBLE_COMPLEX, right, 1,
               &from_left, 1, MPI_C_DOUBLE_COMPLEX, left, 1, h->comm, MPI_STATUS_IGNORE);
  MPI_Sendrecv(&mine_first, 1, MPI_C_DOUBLE_COMPLEX, left, 2,
               &from_right, 1, MPI_C_DOUBLE_COMPLEX, right, 2, h->comm, MPI_STATUS_IGNORE);
  for (i = 0; i < n; i++) {
    double _Complex vl = (i > 0) ? v[i - 1] : from_left;
    double _Complex vr = (i < n - 1) ? v[i + 1] : from_right;
    out[i] = -h->hopping * (vl + vr);
  }
}
#define host_matvec_dagger host_matvec /* Hermitian model only */

/* <site 0|v>: the process which owns site 0 contributes, the sum is taken
 * over all of them. Every process must get the same value. */
static void host_project(const double _Complex *v, double _Complex *r_l, void *ctx) {
  host_t *h = (host_t *)ctx;
  double _Complex mine = (h->first == 0 && h->nlocal > 0) ? v[0] : 0.0;
  MPI_Allreduce(&mine, r_l, 1, MPI_C_DOUBLE_COMPLEX, MPI_SUM, h->comm);
}
/* ------------------------------------------------------------ end HOST -- */

static double _Complex chain_exact_g00(int nsite, double hopping, double _Complex z) {
  const double pi = 3.14159265358979323846;
  double _Complex g = 0.0;
  int k;
  for (k = 1; k <= nsite; k++) {
    double th = k * pi / (nsite + 1), s = sin(th);
    g += 2.0 / (nsite + 1) * s * s / (z + 2.0 * hopping * cos(th));
  }
  return g;
}

int main(int argc, char **argv) {
  enum { NZ = 9, NL = 1 };
  host_t host;
  komega_bicg_problem prob = {0};
  double _Complex z[NZ], g[NL * NZ], *rhs;
  double res[NZ], err = 0.0;
  int code, iter = 0, k, ok = 1, bad = 0, anybad;

  /* The host owns MPI_Init / MPI_Finalize; Komega calls neither. */
  MPI_Init(&argc, &argv);
  host.comm = MPI_COMM_WORLD;
  MPI_Comm_rank(host.comm, &host.rank);
  MPI_Comm_size(host.comm, &host.nproc);
  host.nsite = (argc > 1) ? atoi(argv[1]) : 4;
  host.hopping = 1.0;
  if (host.nsite < 1) {
    if (host.rank == 0) fprintf(stderr, "usage: %s [nsite >= 1]\n", argv[0]);
    MPI_Finalize();
    return 2;
  }
  host.first = (int)(((long)host.nsite * host.rank) / host.nproc);
  host.nlocal = (int)(((long)host.nsite * (host.rank + 1)) / host.nproc) - host.first;

  for (k = 0; k < NZ; k++) z[k] = (-2.0 + 0.5 * k) + 0.25 * I;
  rhs = calloc((size_t)(host.nlocal > 0 ? host.nlocal : 1), sizeof(*rhs));
  /* A failure on one process must be decided by all of them before the
   * solver is entered (the others would wait in a reduction for ever). */
  if (rhs == NULL) bad = 1;
  MPI_Allreduce(&bad, &anybad, 1, MPI_INT, MPI_MAX, host.comm);
  if (anybad) {
    if (host.rank == 0) fprintf(stderr, "FAILED: no memory\n");
    free(rhs);
    MPI_Finalize();
    return 1;
  }
  if (host.first == 0 && host.nlocal > 0) rhs[0] = 1.0;

  prob.ndim = host.nlocal; /* local */
  prob.nl = NL;
  prob.nz = NZ;
  prob.z = z;
  prob.itermax = 1000;
  prob.threshold = 1e-12;
  prob.matvec = host_matvec;
  prob.matvec_dagger = host_matvec_dagger;
  prob.project = host_project; /* required with a communicator */
  prob.ctx = &host;
  komega_bicg_set_comm(&prob, host.comm);

  /* The return value is the same on all the processes. */
  code = komega_bicg_solve(&prob, rhs, g, NULL, res, &iter);
  free(rhs);
  if (code != KOMEGA_CONVERGED) {
    if (host.rank == 0)
      fprintf(stderr, "FAILED: %s (code %d)\n", komega_status_message(code), code);
    MPI_Finalize();
    return 1;
  }
  /* g and res are the same on every process: print on one. */
  for (k = 0; k < NZ; k++) {
    double e = cabs(g[k] - chain_exact_g00(host.nsite, host.hopping, z[k]));
    if (e > err) err = e;
    if (!(e <= 1e-8)) ok = 0;
    if (host.rank == 0)
      printf("%8.4f %8.4f %18.12f %18.12f %9.1e %9.1e\n", creal(z[k]), cimag(z[k]),
             creal(g[k]), cimag(g[k]), res[k], e);
  }
  if (host.rank == 0)
    printf("%d processes, nsite %d, %d iterations: max |G - G_exact| = %.2e\n%s\n",
           host.nproc, host.nsite, iter, err, ok ? "OK" : "FAILED");
  MPI_Finalize();
  return ok ? 0 : 1;
}
