/*
 * ISSP Math Library - A library for solving linear systems in materials science
 * Copyright (C) 2016 Mitsuaki Kawamura
 *
 * Example of the shifted BiCG solver of Komega with vectors distributed
 * over MPI processes: the local Green's function of the tight-binding chain
 * of green_chain.c,
 *
 *     G(omega) = <i0| (omega + i eta - H)^{-1} |i0>,
 *
 * with the sites divided into one block per process.
 *
 * Komega never moves vector data between processes. It only sums the inner
 * products over the communicator it is given; the products H v and H^dagger v
 * (with the exchange of the boundary values) and the projection <i0|v> are
 * done by this program. What changes against a serial program:
 *
 *   - the library must have been built with --with-mpi;
 *   - ndim is the LOCAL dimension and the vectors are the local parts;
 *   - komega_bicg_init gets a pointer to the Fortran handle of the
 *     communicator, MPI_Comm_c2f(comm) (NULL: no reduction; on more than
 *     one process each of them then iterates on its own part, with wrong
 *     results or a breakdown on some of them only);
 *   - the projection r_l must be the value summed over all processes, the
 *     same on every process;
 *   - all processes call the routines together. status is the same on every
 *     process, so that they leave the loop together.
 *
 * The result does not depend on the number of processes (up to rounding) and
 * is compared with a direct solution. See the tutorial in the manual.
 */
#include <complex.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <mpi.h>
#include "komega.h"

#define NSITE 100          /* number of sites = global dimension */
#define SITE0 (NSITE / 2)  /* the site i0 of the Green's function */
#define NZ 11              /* number of frequencies */
#define HOPPING 1.0        /* H_{i,i+1} = H_{i+1,i} = -HOPPING */
#define GAMMA 0.5          /* H_{N-1,N-1} = -i GAMMA: absorbing end, H is not Hermitian */

/* [layout] */
typedef struct {
  MPI_Comm comm;
  int first;        /* global index of the first site of this process */
  int nlocal;       /* number of sites of this process (may be 0) */
  int left, right;  /* ranks of the neighbouring blocks, or MPI_PROC_NULL */
} layout_t;

/* Sites first .. first + nlocal - 1 belong to process rank; the neighbours
 * are the nearest processes which have a site. */
static void make_layout(layout_t *l, MPI_Comm comm) {
  int rank, nproc, r;
  MPI_Comm_rank(comm, &rank);
  MPI_Comm_size(comm, &nproc);
  l->comm = comm;
  l->first = (int)(((long)NSITE * rank) / nproc);
  l->nlocal = (int)(((long)NSITE * (rank + 1)) / nproc) - l->first;
  l->left = l->right = MPI_PROC_NULL;
  if (l->nlocal == 0) return;
  for (r = rank - 1; r >= 0 && l->left == MPI_PROC_NULL; r--)
    if (((long)NSITE * (r + 1)) / nproc > ((long)NSITE * r) / nproc) l->left = r;
  for (r = rank + 1; r < nproc && l->right == MPI_PROC_NULL; r++)
    if (((long)NSITE * (r + 1)) / nproc > ((long)NSITE * r) / nproc) l->right = r;
}
/* [layout-end] */

/* [matvec] */
/* out = H v (sign = -1) or H^dagger v (sign = +1: the sign of the absorbing
 * term changes). v and out are the local parts; one value is exchanged with
 * each neighbour. */
static void matvec(const layout_t *l, const double complex *v, double complex *out,
                   double sign) {
  double complex from_left = 0.0, from_right = 0.0, first = 0.0, last = 0.0;
  int i, n = l->nlocal;
  if (n > 0) {
    first = v[0];
    last = v[n - 1];
  }
  MPI_Sendrecv(&last, 1, MPI_C_DOUBLE_COMPLEX, l->right, 1,
               &from_left, 1, MPI_C_DOUBLE_COMPLEX, l->left, 1, l->comm, MPI_STATUS_IGNORE);
  MPI_Sendrecv(&first, 1, MPI_C_DOUBLE_COMPLEX, l->left, 2,
               &from_right, 1, MPI_C_DOUBLE_COMPLEX, l->right, 2, l->comm, MPI_STATUS_IGNORE);
  for (i = 0; i < n; i++) {
    double complex vl = (i > 0) ? v[i - 1] : from_left;
    double complex vr = (i < n - 1) ? v[i + 1] : from_right;
    out[i] = -HOPPING * (vl + vr);
  }
  if (n > 0 && l->first + n == NSITE) out[n - 1] += sign * I * GAMMA * v[n - 1];
}
/* [matvec-end] */

/* [project] */
/* <i0|v>: the process which holds the site i0 contributes, and the sum over
 * the processes gives every process the same value. */
static double complex project(const layout_t *l, const double complex *v) {
  double complex mine = 0.0, all;
  if (SITE0 >= l->first && SITE0 < l->first + l->nlocal) mine = v[SITE0 - l->first];
  MPI_Allreduce(&mine, &all, 1, MPI_C_DOUBLE_COMPLEX, MPI_SUM, l->comm);
  return all;
}
/* [project-end] */

/* <i0|(z - H)^{-1}|i0> by Gaussian elimination of the tridiagonal matrix
 * (the whole matrix, on one process) */
static double complex direct(double complex z) {
  static double complex diag[NSITE], rhs[NSITE];
  double complex x = 0.0;
  int i;
  for (i = 0; i < NSITE; i++) {
    diag[i] = z;
    rhs[i] = (i == SITE0) ? 1.0 : 0.0;
  }
  diag[NSITE - 1] += I * GAMMA;
  /* off-diagonal elements of (z - H) are +HOPPING */
  for (i = 1; i < NSITE; i++) {
    double complex f = HOPPING / diag[i - 1];
    diag[i] -= f * HOPPING;
    rhs[i] -= f * rhs[i - 1];
  }
  for (i = NSITE - 1; i >= SITE0; i--)
    x = (rhs[i] - (i < NSITE - 1 ? HOPPING * x : 0.0)) / diag[i];
  return x;
}

int main(int argc, char **argv) {
  layout_t l;
  double complex z[NZ], x[NZ], r_l[1];
  double complex *v2 = NULL, *v4 = NULL, *v12 = NULL, *v14 = NULL;
  double res[NZ], threshold = 1e-10, err = 0.0;
  int ndim, nl = 1, nz = NZ, itermax = 1000, status[3] = {0, 0, 0};
  int fcomm, rank, nproc, iter, k, ok = 1, bad, anybad;
  size_t nalloc;

  /* The program owns MPI_Init and MPI_Finalize; Komega calls neither. */
  MPI_Init(&argc, &argv);
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  MPI_Comm_size(MPI_COMM_WORLD, &nproc);
  make_layout(&l, MPI_COMM_WORLD);

  for (k = 0; k < NZ; k++) z[k] = -2.5 + 5.0 * k / (NZ - 1) + 0.1 * I;

  /* A failure on one process is made known to all of them before the solver
   * is entered: the others would wait in a reduction for ever. */
  nalloc = (size_t)(l.nlocal > 0 ? l.nlocal : 1);
  v2 = calloc(nalloc, sizeof(*v2));
  v4 = calloc(nalloc, sizeof(*v4));
  v12 = calloc(nalloc, sizeof(*v12));
  v14 = calloc(nalloc, sizeof(*v14));
  bad = (v2 == NULL || v4 == NULL || v12 == NULL || v14 == NULL);
  MPI_Allreduce(&bad, &anybad, 1, MPI_INT, MPI_MAX, l.comm);
  if (anybad) {
    if (rank == 0) fprintf(stderr, "FAILED: no memory\n");
    ok = 0;
    goto finish;
  }

  /* [setup] */
  /* v2 = right-hand side |i0>, v4 = the shadow vector (the same vector):
   * the local parts, non-zero on the process which holds the site i0 only */
  if (SITE0 >= l.first && SITE0 < l.first + l.nlocal) {
    v2[SITE0 - l.first] = 1.0;
    v4[SITE0 - l.first] = 1.0;
  }

  ndim = l.nlocal;                        /* local dimension */
  fcomm = (int)MPI_Comm_c2f(l.comm);      /* Fortran handle of the communicator */
  komega_bicg_init(&ndim, &nl, &nz, x, z, &itermax, &threshold, &fcomm);
  /* [setup-end] */

  /* [loop] */
  for (iter = 0; iter < itermax; iter++) {
    r_l[0] = project(&l, v2);            /* summed over the processes */
    matvec(&l, v2, v12, -1.0);           /* v12 = H v2 */
    matvec(&l, v4, v14, +1.0);           /* v14 = H^dagger v4 */
    komega_bicg_update(v12, v2, v14, v4, x, r_l, status);
    if (status[0] < 0) break;            /* the same on every process */
  }
  /* [loop-end] */

  if (status[0] >= 0 || status[1] != 0) {
    if (rank == 0)
      fprintf(stderr, "FAILED: status = (%d, %d, %d)\n", status[0], status[1], status[2]);
    komega_bicg_finalize();
    ok = 0;
    goto finish;
  }
  komega_bicg_getresidual(res);
  komega_bicg_finalize();

  /* x and res are the same on every process: one of them prints. */
  for (k = 0; k < NZ; k++) {
    double d = cabs(x[k] - direct(z[k]));
    if (!(d <= 1e-8)) ok = 0;            /* false also for a NaN */
    if (!(d <= err)) err = d;
    if (rank == 0)
      printf("%10.4f %14.6e %14.6e %9.1e\n", creal(z[k]), creal(x[k]), cimag(x[k]), res[k]);
  }
  if (rank == 0)
    printf("%d %s, %d iterations: max |G - G_direct| = %.2e\n%s\n", nproc,
           nproc == 1 ? "process" : "processes", -status[0], err, ok ? "OK" : "FAILED");

finish:
  free(v2);
  free(v4);
  free(v12);
  free(v14);
  MPI_Finalize();
  return ok ? 0 : 1;
}
