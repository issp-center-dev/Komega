/*
 * ISSP Math Library - A library for solving linear systems in materials science
 * Copyright (C) 2016 Mitsuaki Kawamura
 *
 * Example of libshiftk, the library of the sample program ShiftK.out, called
 * from C (shiftk.h): dynamical Green's function of a spin chain,
 *
 *     G(z) = <b| (z - H)^{-1} |b>,
 *
 * for several frequencies z at once with the shifted BiCG method. The
 * Hamiltonian (Heisenberg chain with a Dzyaloshinskii-Moriya term, the model
 * of the namelist "ham" of ShiftK.out) is kept inside the library and is
 * never stored as a matrix; the vector b is given by this program.
 *
 * The result is compared with a direct solution: the matrix is obtained by
 * applying the Hamiltonian of the library to the unit vectors.
 * See the manual of the sample program (chapter "Library and Python front
 * end", section "Calling the library from C").
 */
#include <complex.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include "shiftk.h"

#define NZ 5

/* Stop at the first error of the library */
static void check(int ierr, const char *what) {
  if (ierr != SHIFTK_OK) {
    fprintf(stderr, "%s failed with the error code %d\n", what, ierr);
    shiftk_finalize();
    exit(1);
  }
}

/* x = A^{-1} x by Gaussian elimination with partial pivoting; A (n x n,
 * a[i * n + j]) is destroyed. Only for the comparison. */
static void direct_solve(int n, double complex *a, double complex *x) {
  int i, j, k, p;
  double complex t;
  for (k = 0; k < n; k++) {
    p = k;
    for (i = k + 1; i < n; i++)
      if (cabs(a[i * n + k]) > cabs(a[p * n + k])) p = i;
    for (j = 0; j < n; j++) {
      t = a[k * n + j]; a[k * n + j] = a[p * n + j]; a[p * n + j] = t;
    }
    t = x[k]; x[k] = x[p]; x[p] = t;
    for (i = k + 1; i < n; i++) {
      t = a[i * n + k] / a[k * n + k];
      for (j = k; j < n; j++) a[i * n + j] -= t * a[k * n + j];
      x[i] -= t * x[k];
    }
  }
  for (k = n - 1; k >= 0; k--) {
    for (j = k + 1; j < n; j++) x[k] -= a[k * n + j] * x[j];
    x[k] /= a[k * n + k];
  }
}

/* Like fmax(), but a NaN is kept (fmax() and a comparison with ">" drop it,
 * and the check of the result would pass). */
static double max_or_nan(double a, double b) { return (b > a || b != b) ? b : a; }

int main(void) {
  /* [setup] */
  int nsite = 6;                                   /* 2^6 = 64 states */
  double Jx = 1.0, Jy = 1.0, Jz = 0.8, Dz = 0.3;   /* Dz /= 0: complex H, BiCG */
  int maxloops = 0, convfactor = 10;               /* 0: up to the dimension */
  int ndim, lbicg, nomega, maxl;
  double threshold;
  double complex *b;
  int i;

  /* the messages of the library go to this file, not to the screen */
  check(shiftk_init("shiftk_green.log"), "shiftk_init");
  check(shiftk_set_ham_chain(&nsite, &Jx, &Jy, &Jz, &Dz), "shiftk_set_ham_chain");
  check(shiftk_set_cg(&maxloops, &convfactor), "shiftk_set_cg");
  check(shiftk_get_info(&ndim, &lbicg, &nomega, &maxl, &threshold), "shiftk_get_info");

  /* right hand side vector: any vector of the dimension of the Hamiltonian */
  b = (double complex *)malloc(ndim * sizeof(double complex));
  for (i = 0; i < ndim; i++) b[i] = cos(0.3 * i) + I * sin(0.7 * i + 0.2);
  check(shiftk_set_rhs(b), "shiftk_set_rhs");
  /* [setup-end] */

  /* [green] */
  int nz = NZ, mode = SHIFTK_NORMAL, outrestart = 0, status[3];
  double complex z[NZ], g[NZ];
  int iz;

  for (iz = 0; iz < nz; iz++) z[iz] = -2.0 + 1.0 * iz + 0.1 * I;
  check(shiftk_green(&nz, z, &mode, &outrestart, g, status), "shiftk_green");
  if (status[1] != 0) {            /* not an error code: check it separately */
    fprintf(stderr, "not converged in %d iterations\n", abs(status[0]));
    shiftk_finalize();
    return 1;
  }
  /* [green-end] */

  /* [check] */
  /* the matrix, column by column, from the product of the library */
  double complex *h = (double complex *)malloc((size_t)ndim * ndim * sizeof(double complex));
  double complex *a = (double complex *)malloc((size_t)ndim * ndim * sizeof(double complex));
  double complex *e = (double complex *)calloc(ndim, sizeof(double complex));
  double complex *col = (double complex *)malloc(ndim * sizeof(double complex));
  double complex gref;
  double err, maxerr = 0.0;
  int j;

  for (j = 0; j < ndim; j++) {
    e[j] = 1.0;
    check(shiftk_ham_prod(e, col), "shiftk_ham_prod");
    e[j] = 0.0;
    for (i = 0; i < ndim; i++) h[i * ndim + j] = col[i];
  }
  check(shiftk_finalize(), "shiftk_finalize");

  printf("# dimension %d, %s, %d iterations\n", ndim, lbicg ? "BiCG" : "COCG",
         abs(status[0]));
  printf("# Re(z) Im(z) Re(G) Im(G) |G - G_direct|\n");
  for (iz = 0; iz < nz; iz++) {
    for (i = 0; i < ndim * ndim; i++) a[i] = -h[i];
    for (i = 0; i < ndim; i++) {
      a[i * ndim + i] += z[iz];
      col[i] = b[i];
    }
    direct_solve(ndim, a, col);                    /* col = (z - H)^{-1} b */
    gref = 0.0;
    for (i = 0; i < ndim; i++) gref += conj(b[i]) * col[i];
    err = cabs(g[iz] - gref);
    maxerr = max_or_nan(maxerr, err);
    printf("%8.3f %6.3f %15.8e %15.8e %9.2e\n", creal(z[iz]), cimag(z[iz]),
           creal(g[iz]), cimag(g[iz]), err);
  }
  printf("max |G - G_direct| = %.3e\n", maxerr);
  /* [check-end] */

  free(b); free(h); free(a); free(e); free(col);
  if (!(maxerr < 1e-7)) {
    fprintf(stderr, "FAILED: the result differs from the direct solution\n");
    return 1;
  }
  return 0;
}
