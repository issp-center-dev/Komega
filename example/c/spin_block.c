/*
 * ISSP Math Library - A library for solving linear systems in materials science
 * Copyright (C) 2016 Mitsuaki Kawamura
 *
 * Example of the shifted block BiCG solver with deflation (libkomega_block):
 * right-hand sides which are linearly dependent.
 *
 * Heisenberg chain of 8 spins 1/2 with periodic boundary conditions,
 * H = sum_i S_i . S_{i+1}. The dynamical spin correlation
 *
 *     G_ij(w) = <0| S^z_i (E_0 + w + i eta - H)^{-1} S^z_j |0>
 *
 * needs the 8 right-hand sides S^z_j |0>. The ground state |0> has total
 * S^z = 0, so that their sum vanishes: the block has rank 7, and the solver
 * without deflation (komega_bbicg_init) refuses it. Translation symmetry
 * makes the block Krylov subspace stop growing in some directions earlier
 * than in others, so that the blocks lose rank again during the iteration.
 * With komega_bbicg_init_defl both are handled, and the 8 x 8 matrix G is
 * obtained for the 8 original right-hand sides.
 *
 * The program compares G with separate solves of the 8 columns, checks the
 * sum rule sum_j G_ij = 0, and prints the numbers of products with H of the
 * two ways. See the tutorial in the manual of the Komega library.
 */
#include <complex.h>
#include <math.h>
#include <stdio.h>
#include <string.h>
#include "komega.h"

/* [model] */
#define NSPIN 8
#define NDIM 256           /* 2^NSPIN: bit i of the index = spin i is up */
#define NRHS NSPIN         /* one right-hand side for each site */
#define NZ 41              /* frequencies */

/* out = H v for the first ncol vectors of a block, stored column by column.
 * H is real and symmetric, so the same function serves as H^dagger v. */
static void chain_matvec(int ncol, const double complex *v, double complex *out) {
  int b, s, i;
  for (b = 0; b < ncol; b++)
    for (s = 0; s < NDIM; s++) {
      double complex t = 0.0;
      for (i = 0; i < NSPIN; i++) {
        int j = (i + 1) % NSPIN, si = (s >> i) & 1, sj = (s >> j) & 1;
        if (si == sj) t += 0.25 * v[s + NDIM * b];
        else t += -0.25 * v[s + NDIM * b] + 0.5 * v[(s ^ (1 << i) ^ (1 << j)) + NDIM * b];
      }
      out[s + NDIM * b] = t;
    }
}
/* [model-end] */

/* Ground state by the power method for 2 - H (the largest eigenvalue of H
 * is 2), starting from a vector with total S^z = 0. Returns the energy. */
static double ground_state(double complex *gs) {
  static double complex hv[NDIM];
  double e0 = 0.0, nrm;
  int s, i, it;
  for (s = 0; s < NDIM; s++) {
    int nup = 0;
    for (i = 0; i < NSPIN; i++) nup += (s >> i) & 1;
    gs[s] = (nup == NSPIN / 2) ? 1.0 + 0.37 * sin(1.0 + 3.0 * s) : 0.0;
  }
  for (it = 0; it < 1000; it++) {
    chain_matvec(1, gs, hv);
    e0 = 0.0;
    nrm = 0.0;
    for (s = 0; s < NDIM; s++) {
      e0 += creal(conj(gs[s]) * hv[s]);
      nrm += creal(conj(gs[s]) * gs[s]);
    }
    e0 /= nrm;
    nrm = 0.0;
    for (s = 0; s < NDIM; s++) {
      gs[s] = 2.0 * gs[s] - hv[s];
      nrm += creal(conj(gs[s]) * gs[s]);
    }
    for (s = 0; s < NDIM; s++) gs[s] /= sqrt(nrm);
  }
  return e0;
}

static double complex v2[NDIM * NRHS], v4[NDIM * NRHS], v12[NDIM * NRHS], v14[NDIM * NRHS];
static double complex rhs[NDIM * NRHS], r_l[NRHS * NRHS], z[NZ];

/* The loop of the solver with deflation for the first nrhs columns of b.
 * x[a + NRHS * (b + nrhs * k)]; returns the status code, *nprod = number of
 * vectors multiplied by H (and as many by H^dagger). */
static int solve(int nrhs, const double complex *b, double complex *x, int *iter, int *nprod,
                 int *info, int verbose) {
  int ndim = NDIM, nl = NRHS, nz = NZ, itermax = 1000, status[3], a, c, s, width, last = -1;
  double threshold = 1e-10, deftol = 0.0, drop[NRHS];
  /* [init] */
  memcpy(v2, b, sizeof(double complex) * NDIM * (size_t)nrhs);
  memcpy(v4, b, sizeof(double complex) * NDIM * (size_t)nrhs);   /* shadow block = B */
  komega_bbicg_init_defl(&ndim, &nrhs, &nl, &nz, x, z, &itermax, &threshold, &deftol, v2, v4,
                         status, NULL);
  /* [init-end] */
  *iter = 0;
  *nprod = 0;
  if (status[1] != 0) return status[1];
  /* [loop] */
  while (status[0] >= 0) {
    komega_bbicg_getdefl(info, drop);
    width = info[0];                      /* columns in use: the first "width" */
    if (verbose && width != last) {
      printf("  iteration %3d: width %d\n", *iter + 1, width);
      last = width;
    }
    chain_matvec(width, v2, v12);         /* H V_k */
    chain_matvec(width, v4, v14);         /* H^dagger W_k */
    for (c = 0; c < width; c++)           /* r_l = (left vectors)^dagger V_k */
      for (a = 0; a < NRHS; a++) {
        double complex t = 0.0;
        for (s = 0; s < NDIM; s++) t += conj(rhs[s + NDIM * a]) * v2[s + NDIM * c];
        r_l[a + NRHS * c] = t;
      }
    komega_bbicg_update(v12, v2, v14, v4, x, r_l, status);
    *nprod += width;
    ++*iter;
  }
  komega_bbicg_getdefl(info, drop);
  /* [loop-end] */
  komega_bbicg_finalize();
  return status[1];
}

int main(void) {
  static double complex gs[NDIM], g[NRHS * NRHS * NZ], g1[NRHS * NZ], x0[NRHS * NRHS * NZ];
  double e0, eta = 0.1, err = 0.0, sum = 0.0, big = 0.0, res;
  int s, j, a, k, iter, nprod, info[6], st, status[3], it1, np1, info1[6];
  int ndim = NDIM, nrhs = NRHS, nl = NRHS, nz = NZ, itermax = 1000, iter_sep = 0, prod_sep = 0;
  double threshold = 1e-10;

  e0 = ground_state(gs);
  chain_matvec(1, gs, v12);
  res = 0.0;
  for (s = 0; s < NDIM; s++) res += pow(cabs(v12[s] - e0 * gs[s]), 2);
  printf("ground-state energy %.10f (residual %.1e)\n", e0, sqrt(res));

  /* [rhs] */
  for (j = 0; j < NRHS; j++)            /* column j = S^z_j |0> */
    for (s = 0; s < NDIM; s++) rhs[s + NDIM * j] = (((s >> j) & 1) ? 0.5 : -0.5) * gs[s];
  for (k = 0; k < NZ; k++) z[k] = e0 + 4.0 * k / (NZ - 1) + eta * I;
  /* [rhs-end] */

  /* without deflation the dependent block is refused */
  memcpy(v2, rhs, sizeof(rhs));
  memcpy(v4, rhs, sizeof(rhs));
  komega_bbicg_init(&ndim, &nrhs, &nl, &nz, x0, z, &itermax, &threshold, v2, v4, status, NULL);
  printf("komega_bbicg_init:      status %d (6: the columns are linearly dependent)\n", status[1]);
  if (status[1] == 0) komega_bbicg_finalize();

  /* [solve] */
  printf("komega_bbicg_init_defl:\n");
  st = solve(NRHS, rhs, g, &iter, &nprod, info, 1);
  printf("  status %d, %d iterations, %d products with H\n", st, iter, nprod);
  printf("  rank of the right-hand sides %d of %d, %d columns left out later, %d restarts\n",
         info[1], NRHS, info[2], info[3]);
  /* [solve-end] */

  /* [check] */
  /* the same by separate solves of the columns */
  for (j = 0; j < NRHS; j++) {
    int st1 = solve(1, rhs + NDIM * j, g1, &it1, &np1, info1, 0);
    if (st1 != 0) st = st1;
    iter_sep += it1;
    prod_sep += np1;
    for (k = 0; k < NZ; k++)
      for (a = 0; a < NRHS; a++) {
        double d = cabs(g[a + NRHS * (j + NRHS * k)] - g1[a + NRHS * k]);
        if (!(d <= err)) err = d;
        if (cabs(g1[a + NRHS * k]) > big) big = cabs(g1[a + NRHS * k]);
      }
  }
  /* sum rule: sum_j S^z_j |0> = 0 */
  for (k = 0; k < NZ; k++)
    for (a = 0; a < NRHS; a++) {
      double complex t = 0.0;
      for (j = 0; j < NRHS; j++) t += g[a + NRHS * (j + NRHS * k)];
      if (!(cabs(t) <= sum)) sum = cabs(t);
    }
  printf("8 separate solves:      %d iterations, %d products with H\n", iter_sep, prod_sep);
  printf("max |G - G(separate)| = %.1e (largest |G| %.2f), max |sum_j G_ij| = %.1e\n", err, big, sum);
  /* [check-end] */

  /* -Im G(q = pi, w) / pi: the spectrum of the staggered spin */
  printf("#  w      -Im G(pi, w) / pi\n");
  for (k = 0; k < NZ; k += 4) {
    double complex t = 0.0;
    for (j = 0; j < NRHS; j++)
      for (a = 0; a < NRHS; a++) t += (((a + j) % 2) ? -1.0 : 1.0) * g[a + NRHS * (j + NRHS * k)];
    printf("  %5.2f  %12.6f\n", creal(z[k]) - e0, -cimag(t) / NRHS / 3.14159265358979323846);
  }

  if (st != 0 || info[1] != NRHS - 1 || !(err < 1e-7 * big) || !(sum < 1e-7 * big)) {
    printf("FAILED\n");
    return 1;
  }
  return 0;
}
