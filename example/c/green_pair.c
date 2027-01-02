/*
 * ISSP Math Library - A library for solving linear systems in materials science
 * Copyright (C) 2016 Mitsuaki Kawamura
 *
 * Example of the solver objects of the shifted BiCG solver (experimental
 * interface of komega.h): local Green's functions
 *
 *     G(omega) = <i0| (omega + i eta - H)^{-1} |i0>
 *
 * of two different tight-binding chains with an absorbing end, calculated
 * in one process. The program
 *
 *   1. calls komega_bicg_green: the whole solve, with the products H v and
 *      H^dagger v given as functions which return an error code,
 *   2. advances two solves in turn, one iteration each, through two solver
 *      objects (komega_bicg_solver_create / _step / _destroy),
 *   3. shows what happens when a product reports an error, and that the
 *      calculation can simply be repeated afterwards,
 *
 * and compares the results with a direct solution of the tridiagonal
 * systems. See the tutorial in the manual of the Komega library.
 */
#include <complex.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include "komega.h"

/* [model] */
#define NMAX 120           /* largest number of sites */
#define NOMEGA 41          /* number of frequencies */

typedef struct {
  int nsite;               /* number of sites = dimension of the vectors */
  int site0;               /* the site i0 of the Green's function */
  double hopping;          /* H_{i,i+1} = H_{i+1,i} = -hopping */
  double gamma;            /* H_{N-1,N-1} = -i gamma: absorbing end, H is not Hermitian */
  long nprod;              /* number of products H v done so far */
  long fail_at;            /* the product with this number reports an error (0: none) */
} chain_t;
/* [model-end] */

/* [callbacks] */
/* hv = H v; returns 0, or a non-zero code of the caller for an error */
static int chain_matvec(void *ctx, int64_t ndim, const double complex *v, double complex *hv) {
  chain_t *c = (chain_t *)ctx;
  int i, n = (int)ndim;
  for (i = 0; i < n; i++) {
    hv[i] = 0.0;
    if (i > 0) hv[i] -= c->hopping * v[i - 1];
    if (i < n - 1) hv[i] -= c->hopping * v[i + 1];
  }
  hv[n - 1] -= I * c->gamma * v[n - 1];
  c->nprod++;
  if (c->fail_at > 0 && c->nprod == c->fail_at) return 3; /* e.g. a device error */
  return 0;
}

/* hv = H^dagger v: the sign of the absorbing term changes */
static int chain_matvec_adj(void *ctx, int64_t ndim, const double complex *v, double complex *hv) {
  chain_t *c = (chain_t *)ctx;
  int i, n = (int)ndim;
  for (i = 0; i < n; i++) {
    hv[i] = 0.0;
    if (i > 0) hv[i] -= c->hopping * v[i - 1];
    if (i < n - 1) hv[i] -= c->hopping * v[i + 1];
  }
  hv[n - 1] += I * c->gamma * v[n - 1];
  return 0;
}

/* r_l[0] = <i0|v>: the component at the site i0 */
static int chain_project(void *ctx, int64_t ndim, int nl, const double complex *v,
                         double complex *r_l) {
  chain_t *c = (chain_t *)ctx;
  (void)ndim; (void)nl;
  r_l[0] = v[c->site0];
  return 0;
}
/* [callbacks-end] */

/* G(z) by elimination of the tridiagonal matrix z - H (reference) */
static double complex direct_green(const chain_t *c, double complex z) {
  static double complex diag[NMAX], rhs[NMAX];
  int i, n = c->nsite;
  double t = c->hopping;
  for (i = 0; i < n; i++) { diag[i] = z; rhs[i] = 0.0; }
  diag[n - 1] += I * c->gamma;
  rhs[c->site0] = 1.0;
  /* off-diagonal elements of z - H are +t */
  for (i = 1; i < n; i++) {
    double complex f = t / diag[i - 1];
    diag[i] -= f * t;
    rhs[i] -= f * rhs[i - 1];
  }
  rhs[n - 1] /= diag[n - 1];
  for (i = n - 2; i >= c->site0; i--) rhs[i] = (rhs[i] - t * rhs[i + 1]) / diag[i];
  return rhs[c->site0];
}

static double max_error(const chain_t *c, const double complex *z, const double complex *g) {
  double err = 0.0;
  int k;
  for (k = 0; k < NOMEGA; k++) {
    double e = cabs(g[k] - direct_green(c, z[k]));
    if (!(e <= err)) err = e;
  }
  return err;
}

int main(void) {
  chain_t ca = {100, 50, 1.0, 0.5, 0, 0}, cb = {120, 30, 0.7, 1.0, 0, 0};
  double complex z[NOMEGA], ga[NOMEGA], gb[NOMEGA];
  static double complex rhs_a[NMAX], rhs_b[NMAX];
  double res[NOMEGA], err_a, err_b;
  int status[3], cb_code, code, k, itermax = 2000;
  double threshold = 1e-10;

  for (k = 0; k < NOMEGA; k++) z[k] = -2.0 + 4.0 * k / (NOMEGA - 1) + 0.1 * I;
  rhs_a[ca.site0] = 1.0;
  rhs_b[cb.site0] = 1.0;

  /* ---- 1. the whole solve in one call --------------------------------- */
  /* [green] */
  code = komega_bicg_green(ca.nsite, 1, NOMEGA, z, rhs_a, ga, itermax, threshold,
                           chain_matvec, chain_matvec_adj, chain_project, &ca,
                           res, status, &cb_code, NULL /* no MPI communicator */);
  if (code != 0) {
    fprintf(stderr, "komega_bicg_green stopped with the code %d after %d iterations\n",
            code, abs(status[0]));
    return 1;
  }
  /* [green-end] */
  err_a = max_error(&ca, z, ga);
  printf("1. komega_bicg_green : %4d iterations, max |G - G_direct| = %.1e\n",
         abs(status[0]), err_a);
  if (!(err_a < 1e-7)) return 1;

  /* ---- 2. two solves in turn ------------------------------------------- */
  {
    /* [objects] */
    komega_bicg_solver *sa = NULL, *sb = NULL;
    static double complex va2[NMAX], va12[NMAX], va4[NMAX], va14[NMAX];
    static double complex vb2[NMAX], vb12[NMAX], vb4[NMAX], vb14[NMAX];
    double complex ra, rb;
    int sta[3] = {0, 0, 0}, stb[3] = {0, 0, 0}, i;

    if (komega_bicg_solver_create(&sa, ca.nsite, 1, NOMEGA, ga, z, itermax, threshold, NULL) != 0 ||
        komega_bicg_solver_create(&sb, cb.nsite, 1, NOMEGA, gb, z, itermax, threshold, NULL) != 0) {
      fprintf(stderr, "komega_bicg_solver_create failed\n");
      komega_bicg_solver_destroy(&sa);
      komega_bicg_solver_destroy(&sb);
      return 1;
    }
    /* residual and shadow residual start from the right-hand side */
    for (i = 0; i < ca.nsite; i++) va2[i] = va4[i] = rhs_a[i];
    for (i = 0; i < cb.nsite; i++) vb2[i] = vb4[i] = rhs_b[i];

    while (sta[0] >= 0 || stb[0] >= 0) {
      if (sta[0] >= 0) {
        chain_project(&ca, ca.nsite, 1, va2, &ra);
        chain_matvec(&ca, ca.nsite, va2, va12);
        chain_matvec_adj(&ca, ca.nsite, va4, va14);
        komega_bicg_solver_step(sa, va12, va2, va14, va4, ga, &ra, sta);
      }
      if (stb[0] >= 0) {
        chain_project(&cb, cb.nsite, 1, vb2, &rb);
        chain_matvec(&cb, cb.nsite, vb2, vb12);
        chain_matvec_adj(&cb, cb.nsite, vb4, vb14);
        komega_bicg_solver_step(sb, vb12, vb2, vb14, vb4, gb, &rb, stb);
      }
    }
    komega_bicg_solver_destroy(&sa);
    komega_bicg_solver_destroy(&sb);
    /* [objects-end] */
    if (sta[1] != 0 || stb[1] != 0) {
      fprintf(stderr, "the solves stopped with the codes %d and %d\n", sta[1], stb[1]);
      return 1;
    }
    err_a = max_error(&ca, z, ga);
    err_b = max_error(&cb, z, gb);
    printf("2. two solver objects: %4d and %d iterations, max |G - G_direct| = %.1e, %.1e\n",
           abs(sta[0]), abs(stb[0]), err_a, err_b);
    if (!(err_a < 1e-7 && err_b < 1e-7)) return 1;
  }

  /* ---- 3. a product which reports an error ---------------------------- */
  /* [failure] */
  cb.nprod = 0;
  cb.fail_at = 5;
  code = komega_bicg_green(cb.nsite, 1, NOMEGA, z, rhs_b, gb, itermax, threshold,
                           chain_matvec, chain_matvec_adj, chain_project, &cb,
                           NULL, status, &cb_code, NULL);
  printf("3. failing product   : code %d (KOMEGA_SOLVER_CALLBACK_FAILED = %d), "
         "code of the product %d, after %d iterations\n",
         code, KOMEGA_SOLVER_CALLBACK_FAILED, cb_code, abs(status[0]));
  if (code != KOMEGA_SOLVER_CALLBACK_FAILED || cb_code != 3) return 1;

  /* nothing is left behind: the same call again, without the error */
  cb.fail_at = 0;
  code = komega_bicg_green(cb.nsite, 1, NOMEGA, z, rhs_b, gb, itermax, threshold,
                           chain_matvec, chain_matvec_adj, chain_project, &cb,
                           NULL, status, &cb_code, NULL);
  /* [failure-end] */
  err_b = max_error(&cb, z, gb);
  printf("   repeated          : code %d, %d iterations, max |G - G_direct| = %.1e\n",
         code, abs(status[0]), err_b);
  if (code != 0 || !(err_b < 1e-7)) return 1;

  printf("green_pair: OK\n");
  return 0;
}
