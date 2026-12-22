/*
 * ISSP Math Library - A library for solving linear systems in materials science
 * Copyright (C) 2016 Mitsuaki Kawamura
 *
 * Example of komega_wrap.h, the C convenience layer for the shifted BiCG
 * solver: local Green's function of a tight-binding chain with an absorbing
 * end,
 *
 *     G(omega) = <i0| (omega + i eta - H)^{-1} |i0>,
 *
 * for many frequencies at once.  The program
 *
 *   1. starts the calculation with a small number of iterations,
 *   2. resumes it from the saved state until it is converged,
 *   3. computes G on another frequency mesh without any further product H v,
 *
 * and compares the results with a direct solution of the tridiagonal system.
 * See the tutorial in the manual of the Komega library.
 */
#include <complex.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include "komega_wrap.h"

/* [model] */
#define NSITE 100          /* number of sites = dimension of the vectors */
#define SITE0 (NSITE / 2)  /* the site i0 of the Green's function */

typedef struct {
  double hopping;          /* H_{i,i+1} = H_{i+1,i} = -hopping */
  double gamma;            /* H_{N-1,N-1} = -i gamma: absorbing end, H is not Hermitian */
  long nprod;              /* number of products H v done so far */
} chain_t;
/* [model-end] */

/* [callbacks] */
/* out = H v */
static void chain_matvec(const double complex *v, double complex *out, void *ctx) {
  chain_t *c = (chain_t *)ctx;
  int i;
  for (i = 0; i < NSITE; i++) {
    out[i] = 0.0;
    if (i > 0) out[i] -= c->hopping * v[i - 1];
    if (i < NSITE - 1) out[i] -= c->hopping * v[i + 1];
  }
  out[NSITE - 1] -= I * c->gamma * v[NSITE - 1];
  c->nprod++;
}

/* out = H^dagger v: the sign of the absorbing term changes */
static void chain_matvec_dagger(const double complex *v, double complex *out, void *ctx) {
  chain_t *c = (chain_t *)ctx;
  int i;
  for (i = 0; i < NSITE; i++) {
    out[i] = 0.0;
    if (i > 0) out[i] -= c->hopping * v[i - 1];
    if (i < NSITE - 1) out[i] -= c->hopping * v[i + 1];
  }
  out[NSITE - 1] += I * c->gamma * v[NSITE - 1];
}

/* r_l[0] = <i0|v>: only this component of the solutions is wanted (nl = 1) */
static void chain_project(const double complex *v, double complex *r_l, void *ctx) {
  (void)ctx;
  r_l[0] = v[SITE0];
}
/* [callbacks-end] */

/* <i0|(z - H)^{-1}|i0> by Gaussian elimination of the tridiagonal matrix */
static double complex direct(const chain_t *c, double complex z) {
  static double complex diag[NSITE], rhs[NSITE];
  double complex x = 0.0;
  int i;
  for (i = 0; i < NSITE; i++) {
    diag[i] = z;
    rhs[i] = (i == SITE0) ? 1.0 : 0.0;
  }
  diag[NSITE - 1] += I * c->gamma;
  /* off-diagonal elements of (z - H) are +hopping */
  for (i = 1; i < NSITE; i++) {
    double complex f = c->hopping / diag[i - 1];
    diag[i] -= f * c->hopping;
    rhs[i] -= f * rhs[i - 1];
  }
  for (i = NSITE - 1; i >= SITE0; i--) {
    x = (rhs[i] - (i < NSITE - 1 ? c->hopping * x : 0.0)) / diag[i];
  }
  return x;
}

static double max_error(const chain_t *c, const double complex *z,
                        const double complex *g, int nz) {
  double err = 0.0;
  int k;
  for (k = 0; k < nz; k++) {
    double d = cabs(g[k] - direct(c, z[k]));
    if (!isfinite(d)) return INFINITY;   /* fmax() would drop a NaN */
    err = fmax(err, d);
  }
  return err;
}

/* nz frequencies omega_k + i eta, equally spaced in [omega_min, omega_max] */
static void mesh(double complex *z, int nz, double omega_min, double omega_max,
                 double eta) {
  int k;
  for (k = 0; k < nz; k++)
    z[k] = omega_min + (omega_max - omega_min) * k / (nz - 1) + I * eta;
}

#define NZ 11
#define NZ_FINE 41

int main(void) {
  chain_t chain = {1.0, 0.5, 0};
  double complex rhs[NSITE], z[NZ], g[NZ], z_fine[NZ_FINE], g_fine[NZ_FINE];
  double residual[NZ], err, err_fine;
  int i, k, code, iter;

  /* [setup] */
  komega_bicg_problem p = {0};
  komega_bicg_state state = {0};        /* restart data */

  mesh(z, NZ, -2.5, 2.5, 0.1);
  for (i = 0; i < NSITE; i++) rhs[i] = 0.0;
  rhs[SITE0] = 1.0;                     /* |i0> */

  p.ndim = NSITE;
  p.nl = 1;                             /* one projected component: <i0|x> */
  p.nz = NZ;
  p.z = z;
  p.threshold = 1e-10;
  p.matvec = chain_matvec;
  p.matvec_dagger = chain_matvec_dagger;
  p.project = chain_project;
  p.ctx = &chain;
  /* [setup-end] */

  /* [solve] */
  p.itermax = 20;                       /* deliberately too few */
  code = komega_bicg_solve(&p, rhs, g, &state, residual, &iter);
  printf("1. first run : %s (%d iterations, %ld products H v)\n",
         komega_status_message(code), iter, chain.nprod);
  if (code != KOMEGA_ITERMAX) return 1;
  /* [solve-end] */

  /* [resume] */
  p.itermax = 1000;                     /* additional iterations */
  code = komega_bicg_solve(&p, NULL, g, &state, residual, &iter);
  printf("2. resumed   : %s (%d iterations in total, %ld products H v)\n",
         komega_status_message(code), iter, chain.nprod);
  if (code != KOMEGA_CONVERGED) return 1;
  /* [resume-end] */

  printf("\n#    omega       Re G          Im G       residual\n");
  for (k = 0; k < NZ; k++)
    printf("%10.4f %13.6e %13.6e %9.1e\n", creal(z[k]), creal(g[k]), cimag(g[k]),
           residual[k]);
  err = max_error(&chain, z, g, NZ);
  printf("max |G - G_direct| = %.2e\n\n", err);

  /* [recalc] */
  mesh(z_fine, NZ_FINE, -2.5, 2.5, 0.1);
  p.nz = NZ_FINE;
  p.z = z_fine;
  chain.nprod = 0;
  code = komega_bicg_recalc(&p, &state, g_fine, NULL);
  printf("3. recalc on %d frequencies: %s (%ld products H v)\n", NZ_FINE,
         komega_status_message(code), chain.nprod);
  /* [recalc-end] */
  if (code != KOMEGA_CONVERGED) return 1;
  err_fine = max_error(&chain, z_fine, g_fine, NZ_FINE);
  printf("max |G - G_direct| = %.2e\n", err_fine);

  komega_bicg_state_free(&state);

  if (!(err < 1e-8 && err_fine < 1e-8)) {
    printf("FAILED: the results differ from the direct solution\n");
    return 1;
  }
  printf("OK\n");
  return 0;
}
