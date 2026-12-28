/*
 * ISSP Math Library - A library for solving linear systems in materials science
 * Copyright (C) 2016 Mitsuaki Kawamura
 *
 * Example of the Krylov-subspace time evolution (libkomega_expm): a particle
 * on a tight-binding chain, which starts at one site.
 *
 *   1. Real time: |psi(t + dt)> = exp(-i H dt) |psi(t)>, step by step, with
 *      the probability at the starting site and the width of the wave packet
 *      at each time.
 *   2. Imaginary time: exp(-tau H) |psi(0)>, normalized, whose energy goes
 *      down towards that of the ground state.
 *
 * Both are compared with the analytic eigenvalues and eigenvectors of the
 * chain. See the tutorial in the manual of the Komega library.
 */
#include <complex.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include "komega_expm_wrap.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* [model] */
#define NSITE 200          /* number of sites = dimension of the vectors */
#define SITE0 100          /* the particle starts here */

typedef struct {
  double hopping;          /* H_{i,i+1} = H_{i+1,i} = -hopping; H is Hermitian */
  long nprod;              /* number of products H v done so far */
} chain_t;

/* out = H v */
static void chain_matvec(const double complex *v, double complex *out, void *ctx) {
  chain_t *c = (chain_t *)ctx;
  int i;
  for (i = 0; i < NSITE; i++) {
    out[i] = 0.0;
    if (i > 0) out[i] -= c->hopping * v[i - 1];
    if (i < NSITE - 1) out[i] -= c->hopping * v[i + 1];
  }
  c->nprod++;
}
/* [model-end] */

/* [params] */
/* All of them can be changed on the command line of the compiler
 * (e.g. -DMMAX=6) to see their effect on the number of products. */
#ifndef MMAX
#define MMAX 30            /* largest dimension of the Krylov subspace */
#endif
#ifndef TOL
#define TOL 1e-10          /* tolerance of one call (relative error estimate) */
#endif
#ifndef DT
#define DT 2.0             /* time step between two outputs */
#endif
#ifndef NSTEP
#define NSTEP 10           /* number of time steps */
#endif
/* [params-end] */

/* out = exp(coef H) |SITE0>, from the eigenvalues E_k = -2 hopping cos(q_k)
 * and the eigenvectors sqrt(2/(N+1)) sin(q_k (i+1)), q_k = k pi / (N+1) */
static void chain_exact(double hopping, double complex coef, double complex *out) {
  int i, k;
  for (i = 0; i < NSITE; i++) out[i] = 0.0;
  for (k = 1; k <= NSITE; k++) {
    double q = k * M_PI / (NSITE + 1);
    double complex a = cexp(coef * (-2.0 * hopping * cos(q))) * sin(q * (SITE0 + 1)) *
                       2.0 / (NSITE + 1);
    for (i = 0; i < NSITE; i++) out[i] += a * sin(q * (i + 1));
  }
}

/* Like fmax(), but a NaN is kept (fmax() and a comparison with ">" drop it,
 * and the check of the result would pass). */
static double max_or_nan(double a, double b) { return (b > a || b != b) ? b : a; }

static double max_diff(const double complex *x, const double complex *y) {
  double d = 0.0;
  int i;
  for (i = 0; i < NSITE; i++) d = max_or_nan(d, cabs(x[i] - y[i]));
  return d;
}

int main(void) {
  chain_t chain = {1.0, 0};
  double complex psi[NSITE], ref[NSITE], hpsi[NSITE];
  double err_t = 0.0, err_norm = 0.0, err_tau, energy, energy_ref, nrm2, tau;
  int i, n, code, ok;

  /* [setup] */
  komega_expm_problem p = {0};
  komega_expm_result res;
  p.ndim = NSITE;
  p.mmax = MMAX;           /* memory: mmax + 2 vectors besides psi */
  p.itermax = 10000;       /* products H v allowed in one call */
  p.tol = TOL;
  p.matvec = chain_matvec;
  p.ctx = &chain;
  /* [setup-end] */

  /* [realtime] */
  for (i = 0; i < NSITE; i++) psi[i] = 0.0;
  psi[SITE0] = 1.0;

  printf("1. Real time, dt = %g, mmax = %d, tol = %.0e\n\n", DT, MMAX, TOL);
  printf("#  t    products sub-steps  P(site0)      P (exact)      width      |psi|^2 - 1\n");
  for (n = 1; n <= NSTEP; n++) {
    double p0, width = 0.0;
    code = komega_expm_apply(&p, -I * DT, psi, &res);   /* psi <- exp(-i H dt) psi */
    if (code != KOMEGA_EXPM_FINISHED) {
      printf("komega_expm_apply: %s (%.3g of the step done)\n",
             komega_expm_status_message(code), res.done);
      return 1;
    }
    nrm2 = 0.0;
    for (i = 0; i < NSITE; i++) {
      double w = creal(psi[i] * conj(psi[i]));
      nrm2 += w;
      width += w * (i - SITE0) * (double)(i - SITE0);
    }
    p0 = creal(psi[SITE0] * conj(psi[SITE0]));
    /* comparison with the exact wave function, and output */
    chain_exact(chain.hopping, -I * DT * n, ref);
    err_t = max_or_nan(err_t, max_diff(psi, ref));
    err_norm = max_or_nan(err_norm, fabs(nrm2 - 1.0));
    printf("%5.1f %7d %7d   %.10f  %.10f  %9.5f  %9.1e\n", DT * n, res.nprod, res.nstep,
           p0, creal(ref[SITE0] * conj(ref[SITE0])), sqrt(width), nrm2 - 1.0);
  }
  /* [realtime-end] */
  printf("%ld products H v in all; max |psi - psi_exact| = %.2e\n\n", chain.nprod, err_t);

  /* [imagtime] */
  for (i = 0; i < NSITE; i++) psi[i] = 0.0;
  psi[SITE0] = 1.0;
  tau = 20.0;
  chain.nprod = 0;
  code = komega_expm_apply(&p, -tau, psi, &res);        /* psi <- exp(-tau H) psi */
  if (code != KOMEGA_EXPM_FINISHED) {
    printf("komega_expm_apply: %s\n", komega_expm_status_message(code));
    return 1;
  }
  /* energy <psi|H|psi> / <psi|psi> */
  chain_matvec(psi, hpsi, &chain);
  energy = 0.0;
  nrm2 = 0.0;
  for (i = 0; i < NSITE; i++) {
    energy += creal(conj(psi[i]) * hpsi[i]);
    nrm2 += creal(conj(psi[i]) * psi[i]);
  }
  energy /= nrm2;
  /* [imagtime-end] */
  chain_exact(chain.hopping, -tau, ref);
  err_tau = max_diff(psi, ref) / sqrt(nrm2);
  chain_matvec(ref, hpsi, &chain);
  energy_ref = 0.0;
  nrm2 = 0.0;
  for (i = 0; i < NSITE; i++) {
    energy_ref += creal(conj(ref[i]) * hpsi[i]);
    nrm2 += creal(conj(ref[i]) * ref[i]);
  }
  energy_ref /= nrm2;
  printf("2. Imaginary time, tau = %g: %d products, %d sub-steps\n", tau, res.nprod,
         res.nstep);
  printf("   energy %.10f (exact %.10f; ground state %.10f)\n", energy, energy_ref,
         -2.0 * chain.hopping * cos(M_PI / (NSITE + 1)));
  printf("   max |psi - psi_exact| / |psi| = %.2e\n", err_tau);

  ok = err_t < 1e-8 && err_norm < 1e-12 && err_tau < 1e-8 && fabs(energy - energy_ref) < 1e-8;
  printf("%s\n", ok ? "OK" : "FAILED: the results differ from the exact ones");
  return ok ? 0 : 1;
}
