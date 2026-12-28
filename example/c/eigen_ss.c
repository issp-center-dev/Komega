/*
 * ISSP Math Library - A library for solving linear systems in materials science
 * Copyright (C) 2016 Mitsuaki Kawamura
 *
 * Example of the Sakurai-Sugiura routines (libkomega_ss): the eigenvalues of
 * a tight-binding chain inside a circle on the complex plane, and the weight
 * of the corresponding eigenvectors at one site,
 *
 *     G(z) = <i0| (z - H)^{-1} |i0> = sum_k |<i0|phi_k>|^2 / (z - E_k).
 *
 * The program
 *
 *   1. puts quadrature points on the circle,
 *   2. computes G at all of them with one run of the shifted BiCG solver,
 *   3. extracts the poles E_k inside the circle and their weights,
 *
 * and compares them with the analytic eigenvalues and eigenvectors of the
 * chain. See the tutorial in the manual of the Komega library.
 */
#include <complex.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include "komega_wrap.h"

/* [model] */
#define NSITE 100          /* number of sites = dimension of the vectors */
#define SITE0 30           /* the site i0 */

typedef struct {
  double hopping;          /* H_{i,i+1} = H_{i+1,i} = -hopping; H is Hermitian */
  long nprod;              /* number of products H v done so far */
} chain_t;

/* out = H v. H is Hermitian, so the same function serves as H^dagger v. */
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

/* r_l[0] = <i0|v>: only this component of the solutions is wanted (nl = 1) */
static void chain_project(const double complex *v, double complex *r_l, void *ctx) {
  (void)ctx;
  r_l[0] = v[SITE0];
}
/* [model-end] */

/* [circle] */
/* Both can be changed on the command line of the compiler (-DNQ=32 -DNMOM=12)
 * to see what happens when they are too small. */
#ifndef NQ
#define NQ 96              /* quadrature points on the circle */
#endif
#ifndef NMOM
#define NMOM 24            /* moments: room for NMOM poles (2 NMOM <= NQ) */
#endif
/* [circle-end] */

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* Like fmax(), but a NaN is kept (fmax() and a comparison with ">" drop it,
 * and the check of the result would pass). */
static double max_or_nan(double a, double b) { return (b > a || b != b) ? b : a; }

int main(void) {
  chain_t chain = {1.0, 0};
  double complex rhs[NSITE], z[NQ], g[NQ], eig[NMOM], weight[NMOM];
  double residual[NQ], err_e = 0.0, err_w = 0.0;
  int i, k, code, iter, nexact = 0;

  /* [points] */
  int nq = NQ, nl = 1, nmom = NMOM, neig, status[2];
  double complex center = 0.5;          /* the circle |z - 0.5| < 0.2 */
  double radius = 0.2, tol = 1e-12;

  komega_ss_points(&nq, &center, &radius, z);
  /* [points-end] */

  /* [solve] */
  komega_bicg_problem p = {0};

  for (i = 0; i < NSITE; i++) rhs[i] = 0.0;
  rhs[SITE0] = 1.0;                     /* |i0> */

  p.ndim = NSITE;
  p.nl = 1;                             /* one projected component: <i0|x> */
  p.nz = NQ;                            /* the shifts are the quadrature points */
  p.z = z;
  p.itermax = 1000;
  p.threshold = 1e-12;                  /* the poles are as accurate as G is */
  p.matvec = chain_matvec;
  p.matvec_dagger = chain_matvec;       /* Hermitian */
  p.project = chain_project;
  p.ctx = &chain;

  code = komega_bicg_solve(&p, rhs, g, NULL, residual, &iter);
  printf("1. G at %d points on the circle: %s (%d iterations, %ld products H v)\n",
         NQ, komega_status_message(code), iter, chain.nprod);
  if (code != KOMEGA_CONVERGED) return 1;
  /* [solve-end] */

  /* [eig] */
  komega_ss_eig(&nq, &nl, &center, &radius, g, &nmom, &tol, &neig, eig, weight, status);
  printf("2. komega_ss_eig: status %d, %d eigenvalues inside, rank %d of %d\n",
         status[0], neig, status[1], nl * nmom);
  if (status[0] != 0) return 1;
  if (status[1] == nl * nmom)
    printf("   the rank is not below its maximum: increase NMOM (and NQ)\n");
  /* [eig-end] */

  /* Analytic: E_k = -2 t cos(k pi / (N + 1)),
   *           <i0|phi_k> = sqrt(2 / (N + 1)) sin(k pi (i0 + 1) / (N + 1)) */
  printf("\n#        E            E (exact)       weight       weight (exact)\n");
  for (k = 1; k <= NSITE; k++) {
    double e = -2.0 * chain.hopping * cos(k * M_PI / (NSITE + 1));
    double w = 2.0 / (NSITE + 1) * pow(sin(k * M_PI * (SITE0 + 1) / (NSITE + 1)), 2);
    if (cabs(e - center) >= radius) continue;
    if (nexact < neig) {
      printf("%14.10f %14.10f %14.6e %14.6e\n", creal(eig[nexact]), e,
             creal(weight[nexact]), w);
      err_e = max_or_nan(err_e, cabs(eig[nexact] - e));
      err_w = max_or_nan(err_w, cabs(weight[nexact] - w));
    }
    nexact++;
  }
  printf("max |E - E_exact| = %.2e, max |weight - weight_exact| = %.2e\n", err_e, err_w);

  if (!(neig == nexact && err_e < 1e-8 && err_w < 1e-8)) {
    printf("FAILED: %d eigenvalues found, %d expected, or they differ from the exact ones\n",
           neig, nexact);
    return 1;
  }
  printf("OK\n");
  return 0;
}
