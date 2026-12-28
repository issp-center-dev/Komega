/*
 * ISSP Math Library - A library for solving linear systems in materials science
 * Copyright (C) 2016 Mitsuaki Kawamura
 *
 * Example of the shifted block BiCG solver (libkomega_block) together with
 * the Sakurai-Sugiura routines (libkomega_ss): degenerate eigenvalues inside
 * a circle.
 *
 * A ring of N sites has the eigenvalues E_k = -2 t cos(2 pi k / N), and those
 * of k and N - k are equal. With one right-hand side such a pair shows up as
 * a single pole. Here the 2 x 2 matrix
 *
 *     G_ab(z) = <i_a| (z - H)^{-1} |i_b>         (two sites i_0, i_1)
 *
 * is computed at the quadrature points with ONE block solve (two right-hand
 * sides), and komega_ss_eig with nl = 2 returns both copies of each
 * eigenvalue. The program compares them, and the sum of the weights of each
 * pair, with the analytic values. See the tutorial in the manual of the
 * Komega library.
 */
#include <complex.h>
#include <math.h>
#include <stdio.h>
#include "komega.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* [model] */
#define NSITE 120          /* number of sites = dimension of the vectors */
#define NRHS 2             /* number of right-hand sides = size of the blocks */
static const int site[NRHS] = {0, 7};   /* the sites i_0 and i_1 */

/* out = H v for a block of NRHS vectors, stored column by column:
 * v[i + NSITE * b] is the component i of the vector b.
 * H is Hermitian here, so the same function serves as H^dagger v. */
static void ring_matvec(const double complex *v, double complex *out) {
  int i, b;
  for (b = 0; b < NRHS; b++)
    for (i = 0; i < NSITE; i++)
      out[i + NSITE * b] = - v[(i + 1) % NSITE + NSITE * b]
                           - v[(i + NSITE - 1) % NSITE + NSITE * b];
}
/* [model-end] */

#define NQ 128             /* quadrature points on the circle */
#define NMOM 16            /* block moments: room for NRHS * NMOM poles */

/* Like fmax(), but a NaN is kept (fmax() and a comparison with ">" drop it,
 * and the check of the result would pass). */
static double max_or_nan(double a, double b) { return (b > a || b != b) ? b : a; }

int main(void) {
  static double complex v2[NSITE * NRHS], v4[NSITE * NRHS], v12[NSITE * NRHS],
      v14[NSITE * NRHS], r_l[NRHS * NRHS], g[NRHS * NRHS * NQ], z[NQ],
      eig[NRHS * NMOM], weight[NRHS * NRHS * NRHS * NMOM];
  double residual[NQ], resmax = 0.0, err_e = 0.0, err_w = 0.0;
  int i, a, b, k, npair = 0, nexact = 0;

  /* [points] */
  int nq = NQ, nl = NRHS, nmom = NMOM, neig, ss_status[2];
  double complex center = 0.4667;       /* the circle |z - 0.4667| < 0.2 */
  double radius = 0.2, tol = 1e-12;

  komega_ss_points(&nq, &center, &radius, z);
  /* [points-end] */

  /* [init] */
  int ndim = NSITE, nrhs = NRHS, nz = NQ, itermax = 1000, status[3];
  double threshold = 1e-12;             /* relative to the norm of B */

  for (i = 0; i < NSITE * NRHS; i++) v2[i] = 0.0;
  for (b = 0; b < NRHS; b++) v2[site[b] + NSITE * b] = 1.0;   /* B = (|i_0>, |i_1>) */
  for (i = 0; i < NSITE * NRHS; i++) v4[i] = v2[i];           /* shadow block = B */

  /* v2 and v4 are replaced by orthonormal bases V_1 and W_1 of their spans */
  komega_bbicg_init(&ndim, &nrhs, &nl, &nz, g, z, &itermax, &threshold, v2, v4,
                    status, NULL);
  if (status[1] != 0) {
    printf("komega_bbicg_init failed: status %d\n", status[1]);
    return 1;
  }
  /* [init-end] */

  /* [loop] */
  do {
    ring_matvec(v2, v12);               /* v12 = H V_k */
    ring_matvec(v4, v14);               /* v14 = H^dagger W_k */
    for (b = 0; b < NRHS; b++)          /* r_l(a,b) = <i_a| V_k(:,b) */
      for (a = 0; a < NRHS; a++) r_l[a + NRHS * b] = v2[site[a] + NSITE * b];
    komega_bbicg_update(v12, v2, v14, v4, g, r_l, status);
  } while (status[0] > 0);
  /* [loop-end] */

  /* [finish] */
  printf("1. G (2 x 2) at %d points on the circle: status %d, %d iterations",
         NQ, status[1], -status[0]);
  if (status[1] < 2) { /* 0 converged, 1 itermax; no residual after a failure */
    komega_bbicg_getresidual(residual);
    for (k = 0; k < NQ; k++) resmax = fmax(resmax, residual[k]);
    printf(", max relative residual %.1e", resmax);
  }
  printf("\n");
  komega_bbicg_finalize();
  if (status[1] != 0) return 1;
  /* [finish-end] */

  /* [eig] */
  /* g[a + nl*(b + nl*j)] of komega_ss_eig is the x[a + nl*(b + nrhs*k)] of
   * the block solver when nl = nrhs */
  komega_ss_eig(&nq, &nl, &center, &radius, g, &nmom, &tol, &neig, eig, weight, ss_status);
  printf("2. komega_ss_eig: status %d, %d eigenvalues inside, rank %d of %d\n",
         ss_status[0], neig, ss_status[1], nl * nmom);
  if (ss_status[0] != 0) return 1;
  /* [eig-end] */

  /* Analytic: E_k = -2 cos(2 pi k / N) for k and N - k (0 < k < N/2); the
   * weights of the two copies add up to the projector onto the pair,
   * (2 / N) cos(2 pi k (i_a - i_b) / N). */
  printf("\n#     E (copy 1)     E (copy 2)     E (exact)   sum of weights(0,1)   exact\n");
  for (k = 1; k < NSITE / 2; k++) {
    double e = -2.0 * cos(2.0 * M_PI * k / NSITE);
    if (cabs(e - center) >= radius) continue;
    nexact += 2;
    if (2 * npair + 1 < neig) {
      double complex *w1 = &weight[NRHS * NRHS * (2 * npair)];
      double complex *w2 = &weight[NRHS * NRHS * (2 * npair + 1)];
      for (a = 0; a < NRHS; a++)
        for (b = 0; b < NRHS; b++) {
          double exact = 2.0 / NSITE * cos(2.0 * M_PI * k * (site[a] - site[b]) / NSITE);
          err_w = max_or_nan(err_w, cabs(w1[a + NRHS * b] + w2[a + NRHS * b] - exact));
        }
      err_e = max_or_nan(err_e, cabs(eig[2 * npair] - e));
      err_e = max_or_nan(err_e, cabs(eig[2 * npair + 1] - e));
      printf("%14.10f %14.10f %14.10f %14.6e %14.6e\n", creal(eig[2 * npair]),
             creal(eig[2 * npair + 1]), e, creal(w1[NRHS] + w2[NRHS]),
             2.0 / NSITE * cos(2.0 * M_PI * k * (site[0] - site[1]) / NSITE));
    }
    npair++;
  }
  printf("max |E - E_exact| = %.2e, max |sum of weights - exact| = %.2e\n", err_e, err_w);

  if (!(neig == nexact && err_e < 1e-8 && err_w < 1e-8)) {
    printf("FAILED: %d eigenvalues found, %d expected, or they differ from the exact ones\n",
           neig, nexact);
    return 1;
  }
  printf("OK\n");
  return 0;
}
