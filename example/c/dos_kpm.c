/*
 * ISSP Math Library - A library for solving linear systems in materials science
 * Copyright (C) 2016 Mitsuaki Kawamura
 *
 * Example of the kernel polynomial method (komega_kpm_*): the local density
 * of states at the end site of a tight-binding chain,
 *
 *     rho(E) = <0| delta(E - H) |0>,
 *
 * and the Green's function <0| (z - H)^{-1} |0> away from the real axis.
 *
 * The program
 *
 *   1. computes the Chebyshev moments <0| T_n(H~) |0> with NMOM / 2 products
 *      H v (two moments from each vector),
 *   2. reconstructs rho(E) from them with the Jackson kernel,
 *   3. evaluates the Green's function at a complex z from the same moments,
 *
 * and compares the moments with those of the analytic eigenvalues, and
 * rho and G with the closed forms of the semi-infinite chain. See the
 * tutorial in the manual of the Komega library.
 */
#include <complex.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include "komega.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* [model] */
#define NSITE 2000         /* number of sites = dimension of the vectors */
#define HOPPING 1.0        /* H_{i,i+1} = H_{i+1,i} = -HOPPING */

/* out = H v */
static void chain_matvec(const double complex *v, double complex *out) {
  int i;
  for (i = 0; i < NSITE; i++) {
    out[i] = 0.0;
    if (i > 0) out[i] -= HOPPING * v[i - 1];
    if (i < NSITE - 1) out[i] -= HOPPING * v[i + 1];
  }
}
/* [model-end] */

/* [parameters] */
/* The number of moments sets the resolution, about pi (emax - emin) / (2 NMOM)
 * with the Jackson kernel. It can be changed on the command line of the
 * compiler (-DNMOM=50). */
#ifndef NMOM
#define NMOM 200
#endif
#define NE 13              /* energies at which rho is printed */
/* [parameters-end] */

/* Like fmax(), but a NaN is kept (fmax() and a comparison with ">" drop it,
 * and the check of the result would pass). */
static double max_or_nan(double a, double b) { return (b > a || b != b) ? b : a; }

int main(void) {
  /* [init] */
  /* All the eigenvalues of H must be in [emin, emax]: here |E| < 2 HOPPING. */
  int ndim = NSITE, nl = 1, nmom = NMOM, idouble = 1, status[3];
  double emin = -2.0 * HOPPING, emax = 2.0 * HOPPING, margin = 0.01;
  double complex *v2 = calloc(NSITE, sizeof(double complex));
  double complex *v12 = calloc(NSITE, sizeof(double complex));
  double complex mu[NMOM], v_l[1] = {0.0};
  long nprod = 0;

  /* v2 is the right-hand side |0>. komega_kpm_init divides it by a power of
   * two (the moments are still those of |0>); use it as it is returned.
   * The last argument is the MPI communicator (NULL: no MPI). */
  v2[0] = 1.0;
  komega_kpm_init(&ndim, &nl, &nmom, &emin, &emax, &margin, &idouble, v2, status, NULL);
  if (status[0] < 0) {
    printf("komega_kpm_init failed: status %d\n", status[1]);
    return 1;
  }
  /* [init-end] */

  /* [loop] */
  for (;;) {
    chain_matvec(v2, v12);             /* v12 = H v2 */
    nprod++;
    /* v_l = <l|v2> (of v2 as it is) would be computed here; with
     * idouble = 1 the bra is the right-hand side itself and v_l is not used. */
    komega_kpm_update(v12, v2, v_l, mu, status);
    if (status[0] < 0) break;          /* the end, or a failure */
  }
  komega_kpm_finalize();
  printf("1. %d moments from %ld products H v: status %d\n", status[2], nprod, status[1]);
  if (status[1] != 0) {
    printf("komega_kpm_update failed: status %d\n", status[1]);
    return 1;
  }
  /* [loop-end] */

  {
    /* exact moments from the eigenvalues E_k = -2 t cos(k pi / (N + 1)) and
     * the weights 2 sin^2(k pi / (N + 1)) / (N + 1) of the end site */
    double a = 0.5 * (emax - emin) * (1.0 + margin), b = 0.5 * (emax + emin);
    double err_mu = 0.0, err_dos = 0.0, err_g;
    int n, k, i, st, kernel, ne = NE, nz = 1;
    double kparam = 0.0, e[NE];
    double complex dos[NE], z[1], g[1], gex;

    for (n = 0; n < NMOM; n++) {
      double ex = 0.0;
      for (k = 1; k <= NSITE; k++) {
        double q = k * M_PI / (NSITE + 1.0), s = sin(q);
        ex += 2.0 * s * s / (NSITE + 1.0) * cos(n * acos((-2.0 * HOPPING * cos(q) - b) / a));
      }
      err_mu = max_or_nan(err_mu, cabs(mu[n] - ex));
    }
    printf("   max |mu - mu_exact| = %.2e\n", err_mu);

    /* [dos] */
    /* rho(E) at any energies, from the moments alone. kernel: 0 none,
     * 1 Jackson, 2 Lorentz (with the parameter kparam). */
    for (i = 0; i < NE; i++) e[i] = -1.5 + 0.25 * i;
    kernel = 1;
    komega_kpm_dos(&nl, &nmom, mu, &emin, &emax, &margin, &kernel, &kparam, &ne, e, dos, &st);
    /* [dos-end] */
    printf("2. komega_kpm_dos (Jackson kernel): status %d\n\n", st);
    if (st != 0) return 1;
    printf("#     E        rho(E)      semi-infinite chain\n");
    for (i = 0; i < NE; i++) {
      double ex = sqrt(4.0 * HOPPING * HOPPING - e[i] * e[i]) / (2.0 * M_PI * HOPPING * HOPPING);
      printf("  %6.2f   %10.6f   %10.6f\n", e[i], creal(dos[i]), ex);
      err_dos = max_or_nan(err_dos, fabs(creal(dos[i]) - ex));
    }
    printf("max |rho - rho_exact| = %.2e\n\n", err_dos);

    /* [green] */
    /* G(z) at a complex z; no kernel is needed away from the real axis */
    z[0] = 0.5 + 0.3 * I;
    kernel = 0;
    komega_kpm_green(&nl, &nmom, mu, &emin, &emax, &margin, &kernel, &kparam, &nz, z, g, &st);
    /* [green-end] */
    gex = (z[0] - csqrt(z[0] * z[0] - 4.0 * HOPPING * HOPPING)) / (2.0 * HOPPING * HOPPING);
    if (cabs(gex) > 1.0 / HOPPING) /* the root which decays for large |z| */
      gex = (z[0] + csqrt(z[0] * z[0] - 4.0 * HOPPING * HOPPING)) / (2.0 * HOPPING * HOPPING);
    err_g = cabs(g[0] - gex);
    printf("3. komega_kpm_green: status %d\n", st);
    printf("   G(%.1f%+.1fi) = %.10f %+.10fi, |G - G_exact| = %.2e\n",
           creal(z[0]), cimag(z[0]), creal(g[0]), cimag(g[0]), err_g);
    if (st != 0) return 1;

    free(v2);
    free(v12);
#if NMOM == 200
    if (!(err_mu < 1e-10 && err_dos < 5e-4 && err_g < 1e-10)) {
      printf("FAILED: the results differ from the exact ones\n");
      return 1;
    }
    printf("OK\n");
#endif
  }
  return 0;
}
