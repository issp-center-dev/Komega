/*
 * Template: the same calculation as komega_green.c with the low-level
 * routines of komega.h only (the "reverse communication" loop written out).
 * Use this one when
 *   - the installed Komega has no komega_wrap.h (releases before 3.0.0), or
 *   - another solver than the shifted BiCG is wanted (komega_cocg_*,
 *     komega_cg_c_*, komega_cg_r_* have the same loop; see
 *     references/c-interface.md for what changes), or
 *   - status[2] and komega_bicg_getdiag() are needed after a failure
 *     (komega_bicg_solve() of komega_wrap.h returns the code only).
 *
 * Public domain (CC0). Parts to replace are marked "HOST:".
 *
 * Build:
 *   cc -O2 -I$KOMEGA/include -c komega_green_lowlevel.c
 *   gfortran -fopenmp -o komega_green_lowlevel komega_green_lowlevel.o \
 *       -L$KOMEGA/lib -lkomega -lblas -lm
 */
#include <complex.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include "komega.h"

/* ---------------------------------------------------------------- HOST: -- */
#define NSITE 4
static const double hopping = 1.0;
/* out = H v: open chain, H_{i,i+1} = H_{i+1,i} = -hopping */
static void host_matvec(const double _Complex *v, double _Complex *out) {
  int i;
  for (i = 0; i < NSITE; i++) {
    out[i] = 0.0;
    if (i > 0) out[i] -= hopping * v[i - 1];
    if (i < NSITE - 1) out[i] -= hopping * v[i + 1];
  }
}
/* out = H^dagger v: the same product only because this H is Hermitian */
#define host_matvec_dagger host_matvec
/* ------------------------------------------------------------ end HOST -- */

/* Closed form of the demonstration model (delete with it). */
static double _Complex chain_exact_g00(double _Complex z) {
  const double pi = 3.14159265358979323846;
  double _Complex g = 0.0;
  int k;
  for (k = 1; k <= NSITE; k++) {
    double th = k * pi / (NSITE + 1), s = sin(th);
    g += 2.0 / (NSITE + 1) * s * s / (z + 2.0 * hopping * cos(th));
  }
  return g;
}

int main(void) {
  enum { NZ = 9, NL = 1 };
  /* All scalar arguments of the library are passed by address. */
  int ndim = NSITE, nl = NL, nz = NZ, itermax = 1000, status[3] = {0, 0, 0}, k, ok = 1;
  double threshold = 1e-12, res[NZ], err = 0.0;
  double _Complex z[NZ], x[NL * NZ], r_l[NL];
  double _Complex v2[NSITE], v4[NSITE], v12[NSITE], v14[NSITE];

  for (k = 0; k < NZ; k++) z[k] = (-2.0 + 0.5 * k) + 0.25 * I;

  /* v2 = right-hand side; v4 = shadow vector (a copy of v2 is the usual choice). */
  for (k = 0; k < NSITE; k++) v2[k] = v4[k] = 0.0;
  v2[0] = v4[0] = 1.0;

  /* The last argument is the communicator (Fortran handle) or NULL.
   * itermax > 0 also makes the library keep the data for a restart. */
  komega_bicg_init(&ndim, &nl, &nz, x, z, &itermax, &threshold, NULL);

  for (;;) {
    /* Order inside one iteration: projection of the CURRENT v2, the two
     * products, then the update. */
    r_l[0] = v2[0];                  /* r_l[i] = <l_i|v2> */
    host_matvec(v2, v12);            /* v12 = H v2          */
    host_matvec_dagger(v4, v14);     /* v14 = H^dagger v4   */
    komega_bicg_update(v12, v2, v14, v4, x, r_l, status);
    /* status[0] < 0: stop. Its absolute value is the number of iterations. */
    if (status[0] < 0) break;
  }
  komega_bicg_getresidual(res); /* before finalize */

  printf("# stopped after %d iterations, status[1] = %d, status[2] = %d\n",
         abs(status[0]), status[1], status[2]);
  if (status[1] != 0) {
    /* 1 itermax, 2 alpha diverged, 3 pi_seed zero, 4 residual orthogonal to
     * the shadow residual, 5 NaN/Inf (3.0.0). status[2] is the seed shift,
     * except when one particular shift caused the stop: then it is that
     * shift (1-based). */
#ifdef KOMEGA_BICG_DIAG_VALUE_COUNT /* Komega >= 3.0.0 */
    {
      int stage, it, seed;
      double _Complex val[KOMEGA_BICG_DIAG_VALUE_COUNT];
      komega_bicg_getdiag(&stage, &it, &seed, val);
      fprintf(stderr, "diagnosis: stage %d, iteration %d, seed %d, rho = (%g,%g), "
              "alpha = (%g,%g)\n", stage, it, seed, creal(val[1]), cimag(val[1]),
              creal(val[7]), cimag(val[7]));
    }
#endif
    komega_bicg_finalize(); /* on every path */
    fprintf(stderr, "FAILED: status[1] = %d\n", status[1]);
    return 1;
  }
  komega_bicg_finalize();

  for (k = 0; k < NZ; k++) {
    double e = cabs(x[k] - chain_exact_g00(z[k]));
    if (e > err) err = e;
    if (!(e <= 1e-8)) ok = 0;
    printf("%8.4f %8.4f %18.12f %18.12f %9.1e %9.1e\n", creal(z[k]), cimag(z[k]),
           creal(x[k]), cimag(x[k]), res[k], e);
  }
  printf("max |G - G_exact| = %.2e\n", err);
  if (!ok) { printf("FAILED\n"); return 1; }
  printf("OK\n");
  return 0;
}
