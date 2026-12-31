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
 * It works with the header of any release. With a release before 3.0.0:
 *   - the library does not detect NaN/Inf (no status code 5): the loop below
 *     tests r_l itself;
 *   - status[2] is always the seed shift (see the comment at the failure);
 *   - komega.h has no extern "C" guard and says "double complex": it can
 *     not be included from C++ (keep this file C; see c-interface.md).
 * (The headers of 2.0.0 and 3.0.0 declare the *_finalize() routines without
 * "(void)", which some warning options report; harmless.)
 *
 * Public domain (CC0). Parts to replace are marked "HOST:".
 *
 * Build:
 *   cc -O2 -I$KOMEGA/include -I. -c komega_green_lowlevel.c
 *       (komega_host_checks.h is beside this file)
 *   gfortran -fopenmp -o komega_green_lowlevel komega_green_lowlevel.o \
 *       -L$KOMEGA/lib -lkomega -lblas -lm -Wl,-rpath,$KOMEGA/lib
 */
#include <complex.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include "komega.h"
#include "komega_host_checks.h" /* probe of the operator, dense reference; no Komega inside */

/* ---------------------------------------------------------------- HOST: --
 * out = H v, the unshifted product; out is OVERWRITTEN. If the host routine
 * accumulates (out += H v), clear out first:
 *     memset(out, 0, (size_t)n * sizeof *out);  host_routine(..., v, out);
 * "ctx" carries the host's data (no globals needed); the signature is the
 * one of komega_host_checks.h and of komega_wrap.h. */
#define NSITE 4
typedef struct {
  double hopping; /* H_{i,i+1} = H_{i+1,i} = -hopping (open chain) */
} host_t;
static void host_matvec(const double _Complex *v, double _Complex *out, void *ctx) {
  const host_t *h = (const host_t *)ctx;
  int i;
  for (i = 0; i < NSITE; i++) {
    out[i] = 0.0;
    if (i > 0) out[i] -= h->hopping * v[i - 1];
    if (i < NSITE - 1) out[i] -= h->hopping * v[i + 1];
  }
}
/* out = H^dagger v: the same product only because this H is Hermitian */
#define host_matvec_dagger host_matvec
/* r_l[i] = <l_i|v>; here l_0 = unit vector of site 0 */
static void host_project(const double _Complex *v, double _Complex *r_l, void *ctx) {
  (void)ctx;
  r_l[0] = v[0];
}
/* ------------------------------------------------------------ end HOST -- */

/* Closed form of the demonstration model (delete with it). */
static double _Complex chain_exact_g00(double _Complex z, double hopping) {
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
  double threshold = 1e-12, res[NZ], err = 0.0, err_direct = 0.0;
  double adjoint_err, hermitian_err, symmetric_err, scale;
  double _Complex z[NZ], x[NL * NZ], r_l[NL], g_direct[NL];
  double _Complex v2[NSITE], v4[NSITE], v12[NSITE], v14[NSITE], rhs[NSITE];
  host_t host = {1.0};
  int nonfinite = 0;

  /* Test the operator before solving: is host_matvec_dagger the adjoint? */
  if (komega_host_probe(NSITE, host_matvec, host_matvec_dagger, &host, &adjoint_err,
                        &hermitian_err, &symmetric_err, &scale) != 0) return 1;
  if (!(adjoint_err <= 1e-10 * scale)) {
    fprintf(stderr, "FAILED: host_matvec_dagger is not the adjoint (%.1e)\n", adjoint_err);
    return 1;
  }

  for (k = 0; k < NZ; k++) z[k] = (-2.0 + 0.5 * k) + 0.25 * I;

  /* v2 = right-hand side; v4 = shadow vector (a copy of v2 is the usual choice). */
  for (k = 0; k < NSITE; k++) rhs[k] = 0.0;
  rhs[0] = 1.0;
  for (k = 0; k < NSITE; k++) v2[k] = v4[k] = rhs[k];

  /* The last argument is the communicator (Fortran handle) or NULL.
   * itermax > 0 also makes the library keep the data for a restart. */
  komega_bicg_init(&ndim, &nl, &nz, x, z, &itermax, &threshold, NULL);

  for (;;) {
    /* Order inside one iteration: projection of the CURRENT v2, the two
     * products, then the update. */
    host_project(v2, r_l, &host);           /* r_l[i] = <l_i|v2>  */
    /* Releases before 3.0.0 do not detect NaN/Inf and would run to itermax.
     * (With MPI, r_l is the reduced value: all processes decide alike.) */
    for (k = 0; k < NL; k++) /* every projected component */
      if (!isfinite(creal(r_l[k])) || !isfinite(cimag(r_l[k]))) nonfinite = 1;
    if (nonfinite) break;
    host_matvec(v2, v12, &host);            /* v12 = H v2         */
    host_matvec_dagger(v4, v14, &host);     /* v14 = H^dagger v4  */
    komega_bicg_update(v12, v2, v14, v4, x, r_l, status);
    /* status[0] < 0: stop. Its absolute value is the number of iterations. */
    if (status[0] < 0) break;
  }

  printf("# stopped after %d iterations, status[1] = %d, status[2] = %d\n",
         abs(status[0]), status[1], status[2]);
  if (status[1] != 0 || nonfinite) {
    /* 1 itermax, 2 alpha diverged, 3 pi_seed zero, 4 residual orthogonal to
     * the shadow residual, 5 NaN/Inf (3.0.0 and later only).
     * status[2], 1-based: before 3.0.0 always the seed shift; since 3.0.0
     * the seed shift, except when one particular shift caused the stop:
     * then it is that shift. */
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
    fprintf(stderr, "FAILED: status[1] = %d%s\n", status[1],
            nonfinite ? " (NaN/Inf in the projection)" : "");
    return 1;
  }
  /* The residuals are meaningful after a converged stop only; ask for them
   * before finalize. */
  komega_bicg_getresidual(res);
  komega_bicg_finalize();

  for (k = 0; k < NZ; k++) {
    double e = cabs(x[k] - chain_exact_g00(z[k], host.hopping)), ed;
    /* Reference without Komega: dense solve built from the product (small
     * dimensions only; HOST: make it optional or drop it after validation). */
    if (komega_host_direct(NSITE, z[k], host_matvec, host_project, &host, rhs, g_direct) != 0)
      return 1;
    ed = cabs(x[k] - g_direct[0]);
    if (ed > err_direct) err_direct = ed;
    if (e > err) err = e;
    if (!(e <= 1e-8) || !(ed <= 1e-8)) ok = 0;
    printf("%8.4f %8.4f %18.12f %18.12f %9.1e %9.1e\n", creal(z[k]), cimag(z[k]),
           creal(x[k]), cimag(x[k]), res[k], e);
  }
  printf("max |G - G_direct| = %.2e, max |G - G_exact| = %.2e\n", err_direct, err);
  if (!ok) { printf("FAILED\n"); return 1; }
  printf("OK\n");
  return 0;
}
