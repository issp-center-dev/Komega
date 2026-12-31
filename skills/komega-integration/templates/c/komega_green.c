/*
 * Template: Green's function G_ij(z) = <l_i| (z - H)^{-1} |rhs> at many
 * complex z with the shifted BiCG solver of Komega (komega_wrap.h, Komega
 * >= 3.0.0), driven by a matrix-vector product the host code already has.
 *
 * This file is in the public domain (CC0): copy it into the host project and
 * edit it. It is a complete program so that it can be compiled and run as it
 * is; the parts to replace are marked "HOST:".
 *
 * As distributed it computes G_00(z) of an open tight-binding chain
 * (H_{i,i+1} = H_{i+1,i} = -t) and compares it with (a) a dense direct
 * solution built from the same matrix-vector product and (b) the closed form
 * of the chain, which does not use the product at all.
 *
 * Build (see templates/build/ for Makefile and CMake versions):
 *   cc -O2 -I$KOMEGA/include -I. -c komega_green.c     (komega_host_checks.h is beside this file)
 *   gfortran -fopenmp -o komega_green komega_green.o -L$KOMEGA/lib -lkomega -lblas -lm \
 *       -Wl,-rpath,$KOMEGA/lib          (or set LD_LIBRARY_PATH to run)
 * Run:  ./komega_green [nsite]        exit status 0 = all checks passed
 */
#include <complex.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include "komega_wrap.h" /* includes komega.h */
#include "komega_host_checks.h" /* probe of the operator, dense reference */

/* ---------------------------------------------------------------- HOST: --
 * The operator of the host code. Komega needs
 *   matvec        : out = H v        (the unshifted product, not (z - H) v)
 *   matvec_dagger : out = H^dagger v (conjugate transpose)
 * with v and out of the dimension ndim, 0-based, not overlapping. "out" must
 * be OVERWRITTEN: if the host routine accumulates (out += H v), the callback
 * is a small adapter,
 *     memset(out, 0, (size_t)n * sizeof *out);  host_routine(..., v, out);
 * The same
 * function may be given for both ONLY if H is Hermitian; komega_host_probe()
 * of komega_host_checks.h tests this with random vectors before anything is solved.
 * "ctx" is passed through unchanged: put the host's data there (no globals
 * needed). The callbacks must not call any komega_* routine. */
typedef struct {
  int nsite;      /* dimension of the vectors */
  double hopping; /* t */
  long nprod;     /* number of products, for the report */
} host_t;

static void host_matvec(const double _Complex *v, double _Complex *out, void *ctx) {
  host_t *h = (host_t *)ctx;
  int i, n = h->nsite;
  for (i = 0; i < n; i++) {
    out[i] = 0.0;
    if (i > 0) out[i] -= h->hopping * v[i - 1];
    if (i < n - 1) out[i] -= h->hopping * v[i + 1];
  }
  h->nprod++;
}
/* HOST: this model is Hermitian, so H^dagger v is the same product. For a
 * non-Hermitian H write the adjoint here (see references/solver-selection.md
 * when the host code has no adjoint). */
#define host_matvec_dagger host_matvec

/* HOST: the projection r_l[i] = <l_i|v>, i = 0 .. nl-1. Here nl = 1 and
 * l_0 = unit vector of site 0, so <l_0|v> = v[0]. For a general l_i this is
 * the sum over conj(l_i[k]) * v[k]: the complex conjugate is on l.
 * For a correlation function <psi|A^dagger (z - H)^{-1} B|psi>: the
 * right-hand side is B|psi>, and l_0 = A|psi> is computed once, kept in ctx
 * and used here (references/recipes.md). */
static void host_project(const double _Complex *v, double _Complex *r_l, void *ctx) {
  (void)ctx;
  r_l[0] = v[0];
}
/* ------------------------------------------------------------ end HOST -- */

/* HOST: closed form of the demonstration model only (delete with it):
 * E_k = -2 t cos(k pi / (N + 1)), <0|k> = sqrt(2 / (N + 1)) sin(k pi / (N + 1)). */
static double _Complex chain_exact_g00(int nsite, double hopping, double _Complex z) {
  const double pi = 3.14159265358979323846;
  double _Complex g = 0.0;
  int k;
  for (k = 1; k <= nsite; k++) {
    double th = k * pi / (nsite + 1), s = sin(th);
    g += 2.0 / (nsite + 1) * s * s / (z + 2.0 * hopping * cos(th));
  }
  return g;
}

int main(int argc, char **argv) {
  enum { NZ = 9, NZ2 = 4, NL = 1 };
  const double eta = 0.25, tol_check = 1e-8;
  host_t host = {4, 1.0, 0};
  komega_bicg_problem prob = {0};
  komega_bicg_state state = {0};
  double _Complex z[NZ], g[NL * NZ], z2[NZ2], g2[NL * NZ2], gref[NL];
  double res[NZ], res2[NZ2], adj, herm, sym, scale, err, max_direct = 0.0, max_exact = 0.0;
  double _Complex *rhs;
  int code, iter = 0, k, ok = 1;

  if (argc > 1) host.nsite = atoi(argv[1]);
  if (host.nsite < 1) { fprintf(stderr, "usage: %s [nsite >= 1]\n", argv[0]); return 2; }

  /* 1. Which solver is allowed? */
  if (komega_host_probe(host.nsite, host_matvec, host_matvec_dagger, &host,
                     &adj, &herm, &sym, &scale) != 0) {
    fprintf(stderr, "FAILED: no memory\n");
    return 1;
  }
  printf("# operator probe: adjoint %.1e, Hermitian %.1e, symmetric %.1e (scale %.1e)\n",
         adj, herm, sym, scale);
  if (!(adj <= 1e-10 * (scale > 1.0 ? scale : 1.0))) {
    fprintf(stderr, "FAILED: matvec_dagger is not the adjoint of matvec; "
                    "the shifted BiCG solver would give wrong results\n");
    return 1;
  }

  /* 2. The shifts z = omega + i eta. Komega solves (z - H) x = rhs: the sign
   * convention is z - H, with a positive imaginary part for the retarded G. */
  for (k = 0; k < NZ; k++) z[k] = (-2.0 + 0.5 * k) + eta * I;

  /* 3. Right-hand side |rhs> = |site 0>. The convergence test of the solver
   * is on the 2-norm of the residual, not relative: keep |rhs| of order one
   * (or scale the threshold with it). */
  rhs = calloc((size_t)host.nsite, sizeof(*rhs));
  if (rhs == NULL) { fprintf(stderr, "FAILED: no memory\n"); return 1; }
  rhs[0] = 1.0;

  prob.ndim = host.nsite;
  prob.nl = NL;
  prob.nz = NZ;
  prob.z = z;
  prob.itermax = 1000;
  prob.threshold = 1e-12;
  prob.matvec = host_matvec;
  prob.matvec_dagger = host_matvec_dagger;
  prob.project = host_project;
  prob.ctx = &host;

  /* 4. Solve. "state" keeps the restart data (optional: pass NULL). */
  host.nprod = 0;
  code = komega_bicg_solve(&prob, rhs, g, &state, res, &iter);
  printf("# komega_bicg_solve: %s (code %d), %d iterations, %ld products\n",
         komega_status_message(code), code, iter, host.nprod);
  if (code != KOMEGA_CONVERGED) {
    /* The results are not to be used. See references/troubleshooting.md. */
    fprintf(stderr, "FAILED: the solver stopped with code %d\n", code);
    komega_bicg_state_free(&state);
    free(rhs);
    return 1;
  }

  /* 5. Check against the references. */
  printf("#   Re z     Im z        Re G              Im G         residual  |G-direct| |G-exact|\n");
  for (k = 0; k < NZ; k++) {
    double e1, e2;
    if (komega_host_direct(host.nsite, z[k], host_matvec, host_project, &host,
                         rhs, gref) != 0) {
      fprintf(stderr, "FAILED: direct reference\n");
      return 1;
    }
    e1 = cabs(g[k] - gref[0]);
    e2 = cabs(g[k] - chain_exact_g00(host.nsite, host.hopping, z[k]));
    if (e1 > max_direct) max_direct = e1;
    if (e2 > max_exact) max_exact = e2;
    if (!(e1 <= tol_check) || !(e2 <= tol_check)) ok = 0; /* also catches NaN */
    printf("%8.4f %8.4f %18.12f %18.12f %9.1e %9.1e %9.1e\n", creal(z[k]), cimag(z[k]),
           creal(g[k]), cimag(g[k]), res[k], e1, e2);
  }
  printf("max |G - G_direct| = %.2e, max |G - G_exact| = %.2e\n", max_direct, max_exact);

  /* 6. Other shifts from the saved coefficients, without any product. */
  for (k = 0; k < NZ2; k++) z2[k] = (-1.75 + 1.0 * k) + eta * I;
  prob.nz = NZ2;
  prob.z = z2;
  host.nprod = 0;
  code = komega_bicg_recalc(&prob, &state, g2, res2);
  /* g2 and res2 are defined only after KOMEGA_CONVERGED: test the code
   * before anything is read. (KOMEGA_ITERMAX here means that the saved
   * iterations are not enough for the new shifts.) */
  if (code != KOMEGA_CONVERGED || host.nprod != 0) {
    printf("recalc at %d new shifts: %s, %ld products\n", NZ2,
           komega_status_message(code), host.nprod);
    ok = 0;
  } else {
    err = 0.0;
    for (k = 0; k < NZ2; k++) {
      double e = cabs(g2[k] - chain_exact_g00(host.nsite, host.hopping, z2[k]));
      if (e > err) err = e;
      if (!(e <= tol_check)) ok = 0;
    }
    printf("recalc at %d new shifts: %s, %ld products, max |G - G_exact| = %.2e\n", NZ2,
           komega_status_message(code), host.nprod, err);
  }

  komega_bicg_state_free(&state);
  free(rhs);
  if (!ok) {
    printf("FAILED: a difference is above %.0e (or NaN), or the recalculation failed\n", tol_check);
    return 1;
  }
  printf("OK\n");
  return 0;
}
