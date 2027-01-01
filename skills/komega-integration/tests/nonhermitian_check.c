/*
 * Failure case of the skill evaluation: the host code has a product H v for
 * a matrix which is neither Hermitian nor complex symmetric, and NO product
 * with H^dagger. The shifted BiCG solver needs both.
 *
 * This program shows, with the checks of komega_host_checks.h, that
 *   1. the probe detects the missing adjoint (before anything is solved);
 *   2. giving matvec for both callbacks anyway does not work: the
 *      coefficients of the iteration are computed from the wrong inner
 *      products, here it does not converge (status "itermax") and the values
 *      it leaves differ from the direct solution;
 *   3. with an adjoint written for the model the result is correct.
 * Exit status 0 when all three behave as described.
 *
 * Model: chain with different hoppings to the right and to the left,
 * H_{i,i+1} = -t_r, H_{i+1,i} = -t_l, and an absorbing last site -i gamma.
 * Public domain (CC0).
 */
#include <complex.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include "komega_wrap.h"
#include "komega_host_checks.h"

enum { NSITE = 6, NZ = 5 };
static const double t_r = 1.0, t_l = 0.4, gam = 0.3;

static void matvec(const double _Complex *v, double _Complex *out, void *ctx) {
  int i;
  (void)ctx;
  for (i = 0; i < NSITE; i++) {
    out[i] = 0.0;
    if (i < NSITE - 1) out[i] -= t_r * v[i + 1]; /* H_{i,i+1} */
    if (i > 0) out[i] -= t_l * v[i - 1];         /* H_{i,i-1} */
  }
  out[NSITE - 1] -= gam * I * v[NSITE - 1];
}
/* (H^dagger)_{ij} = conj(H_{ji}) */
static void matvec_dagger(const double _Complex *v, double _Complex *out, void *ctx) {
  int i;
  (void)ctx;
  for (i = 0; i < NSITE; i++) {
    out[i] = 0.0;
    if (i < NSITE - 1) out[i] -= t_l * v[i + 1];
    if (i > 0) out[i] -= t_r * v[i - 1];
  }
  out[NSITE - 1] += gam * I * v[NSITE - 1];
}
/* <l|v> with l = unit vector of site 1 (not the site of the right-hand side) */
static void project(const double _Complex *v, double _Complex *r_l, void *ctx) {
  (void)ctx;
  r_l[0] = v[1];
}

static double solve_and_compare(komega_matvec_fn dagger, int *code) {
  komega_bicg_problem p = {0};
  double _Complex z[NZ], g[NZ], gref[1], rhs[NSITE] = {0};
  double err = 0.0;
  int k;
  for (k = 0; k < NZ; k++) z[k] = (-1.0 + 0.5 * k) + 0.25 * I;
  rhs[0] = 1.0;
  p.ndim = NSITE; p.nl = 1; p.nz = NZ; p.z = z; p.itermax = 200; p.threshold = 1e-12;
  p.matvec = matvec; p.matvec_dagger = dagger; p.project = project;
  *code = komega_bicg_solve(&p, rhs, g, NULL, NULL, NULL);
  /* A negative code (argument, memory) means that the library was not
   * called and g was not written: nothing to compare. */
  if (*code < 0) return -1.0;
  for (k = 0; k < NZ; k++) {
    double e;
    if (komega_host_direct(NSITE, z[k], matvec, project, NULL, rhs, gref) != 0) return -1.0;
    e = cabs(g[k] - gref[0]);
    if (!(e - e == 0.0)) return HUGE_VAL; /* NaN/Inf at any shift is an error */
    if (e > err) err = e;
  }
  return err;
}

int main(void) {
  double adj, herm, sym, scale, err_wrong, err_right;
  int code_wrong, code_right, ok = 1;

  /* 1. matvec used for both: the probe must object. */
  if (komega_host_probe(NSITE, matvec, matvec, NULL, &adj, &herm, &sym, &scale) != 0) return 1;
  printf("probe, matvec for both callbacks : adjoint %.1e, Hermitian %.1e, symmetric %.1e\n",
         adj, herm, sym);
  if (!(adj > 1e-3 * scale) || !(sym > 1e-3 * scale)) {
    printf("FAILED: the probe did not detect the missing adjoint\n");
    ok = 0;
  }
  /* ... and accept the true adjoint. */
  if (komega_host_probe(NSITE, matvec, matvec_dagger, NULL, &adj, &herm, &sym, &scale) != 0) return 1;
  printf("probe, with the adjoint           : adjoint %.1e\n", adj);
  if (!(adj <= 1e-12 * scale)) {
    printf("FAILED: the probe rejects the true adjoint\n");
    ok = 0;
  }

  /* 2. What happens if the warning is ignored. */
  err_wrong = solve_and_compare(matvec, &code_wrong);
  printf("solve, matvec for both callbacks : %s, max |G - G_direct| = %.1e\n",
         komega_status_message(code_wrong), err_wrong);
  if (code_wrong <= KOMEGA_CONVERGED || !(err_wrong > 1e-6)) { /* a solver status > 0 is expected */
    printf("FAILED: expected no convergence without the adjoint\n");
    ok = 0;
  }

  /* 3. With the adjoint. */
  err_right = solve_and_compare(matvec_dagger, &code_right);
  printf("solve, with the adjoint           : %s, max |G - G_direct| = %.1e\n",
         komega_status_message(code_right), err_right);
  if (code_right != KOMEGA_CONVERGED || !(err_right >= 0.0 && err_right <= 1e-8)) {
    printf("FAILED: wrong result with the adjoint\n");
    ok = 0;
  }
  printf("%s\n", ok ? "OK" : "FAILED");
  return ok ? 0 : 1;
}
