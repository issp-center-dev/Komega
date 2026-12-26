/*
 * ISSP Math Library - A library for solving linear systems in materials science
 * Copyright (C) 2016 Mitsuaki Kawamura
 *
 * Shifts which have converged must stay frozen while the iteration goes on
 * for the others (run by "make check", see run_tests.sh).
 *
 * H is diagonal with eigenvalues in [0, 30], and the frequencies converge at
 * very different rates. pi of a converged shift used to be scaled up at every
 * seed switch until it overflowed, and bicg and cocg stopped with status 5
 * although the solution was fine. The same overflow occurred in *_restart of
 * all the solvers, which replays the saved iterations. For each solver:
 *
 *  1. The solve converges and x agrees with the exact solution.
 *  2. The residual norm of every converged shift is finite, below the
 *     threshold, and does not change after the convergence.
 *  3. Stop at itermax, restart, and converge to the same solution.
 *
 * Build as an MPI program with -DKOMEGA_TEST_MPI when the library was built
 * with -D__MPI. Every process then solves the same system on its own.
 */
#ifdef KOMEGA_TEST_MPI
#include <mpi.h>
#endif
#include <complex.h>
#include <math.h>
#include <stdio.h>
#include "komega.h"

#define NDIM 2500
#define NZ 40
#define MAXIT 9000

static int *comm_ptr = NULL;
static int nfail = 0;
static const double threshold = 1e-9;
static double h[NDIM], phi[NDIM];

static void report(const char *solver, const char *name, int ok, const int *status, double err) {
  if (!ok) {
    printf("FAILED %s %s: status (%d,%d,%d), error %g\n",
           solver, name, status[0], status[1], status[2], err);
    nfail++;
  }
  printf("%s %s: status (%d,%d), error %.1e\n", solver, name, status[0], status[1], err);
  fflush(stdout);
}

/* Follow the residual norms. Returns 0 when those of the converged shifts are
 * not as described above. */
static int check_residuals(const double *res, double *res_conv) {
  int k, ok = 1;
  for (k = 0; k < NZ; ++k) {
    if (!isfinite(res[k])) ok = 0;
    if (res_conv[k] >= 0.0) {
      if (res[k] != res_conv[k]) ok = 0;
    } else if (res[k] < threshold) {
      res_conv[k] = res[k];
    }
  }
  return ok;
}

/*
 * VT: type of the vectors, ST: type of the shifts and of the coefficients.
 * SHADOW(...): arguments for the shadow residual, only for bicg.
 */
#define NONE(...)
#define KEEP(...) __VA_ARGS__
#define DEFINE_TESTS(NAME, VT, ST, SHADOW)                                                \
  static VT NAME##_v2[NDIM], NAME##_v12[NDIM], NAME##_r_l[MAXIT], NAME##_x[NZ];           \
  SHADOW(static VT NAME##_v4[NDIM]; static VT NAME##_v14[NDIM];)                          \
  static ST NAME##_alpha[MAXIT], NAME##_beta[MAXIT];                                      \
                                                                                          \
  static int NAME##_iterate(int *status) {                                                \
    double res[NZ], res_conv[NZ];                                                         \
    int i, ok = 1;                                                                        \
    for (i = 0; i < NZ; ++i) res_conv[i] = -1.0;                                          \
    do {                                                                                  \
      VT r_l = 0.0;                                                                       \
      for (i = 0; i < NDIM; ++i) {                                                        \
        r_l += phi[i] * NAME##_v2[i];                                                     \
        NAME##_v12[i] = h[i] * NAME##_v2[i];                                              \
        SHADOW(NAME##_v14[i] = h[i] * NAME##_v4[i];)                                      \
      }                                                                                   \
      komega_##NAME##_update(NAME##_v12, NAME##_v2, SHADOW(NAME##_v14, NAME##_v4,)        \
                             NAME##_x, &r_l, status);                                     \
      if (status[1] >= 2) break;                                                          \
      komega_##NAME##_getresidual(res);                                                   \
      if (!check_residuals(res, res_conv)) ok = 0;                                        \
    } while (status[0] >= 0);                                                             \
    return ok;                                                                            \
  }                                                                                       \
                                                                                          \
  static void NAME##_start(ST *z, int itermax) {                                          \
    int ndim = NDIM, nl = 1, nz = NZ, i;                                                  \
    double thr = threshold;                                                               \
    for (i = 0; i < NDIM; ++i) {                                                          \
      NAME##_v2[i] = phi[i];                                                              \
      SHADOW(NAME##_v4[i] = phi[i];)                                                      \
    }                                                                                     \
    komega_##NAME##_init(&ndim, &nl, &nz, NAME##_x, z, &itermax, &thr, comm_ptr);         \
  }                                                                                       \
                                                                                          \
  /* largest error relative to the exact solution */                                      \
  static double NAME##_error(const ST *z) {                                               \
    double err = 0.0;                                                                     \
    int i, k;                                                                             \
    for (k = 0; k < NZ; ++k) {                                                            \
      double complex exact = 0.0;                                                         \
      double d;                                                                           \
      for (i = 0; i < NDIM; ++i) exact += phi[i] * phi[i] / (z[k] - h[i]);                \
      d = cabs(NAME##_x[k] - exact) / cabs(exact);                                        \
      if (!(d <= err)) err = d; /* NaN is kept */                                         \
    }                                                                                     \
    return err;                                                                           \
  }                                                                                       \
                                                                                          \
  static void NAME##_test(ST *z, int ncut) {                                              \
    int ndim = NDIM, nl = 1, nz = NZ, itermax = MAXIT, status[3] = {0, 0, 0}, ok;         \
    double thr = threshold, err;                                                          \
    ST z_seed;                                                                            \
                                                                                          \
    NAME##_start(z, MAXIT);                                                               \
    ok = NAME##_iterate(status);                                                          \
    komega_##NAME##_finalize();                                                           \
    err = NAME##_error(z);                                                                \
    report(#NAME, "full solve", status[0] < -ncut && status[1] == 0 && err < 1e-6,        \
           status, err);                                                                  \
    report(#NAME, "residual norms of the converged shifts", ok, status, 0.0);             \
                                                                                          \
    status[0] = status[1] = status[2] = 0;                                                \
    NAME##_start(z, ncut);                                                                \
    NAME##_iterate(status);                                                               \
    ok = status[0] == -ncut && status[1] == 1;                                            \
    report(#NAME, "stop at itermax", ok, status, 0.0);                                    \
    if (!ok) {                                                                            \
      komega_##NAME##_finalize();                                                         \
      return;                                                                             \
    }                                                                                     \
    komega_##NAME##_getcoef(NAME##_alpha, NAME##_beta, &z_seed, NAME##_r_l);              \
    komega_##NAME##_getvec(NAME##_v12 SHADOW(, NAME##_v14));                              \
    komega_##NAME##_finalize();                                                           \
    komega_##NAME##_restart(&ndim, &nl, &nz, NAME##_x, z, &itermax, &thr, status, &ncut,  \
                            NAME##_v2, NAME##_v12, SHADOW(NAME##_v4, NAME##_v14,)         \
                            NAME##_alpha, NAME##_beta, &z_seed, NAME##_r_l, comm_ptr);    \
    ok = status[0] == ncut && status[1] == 0;                                             \
    report(#NAME, "restart", ok, status, 0.0);                                            \
    if (ok) {                                                                             \
      ok = NAME##_iterate(status);                                                        \
      err = NAME##_error(z);                                                              \
      report(#NAME, "converged after the restart",                                        \
             status[0] < 0 && status[1] == 0 && err < 1e-6, status, err);                 \
      report(#NAME, "residual norms after the restart", ok, status, 0.0);                 \
    }                                                                                     \
    komega_##NAME##_finalize();                                                           \
  }

DEFINE_TESTS(cg_r, double, double, NONE)
DEFINE_TESTS(cg_c, double complex, double, NONE)
DEFINE_TESTS(cocg, double complex, double complex, NONE)
DEFINE_TESTS(bicg, double complex, double complex, KEEP)

int main(int argc, char **argv) {
  double z_r[NZ], norm = 0.0;
  double complex z_c[NZ];
  int i;
#ifdef KOMEGA_TEST_MPI
  int comm;
  MPI_Init(&argc, &argv);
  comm = (int)MPI_Comm_c2f(MPI_COMM_SELF);
  comm_ptr = &comm;
#else
  (void)argc;
  (void)argv;
#endif

  for (i = 0; i < NDIM; ++i) {
    h[i] = 30.0 * (i + 0.5) / NDIM;
    phi[i] = exp(-0.25 * h[i]);
    norm += phi[i] * phi[i];
  }
  for (i = 0; i < NDIM; ++i) phi[i] /= sqrt(norm);
  for (i = 0; i < NZ; ++i) {
    /* real shifts: below the spectrum, as z - H must be definite for CG */
    z_r[i] = -pow(10.0, 3.0 - 6.0 * i / (NZ - 1));
    z_c[i] = -5.0 + 10.0 * i / NZ + 0.005 * I;
  }
  cg_r_test(z_r, 300);
  cg_c_test(z_r, 300);
  cocg_test(z_c, 1500);
  bicg_test(z_c, 1500);

#ifdef KOMEGA_TEST_MPI
  MPI_Finalize();
#endif
  if (nfail == 0) printf("test_frozen_shift: all checks passed\n");
  else printf("test_frozen_shift: %d checks FAILED\n", nfail);
  return nfail != 0;
}
