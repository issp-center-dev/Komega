/*
 * ISSP Math Library - A library for solving linear systems in materials science
 * Copyright (C) 2016 Mitsuaki Kawamura
 *
 * Tests of the first iteration and of the breakdown / non-finite handling
 * of komega_cg_r, komega_cg_c and komega_cocg (the counterpart of
 * test_bicg_diag.c; run by "make check", see run_tests.sh). For each solver:
 *
 *  1. Right-hand side which is an eigenvector up to rounding: the first
 *     residual r - alpha (z_seed - H) r is a difference of nearly equal
 *     vectors, and the seed switch amplifies its rounding error unless
 *     (H - <H>) r is formed directly.
 *  2. Shift next to an eigenvalue.
 *  3. Seed shift equal to an eigenvalue: breakdown (status 2); x and the
 *     residual vector are not touched.
 *  4. A well-conditioned system with a large scale (H ~ 1e60): alpha is tiny
 *     (~1e-61) but valid, and must not be taken for a breakdown.
 *  5. Restart data with which the seed switch overflows: status 5, not
 *     "itermax reached".
 *  6. NaN in the residual vector: status 5; x is not touched and the restart
 *     data of that iteration are zero.
 *  7. Small scales (right-hand side ~ 1e-30, or H ~ 1e-30): the inner
 *     products are ~ 1e-60 but valid, and must not be taken for a breakdown.
 *  8. The projected solution overflows after the residual vector was
 *     updated: status 5, the residual norm is returned in v12(1) and the
 *     restart data of the iteration are kept.
 *  9. (cocg) r^T r = 0 for a non-zero r: breakdown (status 4).
 *
 * Build as an MPI program (single process) with -DKOMEGA_TEST_MPI when the
 * library was built with -D__MPI.
 */
#ifdef KOMEGA_TEST_MPI
#include <mpi.h>
#endif
#include <complex.h>
#include <float.h>
#include <math.h>
#include <stdio.h>
#include "komega.h"

static int *comm_ptr = NULL;
static int nfail = 0;

static void report(const char *solver, const char *name, int ok, const int *status, double err) {
  if (!ok) {
    printf("FAILED %s %s: status (%d,%d,%d), error %g\n",
           solver, name, status[0], status[1], status[2], err);
    nfail++;
  }
  printf("%s %s: status (%d,%d), error %.1e\n", solver, name, status[0], status[1], err);
  fflush(stdout);
}

/*
 * VT: type of the vectors, ST: type of the shifts and of the coefficients.
 * H of cases 1-3 is the two-site hopping matrix ((0,-2),(-2,0)):
 * eigenvalues -2 (1,1) and 2 (1,-1).
 */
#define DEFINE_TESTS(NAME, VT, ST)                                                        \
  /* <b|(z - H)^{-1}|b>; returns the final status[1] in *code */                          \
  static void NAME##_dimer(const char *name, const VT b[2], ST z[2], int expected,        \
                           double tol) {                                                  \
    int n = 2, nl = 1, nz = 2, max_steps = 8, status[3] = {0, 0, 0}, step, j;             \
    double threshold = 1e-14, err = 0.0;                                                  \
    VT r[2], x[2], hr[2], r_l[1];                                                         \
    r[0] = b[0];                                                                          \
    r[1] = b[1];                                                                          \
    komega_##NAME##_init(&n, &nl, &nz, x, z, &max_steps, &threshold, comm_ptr);           \
    for (step = 0; step < max_steps && status[0] >= 0; ++step) {                          \
      hr[0] = -2 * r[1];                                                                  \
      hr[1] = -2 * r[0];                                                                  \
      r_l[0] = conj(b[0]) * r[0] + conj(b[1]) * r[1];                                     \
      komega_##NAME##_update(hr, r, x, r_l, status);                                      \
    }                                                                                     \
    komega_##NAME##_finalize();                                                           \
    if (expected == 0) {                                                                  \
      for (j = 0; j < nz; ++j) {                                                          \
        double complex exact = pow(cabs(b[0] + b[1]), 2) / (2 * (z[j] + 2))               \
                             + pow(cabs(b[0] - b[1]), 2) / (2 * (z[j] - 2));              \
        double d = cabs(x[j] - exact) / fmax(1, cabs(exact));                             \
        if (!(d <= err)) err = d; /* NaN is kept */                                       \
      }                                                                                   \
    } else {                                                                              \
      /* stopped before the update: x and the residual vector are untouched */            \
      err = cabs(x[0]) + cabs(x[1]) + cabs(r[0] - b[0]) + cabs(r[1] - b[1]);              \
    }                                                                                     \
    report(#NAME, name, status[0] < 0 && status[1] == expected && err <= tol, status,     \
           err);                                                                          \
  }                                                                                       \
                                                                                          \
  static void NAME##_scaled(void) {                                                       \
    int n = 2, nl = 2, nz = 2, max_steps = 8, status[3] = {0, 0, 0}, step, i, j;          \
    double threshold = 1e-12, h[2] = {1e60, 2e60}, err = 0.0;                             \
    ST z[2] = {0.0, 1e59};                                                                \
    VT r[2] = {1, 1}, x[4], hr[2], r_l[2];                                                \
    komega_##NAME##_init(&n, &nl, &nz, x, z, &max_steps, &threshold, comm_ptr);           \
    for (step = 0; step < max_steps && status[0] >= 0; ++step) {                          \
      for (i = 0; i < n; ++i) {                                                           \
        hr[i] = h[i] * r[i];                                                              \
        r_l[i] = r[i];                                                                    \
      }                                                                                   \
      komega_##NAME##_update(hr, r, x, r_l, status);                                      \
    }                                                                                     \
    komega_##NAME##_finalize();                                                           \
    for (j = 0; j < nz; ++j)                                                              \
      for (i = 0; i < n; ++i) {                                                           \
        double complex exact = 1.0 / (z[j] - h[i]);                                       \
        double d = cabs(x[i + n * j] - exact) / cabs(exact);                              \
        if (!(d <= err)) err = d;                                                         \
      }                                                                                   \
    report(#NAME, "scaled system", status[0] < 0 && status[1] == 0 && err < 1e-10,        \
           status, err);                                                                  \
  }                                                                                       \
                                                                                          \
  static void NAME##_restart_overflow(void) {                                             \
    int n = 1, nl = 1, nz = 1, itermax = 2, iter_old = 2, status[3] = {0, 0, 0};          \
    double threshold = 1e-12;                                                             \
    ST z[1] = {-1 + 1e-10}, z_seed = 0.0, alpha[2] = {1, 1}, beta[2] = {0, 0};            \
    VT x[1], r_l[2] = {1, 1}, v2[1] = {1}, v12[1] = {1e150};                              \
    komega_##NAME##_restart(&n, &nl, &nz, x, z, &itermax, &threshold, status, &iter_old,  \
                            v2, v12, alpha, beta, &z_seed, r_l, comm_ptr);                \
    komega_##NAME##_finalize();                                                           \
    report(#NAME, "restart with an overflowing seed switch",                              \
           status[0] < 0 && status[1] == 5, status, 0.0);                                 \
  }                                                                                       \
                                                                                          \
  /* one step solves the 1x1 system (z - h) x = b exactly */                               \
  static void NAME##_small(const char *name, double h, double b, double threshold) {      \
    int n = 1, nl = 1, nz = 1, itermax = 4, status[3] = {0, 0, 0}, step;                  \
    double err;                                                                           \
    ST z[1] = {0.0};                                                                      \
    VT x[1], r[1], hr[1], r_l[1];                                                         \
    r[0] = b;                                                                             \
    komega_##NAME##_init(&n, &nl, &nz, x, z, &itermax, &threshold, comm_ptr);             \
    for (step = 0; step < itermax && status[0] >= 0; ++step) {                            \
      hr[0] = h * r[0];                                                                   \
      r_l[0] = r[0];                                                                      \
      komega_##NAME##_update(hr, r, x, r_l, status);                                      \
    }                                                                                     \
    komega_##NAME##_finalize();                                                           \
    err = cabs(x[0] + b / h) / fabs(b / h);                                               \
    report(#NAME, name, status[0] < 0 && status[1] == 0 && err < 1e-12, status, err);     \
  }                                                                                       \
                                                                                          \
  static void NAME##_late_overflow(void) {                                                \
    int n = 2, nl = 1, nz = 1, itermax = 4, status[3] = {0, 0, 0};                        \
    double threshold = 1e-12, err;                                                        \
    ST z[1] = {0.0}, z_seed = 1.0, alpha[1] = {0}, beta[1] = {7};                         \
    VT x[1], r[2] = {1, 1}, hr[2] = {0.1, 0.2}, r_l[1] = {1e308}, r_l_save[1] = {0};      \
    double res[1] = {-7.0};                                                               \
    komega_##NAME##_init(&n, &nl, &nz, x, z, &itermax, &threshold, comm_ptr);             \
    komega_##NAME##_update(hr, r, x, r_l, status);                                        \
    komega_##NAME##_getcoef(alpha, beta, &z_seed, r_l_save);                              \
    komega_##NAME##_getresidual(res);                                                     \
    komega_##NAME##_finalize();                                                           \
    /* r_1 = r - alpha (z - H) r with alpha = -2 / 0.3: (1/3, -1/3) */                    \
    err = cabs(hr[0] - sqrt(2.0) / 3.0);                                                  \
    report(#NAME, "overflow of the projected solution",                                   \
           status[0] == -1 && status[1] == 5 && err < 1e-14 &&                            \
           cabs(alpha[0] + 2 / 0.3) < 1e-13 && cabs(r_l_save[0]) == 1e308, status, err);  \
    /* This first iteration failed after the new residual vector was computed:            \
     * its norm is returned (one shift, pi = 1), not the "unknown" value. */              \
    report(#NAME, "residual after a late failure of the first iteration",                 \
           fabs(res[0] - sqrt(2.0) / 3.0) < 1e-14, status, res[0]);                       \
  }                                                                                       \
                                                                                          \
  static void NAME##_nan(void) {                                                          \
    int n = 2, nl = 1, nz = 1, itermax = 4, status[3] = {0, 0, 0};                        \
    double threshold = 1e-12, err;                                                        \
    ST z[1] = {-3.0}, z_seed = 1.0, alpha[1] = {7}, beta[1] = {7};                        \
    VT x[1], r[2] = {1, NAN}, hr[2] = {0, 0}, r_l[1] = {1}, r_l_save[1] = {7};            \
    double res[1] = {-7.0};                                                               \
    komega_##NAME##_init(&n, &nl, &nz, x, z, &itermax, &threshold, comm_ptr);             \
    komega_##NAME##_update(hr, r, x, r_l, status);                                        \
    komega_##NAME##_getcoef(alpha, beta, &z_seed, r_l_save);                              \
    komega_##NAME##_getresidual(res);                                                     \
    komega_##NAME##_finalize();                                                           \
    err = cabs(x[0]) + cabs(alpha[0]) + cabs(beta[0]) + cabs(r_l_save[0]);                \
    report(#NAME, "NaN in the residual vector",                                           \
           status[0] == -1 && status[1] == 5 && err == 0.0, status, err);                 \
    /* No iteration has finished: no residual is known, and the value of an              \
     * earlier solve of this process must not be returned. */                            \
    report(#NAME, "residual after a first iteration that failed",                         \
           res[0] == DBL_MAX, status, res[0]);                                            \
  }

/* Breakdown of a shifted equation (code 3): H of the dimer, b = (1, 0). The
 * Ritz value of the first iteration is <b|H|b> = 0; a shift which is not the
 * seed and sits on it makes pi of that shift vanish (exactly: all the numbers
 * are powers of two). The solver must stop before the update, name the
 * shift in status[2], and leave x and the residual vector untouched. */
#define DEFINE_RITZ_TEST(NAME, VT, ST)                                                    \
  static void NAME##_ritz_shift(void) {                                                   \
    int n = 2, nl = 1, nz = 2, max_steps = 8, status[3] = {0, 0, 0};                      \
    double threshold = 1e-14, err;                                                        \
    ST z[2] = {-4.0, 0.0};                                                                \
    VT r[2] = {1, 0}, x[2], hr[2], r_l[1];                                                \
    komega_##NAME##_init(&n, &nl, &nz, x, z, &max_steps, &threshold, comm_ptr);           \
    hr[0] = -2 * r[1];                                                                    \
    hr[1] = -2 * r[0];                                                                    \
    r_l[0] = r[0];                                                                        \
    komega_##NAME##_update(hr, r, x, r_l, status);                                        \
    komega_##NAME##_finalize();                                                           \
    err = cabs(x[0]) + cabs(x[1]) + cabs(r[0] - 1) + cabs(r[1]);                          \
    report(#NAME, "shift on a Ritz value",                                                \
           status[0] == -1 && status[1] == 3 && status[2] == 2 && err == 0.0, status,     \
           err);                                                                          \
  }

DEFINE_TESTS(cg_r, double, double)
DEFINE_RITZ_TEST(cg_r, double, double)
DEFINE_RITZ_TEST(cg_c, double complex, double)
DEFINE_RITZ_TEST(cocg, double complex, double complex)
DEFINE_TESTS(cg_c, double complex, double)
DEFINE_TESTS(cocg, double complex, double complex)

/* cocg only: the bilinear form r^T r vanishes for r = (1, i) */
static void cocg_rho_zero(void) {
  int n = 2, nl = 1, nz = 1, itermax = 4, status[3] = {0, 0, 0};
  double threshold = 1e-12;
  double complex z[1] = {-3.0 + 0.1 * I}, x[1], r[2] = {1, I}, hr[2], r_l[1] = {1};

  hr[0] = -2 * r[1];
  hr[1] = -2 * r[0];
  komega_cocg_init(&n, &nl, &nz, x, z, &itermax, &threshold, comm_ptr);
  komega_cocg_update(hr, r, x, r_l, status);
  komega_cocg_finalize();
  report("cocg", "r^T r = 0", status[0] == -1 && status[1] == 4 && cabs(x[0]) == 0.0,
         status, cabs(x[0]));
}

int main(int argc, char **argv) {
#ifdef KOMEGA_TEST_MPI
  int comm;
#endif
  /* the second component differs from the first by a few units in the last place */
  double almost_r[2] = {0.3, 0.3 + 0x1p-52};
  double complex almost_c[2] = {0.3 + 0.5 * I, (0.3 + 0x1p-52) + (0.5 + 0x1p-52) * I};
  double eigen_r[2] = {1, 1};
  double complex eigen_c[2] = {1, 1};
  /* real shifts: below the spectrum, as z - H must be definite for CG */
  double z_r[2] = {-18.4, -2.01}, pole_r[2] = {-2 - 1e-9, -3}, singular_r[2] = {-2, -3};
  double complex z_c[2] = {-18.4 + 0.08 * I, -1.99 + 0.08 * I};
  double complex pole_c[2] = {-2 + 1e-12 * I, -1 + 0.01 * I}, singular_c[2] = {-2, 1};

#ifdef KOMEGA_TEST_MPI
  MPI_Init(&argc, &argv);
  comm = (int)MPI_Comm_c2f(MPI_COMM_WORLD);
  comm_ptr = &comm;
#else
  (void)argc;
  (void)argv;
#endif
  cg_r_dimer("near eigenvector", almost_r, z_r, 0, 1e-12);
  cg_r_dimer("near pole", eigen_r, pole_r, 0, 1e-12);
  cg_r_dimer("singular seed", eigen_r, singular_r, 2, 0.0);
  cg_r_scaled();
  cg_r_restart_overflow();
  cg_r_nan();
  cg_r_small("small right-hand side", 1.0, 1e-30, 1e-40);
  cg_r_small("small matrix", 1e-30, 1.0, 1e-12);
  cg_r_late_overflow();
  cg_r_ritz_shift();

  cg_c_dimer("near eigenvector", almost_c, z_r, 0, 1e-12);
  cg_c_dimer("near pole", eigen_c, pole_r, 0, 1e-12);
  cg_c_dimer("singular seed", eigen_c, singular_r, 2, 0.0);
  cg_c_scaled();
  cg_c_restart_overflow();
  cg_c_nan();
  cg_c_small("small right-hand side", 1.0, 1e-30, 1e-40);
  cg_c_small("small matrix", 1e-30, 1.0, 1e-12);
  cg_c_late_overflow();
  cg_c_ritz_shift();

  cocg_dimer("near eigenvector", almost_c, z_c, 0, 1e-12);
  cocg_dimer("near pole", eigen_c, pole_c, 0, 1e-12);
  cocg_dimer("singular seed", eigen_c, singular_c, 2, 0.0);
  cocg_scaled();
  cocg_restart_overflow();
  cocg_nan();
  cocg_small("small right-hand side", 1.0, 1e-30, 1e-40);
  cocg_small("small matrix", 1e-30, 1.0, 1e-12);
  cocg_late_overflow();
  cocg_ritz_shift();
  cocg_rho_zero();
#ifdef KOMEGA_TEST_MPI
  MPI_Finalize();
#endif
  if (nfail == 0) printf("test_solver_guards: all checks passed\n");
  else printf("test_solver_guards: %d checks FAILED\n", nfail);
  return nfail != 0;
}
