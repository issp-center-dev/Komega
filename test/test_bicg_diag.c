/*
 * Tests of the first iteration of the shifted BiCG solver and of
 * komega_bicg_getdiag (adapted from the unit tests of HPhi):
 *
 *  1. Right-hand side which is an eigenvector up to rounding: the first
 *     residual r - alpha (z_seed - H) r is a difference of nearly equal
 *     vectors. Without forming (H - <H>) r directly, the seed switch
 *     amplifies the rounding error and the spectrum is wrong.
 *  2. Shift next to an eigenvalue.
 *  3. Seed shift equal to an eigenvalue: breakdown, status 2.
 *  4. Shadow vector orthogonal to the right-hand side: breakdown, status 4.
 *  5. NaN in the residual: status 5, and komega_bicg_getdiag reports the
 *     stage, the iteration and the scalar where it appeared.
 *  6. A well-conditioned system with a large scale (H ~ 1e60): alpha is
 *     tiny (~1e-61) but valid, and must not be taken for a breakdown.
 *  7. Restart data with which the seed switch overflows: the failure must
 *     not be replaced by "itermax reached".
 *
 * Build as an MPI program (single process) with -DKOMEGA_TEST_MPI when the
 * library was built with -D__MPI.
 */
#ifdef KOMEGA_TEST_MPI
#include <mpi.h>
#endif
#include <complex.h>
#include <math.h>
#include <stdio.h>
#include "komega.h"

static int *comm_ptr = NULL;
static int nfail = 0;

/* Two-site Hamiltonian with hopping -2: eigenvalues -2 (1,1) and 2 (1,-1). */
static void check(const char *name, const double complex b[2], const double complex shadow[2],
                  double complex z[2], int expected_status) {
  int n = 2, nl = 1, nz = 2, max_steps = 8, status[3] = {0, 0, 0}, step, i, j;
  double threshold = 1e-14;
  double complex r[2], s[2], x[2], hr[2], hs[2], projection;

  for (i = 0; i < n; ++i) {
    r[i] = b[i];
    s[i] = shadow[i];
  }
  komega_bicg_init(&n, &nl, &nz, x, z, &max_steps, &threshold, comm_ptr);
  for (step = 0; step < max_steps && status[0] >= 0; ++step) {
    hr[0] = -2 * r[1];
    hr[1] = -2 * r[0];
    hs[0] = -2 * s[1];
    hs[1] = -2 * s[0];
    projection = conj(b[0]) * r[0] + conj(b[1]) * r[1];
    komega_bicg_update(hr, r, hs, s, x, &projection, status);
  }
  komega_bicg_finalize();
  /* a breakdown of a shifted equation (code 3) names the shift, counted from
   * 1; here it is found in the first update, before x is changed */
  if (expected_status == 3 &&
      (status[0] != -1 || status[2] != 2 || x[0] != 0.0 || x[1] != 0.0)) {
    printf("FAILED %s: status (%d,%d,%d), expected (-1,3,2) and x = 0, got x = (%g,%g), (%g,%g)\n",
           name, status[0], status[1], status[2], creal(x[0]), cimag(x[0]), creal(x[1]),
           cimag(x[1]));
    nfail++;
    return;
  }
  if (status[0] >= 0 || status[1] != expected_status) {
    printf("FAILED %s: expected terminal status %d, got (%d,%d)\n",
           name, expected_status, status[0], status[1]);
    nfail++;
    return;
  }
  if (expected_status == 0) {
    for (j = 0; j < nz; ++j) {
      double complex exact = pow(cabs(b[0] + b[1]), 2) / (2 * (z[j] + 2))
                           + pow(cabs(b[0] - b[1]), 2) / (2 * (z[j] - 2));
      double err = cabs(x[j] - exact);
      if (!(err <= 1e-12 * fmax(1, cabs(exact)))) { /* NaN fails */
        printf("FAILED %s: error %g of <b|x> at frequency %d\n", name, err, j);
        nfail++;
      }
    }
  }
  printf("%s: status (%d,%d)\n", name, status[0], status[1]);
}

static void check_diag(void) {
  int ndim = 1, nl = 1, nz = 1, itermax = 2, status[3] = {0, 0, 0};
  int stage = 0, iter = 0, seed = 0;
  double threshold = 1.0e-12;
  double complex values[KOMEGA_BICG_DIAG_VALUE_COUNT];
  double complex x[1] = {0.0}, z[1] = {1.0 + 0.1 * I};
  double complex v12[1] = {0.0}, v2[1] = {NAN + 0.0 * I}, v14[1] = {0.0}, v4[1] = {1.0};
  double complex r_l[1] = {1.0};

  komega_bicg_init(&ndim, &nl, &nz, x, z, &itermax, &threshold, comm_ptr);
  komega_bicg_getdiag(&stage, &iter, &seed, values);
  if (stage != 0 || iter != 0 || seed != 1) {
    printf("FAILED diag after init: stage=%d iter=%d seed=%d\n", stage, iter, seed);
    nfail++;
  }
  komega_bicg_update(v12, v2, v14, v4, x, r_l, status);
  komega_bicg_getdiag(&stage, &iter, &seed, values);
  komega_bicg_finalize();
  /* rho = <v4|v2> is the first scalar: stage 2; values[0], [1] = local and reduced rho */
  if (!(status[0] < 0 && status[1] == 5 && stage == 2 && iter == 1 && seed == 1 &&
        isnan(creal(values[0])) && isnan(creal(values[1])))) {
    printf("FAILED diag of NaN in the residual: status=(%d,%d,%d) stage=%d iter=%d seed=%d "
           "rho=(%g,%g)\n", status[0], status[1], status[2], stage, iter, seed,
           creal(values[1]), cimag(values[1]));
    nfail++;
  }
  printf("NaN in the residual: status (%d,%d), stage %d\n", status[0], status[1], stage);
}

static void check_scaled(void) {
  int n = 2, nl = 2, nz = 2, max_steps = 8, status[3] = {0, 0, 0}, step, i, j;
  double threshold = 1e-12, h[2] = {1e60, 2e60}, err = 0.0;
  double complex z[2] = {0.0, 1e59}, r[2] = {1, 1}, s[2] = {1, 1}, x[4], hr[2], hs[2], r_l[2];

  komega_bicg_init(&n, &nl, &nz, x, z, &max_steps, &threshold, comm_ptr);
  for (step = 0; step < max_steps && status[0] >= 0; ++step) {
    for (i = 0; i < n; ++i) {
      hr[i] = h[i] * r[i];
      hs[i] = h[i] * s[i];
      r_l[i] = r[i];
    }
    komega_bicg_update(hr, r, hs, s, x, r_l, status);
  }
  komega_bicg_finalize();
  for (j = 0; j < nz; ++j)
    for (i = 0; i < n; ++i) {
      double complex exact = 1.0 / (z[j] - h[i]);
      double d = cabs(x[i + n * j] - exact) / cabs(exact);
      if (!(d <= err)) err = d;
    }
  if (!(status[0] < 0 && status[1] == 0 && err < 1e-10)) {
    printf("FAILED scaled system: status (%d,%d), relative error %g\n", status[0], status[1], err);
    nfail++;
  }
  printf("scaled system: status (%d,%d), relative error %.1e\n", status[0], status[1], err);
}

static void check_restart_overflow(void) {
  int n = 1, nl = 1, nz = 1, itermax = 2, iter_old = 2, status[3] = {0, 0, 0};
  double threshold = 1e-12;
  double complex z[1] = {-1 + 1e-10}, x[1], z_seed = 0.0;
  double complex alpha[2] = {1, 1}, beta[2] = {0, 0}, r_l[2] = {1, 1};
  double complex v2[1] = {1}, v4[1] = {1}, v12[1] = {1e150}, v14[1] = {1e150};

  komega_bicg_restart(&n, &nl, &nz, x, z, &itermax, &threshold, status, &iter_old,
                      v2, v12, v4, v14, alpha, beta, &z_seed, r_l, comm_ptr);
  komega_bicg_finalize();
  if (!(status[0] < 0 && status[1] == 5)) {
    printf("FAILED restart with an overflowing seed switch: status (%d,%d)\n", status[0], status[1]);
    nfail++;
  }
  printf("restart with an overflowing seed switch: status (%d,%d)\n", status[0], status[1]);
}

int main(int argc, char **argv) {
#ifdef KOMEGA_TEST_MPI
  int comm;
#endif
  /* the second component differs from the first by one unit in the last place */
  double complex almost_eigen[2] = {0.3 + 0.5 * I, (0.3 + 0x1p-52) + (0.5 + 0x1p-52) * I};
  double complex z[2] = {-18.4 + 0.08 * I, -1.99 + 0.08 * I};
  double complex eigen[2] = {1, 1}, near_pole[2] = {-2 + 1e-12 * I, -1 + 0.01 * I};
  double complex singular[2] = {-2, 1}, right[2] = {1, 0}, orthogonal[2] = {0, 1};
  /* <right|H|right> = 0 is the Ritz value of the first iteration: the second
   * shift sits on it, so that pi of that shift vanishes (exactly) */
  double complex ritz[2] = {-4, 0};

#ifdef KOMEGA_TEST_MPI
  MPI_Init(&argc, &argv);
  comm = (int)MPI_Comm_c2f(MPI_COMM_WORLD);
  comm_ptr = &comm;
#else
  (void)argc;
  (void)argv;
#endif
  check("near eigenvector", almost_eigen, almost_eigen, z, 0);
  check("near pole", eigen, eigen, near_pole, 0);
  check("singular seed", eigen, eigen, singular, 2);
  check("orthogonal shadow", right, orthogonal, z, 4);
  check("shift on a Ritz value", right, right, ritz, 3);
  check_diag();
  check_scaled();
  check_restart_overflow();
#ifdef KOMEGA_TEST_MPI
  MPI_Finalize();
#endif
  if (nfail == 0) printf("test_bicg_diag: all checks passed\n");
  else printf("test_bicg_diag: %d checks FAILED\n", nfail);
  return nfail != 0;
}
