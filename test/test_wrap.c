/*
 * ISSP Math Library - A library for solving linear systems in materials science
 * Copyright (C) 2016 Mitsuaki Kawamura
 *
 * Test of the C convenience layer komega_wrap.h (run by "make check", see
 * run_tests.sh).  A small non-Hermitian system is solved with
 * komega_bicg_solve() / komega_bicg_recalc() and compared with a direct
 * (Gaussian elimination) solution.
 *
 * With -DKOMEGA_TEST_MPI the program is an MPI program (to be run on one
 * process) and passes MPI_COMM_WORLD through komega_bicg_set_comm().
 */
#ifdef KOMEGA_TEST_MPI
#include <mpi.h>
#endif
#include <complex.h>
#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "komega_wrap.h"

#define NDIM 24
#define NZ 5
#define NLEFT 2
#define TOL 1e-8

static int nfail = 0;

/* max(e, d), but Inf when d is NaN/Inf: fmax() alone drops a NaN operand, and
 * a comparison with a broken reference would pass. */
static double worst(double e, double d) {
  return isfinite(d) ? fmax(e, d) : INFINITY;
}

#define CHECK(cond, ...)                                  \
  do {                                                    \
    if (!(cond)) {                                        \
      nfail++;                                            \
      printf("  FAILED %s:%d: ", __FILE__, __LINE__);     \
      printf(__VA_ARGS__);                                \
      printf("\n");                                       \
    }                                                     \
  } while (0)

/* Deterministic pseudo-random numbers in [-1, 1) (portable LCG). */
static unsigned long rng_state = 12345UL;
static double rnd(void) {
  rng_state = (rng_state * 1103515245UL + 12345UL) & 0x7fffffffUL;
  return (double)rng_state / 1073741824.0 - 1.0;
}

typedef struct {
  double complex h[NDIM][NDIM];   /* h[i][j] = H_ij */
  double complex left[NLEFT][NDIM];
  int ncall;                      /* number of H products */
  int poison;                     /* return NaN from the n-th H product on */
  int ncall_dagger;               /* number of H^dagger products */
  int poison_dagger;              /* return NaN from the n-th H^dagger product on */
} system_t;

static void matvec(const double complex *v, double complex *out, void *ctx) {
  system_t *s = (system_t *)ctx;
  int i, j;
  s->ncall++;
  for (i = 0; i < NDIM; i++) {
    out[i] = 0.0;
    for (j = 0; j < NDIM; j++) out[i] += s->h[i][j] * v[j];
  }
  if (s->poison > 0 && s->ncall >= s->poison) out[0] = NAN;
}

static void matvec_dagger(const double complex *v, double complex *out, void *ctx) {
  system_t *s = (system_t *)ctx;
  int i, j;
  for (i = 0; i < NDIM; i++) {
    out[i] = 0.0;
    for (j = 0; j < NDIM; j++) out[i] += conj(s->h[j][i]) * v[j];
  }
  s->ncall_dagger++;
  if (s->poison_dagger > 0 && s->ncall_dagger >= s->poison_dagger) out[0] = NAN;
}

/* r_l[i] = <left_i|v> */
static void project(const double complex *v, double complex *r_l, void *ctx) {
  system_t *s = (system_t *)ctx;
  int i, j;
  for (i = 0; i < NLEFT; i++) {
    r_l[i] = 0.0;
    for (j = 0; j < NDIM; j++) r_l[i] += conj(s->left[i][j]) * v[j];
  }
}

/* xref[k][i] = ((z_k - H)^-1 b)_i by Gaussian elimination with pivoting. */
static void reference(const system_t *s, const double complex *b,
                      const double complex *z, int nz,
                      double complex xref[][NDIM]) {
  static double complex a[NDIM][NDIM + 1];
  int k, i, j, c, piv;
  for (k = 0; k < nz; k++) {
    for (i = 0; i < NDIM; i++) {
      for (j = 0; j < NDIM; j++) a[i][j] = (i == j ? z[k] : 0.0) - s->h[i][j];
      a[i][NDIM] = b[i];
    }
    for (c = 0; c < NDIM; c++) {
      piv = c;
      for (i = c + 1; i < NDIM; i++)
        if (cabs(a[i][c]) > cabs(a[piv][c])) piv = i;
      for (j = 0; j <= NDIM; j++) {
        double complex t = a[c][j];
        a[c][j] = a[piv][j];
        a[piv][j] = t;
      }
      for (i = c + 1; i < NDIM; i++) {
        double complex f = a[i][c] / a[c][c];
        for (j = c; j <= NDIM; j++) a[i][j] -= f * a[c][j];
      }
    }
    for (i = NDIM - 1; i >= 0; i--) {
      double complex t = a[i][NDIM];
      for (j = i + 1; j < NDIM; j++) t -= a[i][j] * xref[k][j];
      xref[k][i] = t / a[i][i];
    }
  }
}

/* max |x - reference| for the first-nl-components projection */
static double err_first(const double complex *x, int nl, int nz,
                        double complex xref[][NDIM]) {
  double e = 0.0;
  int i, k;
  for (k = 0; k < nz; k++)
    for (i = 0; i < nl; i++)
      e = worst(e, cabs(x[i + nl * k] - xref[k][i]));
  return e;
}

/* max |x - left^dagger reference| */
static double err_left(const system_t *s, const double complex *x, int nz,
                       double complex xref[][NDIM]) {
  double e = 0.0;
  int i, j, k;
  for (k = 0; k < nz; k++)
    for (i = 0; i < NLEFT; i++) {
      double complex t = 0.0;
      for (j = 0; j < NDIM; j++) t += conj(s->left[i][j]) * xref[k][j];
      e = worst(e, cabs(x[i + NLEFT * k] - t));
    }
  return e;
}

static komega_bicg_problem make_problem(system_t *s, const double complex *z,
                                        int nz, int nl, int itermax) {
  komega_bicg_problem p = {0};
  p.ndim = NDIM;
  p.nl = nl;
  p.nz = nz;
  p.z = z;
  p.itermax = itermax;
  p.threshold = 1e-12;
  p.matvec = matvec;
  p.matvec_dagger = matvec_dagger;
  p.ctx = s;
  return p;
}

/* Use the projection callback, and with it (in the MPI build of this test)
 * the communicator: the default projection is refused with a communicator. */
static void use_projection(komega_bicg_problem *p) {
  p->project = project;
#ifdef KOMEGA_TEST_MPI
  komega_bicg_set_comm(p, MPI_COMM_WORLD);
#endif
}

int main(int argc, char **argv) {
  static system_t s;
  static double complex xref[NZ][NDIM], xref2[3][NDIM];
  double complex b[NDIM], z[NZ], z2[3];
  double complex x[NDIM * NZ];
  double res[NZ], e;
  komega_bicg_problem p;
  komega_bicg_state st = {0}, st_short = {0}, st_nan = {0};
  int i, j, code, iter, iter1;

#ifdef KOMEGA_TEST_MPI
  MPI_Init(&argc, &argv);
#else
  (void)argc;
  (void)argv;
#endif

  /* Non-Hermitian H: real diagonal in [0.5, 2] plus a general complex part. */
  for (i = 0; i < NDIM; i++) {
    for (j = 0; j < NDIM; j++) s.h[i][j] = 0.05 * (rnd() + I * rnd());
    s.h[i][i] += 1.25 + 0.75 * rnd();
    b[i] = rnd() + I * rnd();
  }
  for (i = 0; i < NLEFT; i++)
    for (j = 0; j < NDIM; j++) s.left[i][j] = rnd() + I * rnd();
  for (i = 0; i < NZ; i++) z[i] = (-1.0 + 1.0 * i) + 0.5 * I;
  z2[0] = 0.3 + 0.4 * I;
  z2[1] = 3.5 - 0.6 * I;
  z2[2] = -2.0 + 1.0 * I;
  reference(&s, b, z, NZ, xref);
  reference(&s, b, z2, 3, xref2);

  printf("status messages\n");
  for (i = KOMEGA_ERR_NOMEM; i <= KOMEGA_NONFINITE; i++) {
    CHECK(komega_status_message(i) != NULL, "no message for %d", i);
    CHECK(strcmp(komega_status_message(i), "unknown status code") != 0,
          "code %d has no message", i);
    for (j = KOMEGA_ERR_NOMEM; j < i; j++)
      CHECK(strcmp(komega_status_message(i), komega_status_message(j)) != 0,
            "codes %d and %d share a message", i, j);
  }
  CHECK(strcmp(komega_status_message(99), "unknown status code") == 0, "code 99");

  printf("full solution (nl = ndim, default projection)\n");
  p = make_problem(&s, z, NZ, NDIM, 200);
  s.ncall = 0;
  code = komega_bicg_solve(&p, b, x, NULL, res, &iter);
  e = err_first(x, NDIM, NZ, xref);
  printf("  code %d (%s), %d iterations, max error %.3e\n", code,
         komega_status_message(code), iter, e);
  CHECK(code == KOMEGA_CONVERGED, "code %d", code);
  CHECK(iter > 0 && iter == s.ncall, "iter %d, H products %d", iter, s.ncall);
  CHECK(e < TOL, "error %.3e", e);
  for (i = 0; i < NZ; i++)
    CHECK(res[i] >= 0.0 && res[i] < 1e-8, "residual[%d] = %.3e", i, res[i]);

  printf("first nl components (nl = 3)\n");
  p = make_problem(&s, z, NZ, 3, 200);
  code = komega_bicg_solve(&p, b, x, NULL, NULL, NULL);
  e = err_first(x, 3, NZ, xref);
  CHECK(code == KOMEGA_CONVERGED, "code %d", code);
  CHECK(e < TOL, "error %.3e", e);

  printf("projection callback (nl = %d left vectors), saving the state\n", NLEFT);
  p = make_problem(&s, z, NZ, NLEFT, 200);
  use_projection(&p);
  code = komega_bicg_solve(&p, b, x, &st, NULL, &iter);
  e = err_left(&s, x, NZ, xref);
  printf("  code %d, %d iterations, max error %.3e\n", code, iter, e);
  CHECK(code == KOMEGA_CONVERGED, "code %d", code);
  CHECK(e < TOL, "error %.3e", e);
  CHECK(st.iter == iter && st.nl == NLEFT && st.ndim == NDIM,
        "state iter %d nl %d ndim %ld", st.iter, st.nl, st.ndim);

  printf("recalc at new shifts from the converged state (no H product)\n");
  p = make_problem(&s, z2, 3, NLEFT, 1);
  s.ncall = 0;
  memset(x, 0, sizeof(x));
  code = komega_bicg_recalc(&p, &st, x, res);
  e = err_left(&s, x, 3, xref2);
  printf("  code %d, max error %.3e\n", code, e);
  CHECK(code == KOMEGA_CONVERGED, "code %d", code);
  CHECK(s.ncall == 0, "%d H products", s.ncall);
  CHECK(e < TOL, "error %.3e", e);

  printf("itermax reached, then resumed (nl = %d)\n", NLEFT);
  p = make_problem(&s, z, NZ, NLEFT, 5);
  use_projection(&p);
  code = komega_bicg_solve(&p, b, x, &st_short, NULL, &iter1);
  CHECK(code == KOMEGA_ITERMAX, "code %d", code);
  CHECK(iter1 == 5 && st_short.iter == 5, "iter %d, state %d", iter1, st_short.iter);
  CHECK(err_left(&s, x, NZ, xref) > TOL, "5 iterations cannot be enough");

  /* recalc from the short history must not claim convergence */
  code = komega_bicg_recalc(&p, &st_short, x, NULL);
  CHECK(code == KOMEGA_ITERMAX, "recalc from 5 iterations: code %d", code);

  p.itermax = 200;
  s.ncall = 0;
  code = komega_bicg_solve(&p, NULL, x, &st_short, NULL, &iter);
  e = err_left(&s, x, NZ, xref);
  printf("  code %d, %d iterations in total, max error %.3e\n", code, iter, e);
  CHECK(code == KOMEGA_CONVERGED, "code %d", code);
  CHECK(iter == iter1 + s.ncall, "iter %d != %d + %d", iter, iter1, s.ncall);
  CHECK(st_short.iter == iter, "state iter %d", st_short.iter);
  CHECK(e < TOL, "error %.3e", e);

  printf("resuming an already converged run does no H product\n");
  s.ncall = 0;
  code = komega_bicg_solve(&p, NULL, x, &st_short, NULL, &iter);
  e = err_left(&s, x, NZ, xref);
  CHECK(code == KOMEGA_CONVERGED, "code %d", code);
  CHECK(s.ncall == 0, "%d H products", s.ncall);
  CHECK(e < TOL, "error %.3e", e);

  printf("non-finite guard\n");
  p = make_problem(&s, z, NZ, NLEFT, 200);
  use_projection(&p);
  s.ncall = 0;
  s.poison = 3;
  code = komega_bicg_solve(&p, b, x, &st_nan, NULL, &iter);
  s.poison = 0;
  printf("  code %d (%s) after %d iterations\n", code, komega_status_message(code),
         iter);
  CHECK(code == KOMEGA_NONFINITE, "code %d", code);
  CHECK(iter < 10, "stopped late: %d iterations", iter);
  CHECK(st_nan.iter == 0 && st_nan.v2 == NULL, "state was written");

  printf("NaN from the first H product: no residual is known\n");
  p = make_problem(&s, z, NZ, NLEFT, 200);
  use_projection(&p);
  s.ncall = 0;
  s.poison = 1;
  for (i = 0; i < NZ; i++) res[i] = -7.0;
  code = komega_bicg_solve(&p, b, x, NULL, res, &iter);
  s.poison = 0;
  printf("  code %d after %d iteration(s), residual[0] = %g\n", code, iter, res[0]);
  CHECK(code == KOMEGA_NONFINITE && iter == 1, "code %d, iter %d", code, iter);
  /* Not zero and not the residual of the converged solve above. */
  for (i = 0; i < NZ; i++)
    CHECK(res[i] == DBL_MAX, "residual[%d] = %g", i, res[i]);

  printf("NaN from the H^dagger product in the converging iteration\n");
  p = make_problem(&s, z, NZ, NLEFT, 200);
  use_projection(&p);
  code = komega_bicg_solve(&p, b, x, NULL, NULL, &iter);
  CHECK(code == KOMEGA_CONVERGED, "clean run: code %d", code);
  s.ncall_dagger = 0;
  s.poison_dagger = iter;         /* only the last product is poisoned */
  code = komega_bicg_solve(&p, b, x, &st_nan, NULL, &i);
  s.poison_dagger = 0;
  printf("  clean run %d iterations; poisoned: code %d after %d\n", iter, code, i);
  CHECK(code == KOMEGA_NONFINITE, "code %d", code);
  CHECK(st_nan.iter == 0 && st_nan.v2 == NULL, "state was written");

  printf("argument checks\n");
  p = make_problem(&s, z, NZ, NDIM, 200);
  p.ndim = (long)INT_MAX + 1L;
  if (p.ndim > 0) /* long is 64 bit */
    CHECK(komega_bicg_solve(&p, b, x, NULL, NULL, NULL) == KOMEGA_ERR_ARG, "ndim");
  p = make_problem(&s, z, NZ, NDIM, 200);
  p.matvec_dagger = NULL;
  CHECK(komega_bicg_solve(&p, b, x, NULL, NULL, NULL) == KOMEGA_ERR_ARG, "matvec");
  p = make_problem(&s, z, NZ, NDIM + 1, 200);
  CHECK(komega_bicg_solve(&p, b, x, NULL, NULL, NULL) == KOMEGA_ERR_ARG, "nl > ndim");
  p = make_problem(&s, z, NZ, NDIM, 0);
  CHECK(komega_bicg_solve(&p, b, x, NULL, NULL, NULL) == KOMEGA_ERR_ARG, "itermax");
  p = make_problem(&s, z, NZ, NDIM, 200);
  CHECK(komega_bicg_solve(&p, NULL, x, NULL, NULL, NULL) == KOMEGA_ERR_ARG, "rhs");
  /* state of a run with a different nl */
  CHECK(komega_bicg_solve(&p, NULL, x, &st, NULL, NULL) == KOMEGA_ERR_ARG, "nl");
  CHECK(komega_bicg_recalc(&p, &st, x, NULL) == KOMEGA_ERR_ARG, "recalc nl");

  /* incomplete restart data (e.g. only the sizes were read back) */
  {
    komega_bicg_state bad = {0};
    bad.ndim = NDIM;
    bad.nl = NDIM;
    bad.iter = 3;
    CHECK(komega_bicg_solve(&p, NULL, x, &bad, NULL, NULL) == KOMEGA_ERR_ARG,
          "solve with incomplete state");
    CHECK(komega_bicg_recalc(&p, &bad, x, NULL) == KOMEGA_ERR_ARG,
          "recalc with incomplete state");
    CHECK(komega_bicg_recalc(&p, NULL, x, NULL) == KOMEGA_ERR_ARG, "recalc NULL");
  }
  /* a communicator needs a projection callback */
  p = make_problem(&s, z, NZ, NDIM, 200);
#ifdef KOMEGA_TEST_MPI
  komega_bicg_set_comm(&p, MPI_COMM_WORLD);
#else
  p.has_comm = 1;   /* the handle is not used without <mpi.h> */
#endif
  CHECK(komega_bicg_solve(&p, b, x, NULL, NULL, NULL) == KOMEGA_ERR_ARG,
        "comm without project");
  /* nl * iter too large for the allocation */
  {
    komega_bicg_state big = {0};
    CHECK(komega_bicg_state_alloc(&big, 0, INT_MAX, INT_MAX) != KOMEGA_CONVERGED ||
          sizeof(size_t) > 4, "state_alloc overflow");
    komega_bicg_state_free(&big);
  }

  /* the library must be usable again after all of the above */
  p = make_problem(&s, z, NZ, NDIM, 200);
  code = komega_bicg_solve(&p, b, x, NULL, NULL, NULL);
  CHECK(code == KOMEGA_CONVERGED && err_first(x, NDIM, NZ, xref) < TOL,
        "final solve: code %d", code);

  komega_bicg_state_free(&st);
  komega_bicg_state_free(&st_short);
  CHECK(st.alpha == NULL && st.iter == 0, "state not cleared");

#ifdef KOMEGA_TEST_MPI
  MPI_Finalize();
#endif
  if (nfail > 0) {
    printf("test_wrap: %d check(s) FAILED\n", nfail);
    return 1;
  }
  printf("test_wrap: all checks passed\n");
  return 0;
}
