/*
 * ISSP Math Library - A library for solving linear systems in materials science
 * Copyright (C) 2016 Mitsuaki Kawamura
 *
 * Tests of the Krylov-subspace time evolution komega_expm_init /
 * komega_expm_update and of komega_expm_wrap.h (libkomega_expm; run by
 * "make check", see run_tests.sh).
 *
 * The matrix is H = P S D S P^dagger with the sine transform S (orthogonal),
 * a diagonal matrix of phases P and given eigenvalues D, so that
 * exp(c H) psi is known exactly for a dense complex Hermitian H with an
 * arbitrary spectrum.
 *
 *  1. Real time, imaginary time and a general coefficient, for several
 *     lengths of the interval and Krylov dimensions: error against the exact
 *     result within the tolerance and within the estimate; norm.
 *  2. Invariant subspaces (lucky breakdown): exact after as many products as
 *     the subspace has dimensions.
 *  3. H, the interval and the vector scaled by 1e200 and 1e-200.
 *  4. itermax: the state at the part of the interval which was done, and its
 *     continuation.
 *  5. Failures: non-Hermitian H, NaN, overflow of the result, a product
 *     |coef| |H| which is too large, invalid arguments, calls out of order.
 *  6. An evolution while a shifted solver is active, and two interleaved.
 *
 * Build as an MPI program (single process) with -DKOMEGA_TEST_MPI when the
 * library was built with -D__MPI.
 */
#ifdef KOMEGA_TEST_MPI
#include <mpi.h>
#endif
#include <complex.h>
#include <limits.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "komega_expm_wrap.h"

#define PI 3.14159265358979323846
#define N 48

static int nfail = 0;
static int *comm_ptr = NULL;

static void check(const char *name, int ok, double err) {
  if (!ok) nfail++;
  printf("%s %s (%.1e)\n", ok ? "ok    " : "FAILED", name, err);
  fflush(stdout);
}

static unsigned long lcg_state = 12345;
static double lcg(void) {
  lcg_state = (lcg_state * 1103515245UL + 12345UL) % 2147483648UL;
  return (double)lcg_state / 2147483648.0;
}

/* --- the model --------------------------------------------------------- */

typedef struct {
  int n;
  double eig[N];             /* eigenvalues */
  double complex u[N][N];    /* eigenvectors in the columns */
  double complex h[N][N];
  double scale;              /* H is scale * h */
  int ncall;
  int poison;                /* NaN from the n-th product on */
  int nonherm;               /* add a non-Hermitian element */
} model_t;

static void model_init(model_t *m, int n, const double *eig) {
  int i, j, k;
  m->n = n;
  m->scale = 1.0;
  m->ncall = 0;
  m->poison = 0;
  m->nonherm = 0;
  for (k = 0; k < n; ++k) m->eig[k] = eig[k];
  for (i = 0; i < n; ++i)
    for (k = 0; k < n; ++k)
      m->u[i][k] = cexp(I * 0.7 * i * i) * sqrt(2.0 / (n + 1)) *
                   sin((i + 1) * (k + 1) * PI / (n + 1));
  for (i = 0; i < n; ++i)
    for (j = 0; j < n; ++j) {
      double complex s = 0.0;
      for (k = 0; k < n; ++k) s += m->u[i][k] * eig[k] * conj(m->u[j][k]);
      m->h[i][j] = s;
    }
}

static void matvec(const double complex *v, double complex *out, void *ctx) {
  model_t *m = (model_t *)ctx;
  int i, j;
  for (i = 0; i < m->n; ++i) {
    double complex s = 0.0;
    for (j = 0; j < m->n; ++j) s += m->h[i][j] * v[j];
    out[i] = m->scale * s;
  }
  if (m->nonherm) out[0] += m->scale * 0.3 * v[m->n - 1];
  m->ncall++;
  if (m->poison > 0 && m->ncall >= m->poison) out[1] = NAN;
}

/* out = exp(c * scale * h) psi */
static void exact(const model_t *m, double complex c, const double complex *psi,
                  double complex *out) {
  int i, k;
  double complex a[N];
  for (k = 0; k < m->n; ++k) {
    double complex s = 0.0;
    for (i = 0; i < m->n; ++i) s += conj(m->u[i][k]) * psi[i];
    a[k] = cexp((c * m->scale) * m->eig[k]) * s;
  }
  for (i = 0; i < m->n; ++i) {
    double complex s = 0.0;
    for (k = 0; k < m->n; ++k) s += m->u[i][k] * a[k];
    out[i] = s;
  }
}

static double norm(int n, const double complex *x) {
  double big = 0.0, s = 0.0;
  int i;
  for (i = 0; i < n; ++i) big = fmax(big, cabs(x[i]));
  if (!(big > 0.0) || !isfinite(big)) return big;
  for (i = 0; i < n; ++i) s += creal((x[i] / big) * conj(x[i] / big));
  return big * sqrt(s);
}

/* |x - y| / |y| */
static double reldiff(int n, const double complex *x, const double complex *y) {
  double big = 0.0, s = 0.0, t = 0.0;
  int i;
  for (i = 0; i < n; ++i) big = fmax(big, cabs(y[i]));
  if (!(big > 0.0)) return norm(n, x);
  for (i = 0; i < n; ++i) {
    s += creal(((x[i] - y[i]) / big) * conj((x[i] - y[i]) / big));
    t += creal((y[i] / big) * conj(y[i] / big));
  }
  if (!isfinite(s)) return INFINITY;
  return sqrt(s / t);
}

static void random_vector(int n, double complex *psi) {
  int i;
  for (i = 0; i < n; ++i) psi[i] = (lcg() - 0.5) + I * (lcg() - 0.5);
}

static komega_expm_problem problem(model_t *m, int mmax, int itermax, double tol) {
  komega_expm_problem p = {0};
  p.ndim = m->n;
  p.mmax = mmax;
  p.itermax = itermax;
  p.tol = tol;
  p.matvec = matvec;
  p.ctx = m;
  if (comm_ptr) {
    p.has_comm = 1;
    p.comm = *comm_ptr;
  }
  return p;
}

/* --- 1. accuracy ------------------------------------------------------- */

static void test_accuracy(model_t *m) {
  static const double complex coefs[] = {-0.1 * I, -3.0 * I, -40.0 * I, 25.0 * I,
                                         -0.5, -6.0, 2.0, -1.0 - 2.0 * I, 0.5 + 7.0 * I};
  static const int mmaxs[] = {4, 12, 30, 60};
  static const double tols[] = {1e-6, 1e-11};
  double complex psi0[N], psi[N], ref[N];
  char name[160];
  size_t ic, im, it;
  int nsub_max = 0;
  random_vector(m->n, psi0);
  for (ic = 0; ic < sizeof(coefs) / sizeof(coefs[0]); ++ic)
    for (im = 0; im < sizeof(mmaxs) / sizeof(mmaxs[0]); ++im)
      for (it = 0; it < sizeof(tols) / sizeof(tols[0]); ++it) {
        komega_expm_problem p = problem(m, mmaxs[im], 100000, tols[it]);
        /* (a tight tolerance in four dimensions takes too many products) */
        if (mmaxs[im] == 4 && it > 0) continue;
        komega_expm_result res;
        double err, dn;
        int code;
        memcpy(psi, psi0, sizeof(psi0));
        m->ncall = 0;
        code = komega_expm_apply(&p, coefs[ic], psi, &res);
        exact(m, coefs[ic], psi0, ref);
        err = reldiff(m->n, psi, ref);
        snprintf(name, sizeof(name),
                 "coef (%g,%g) mmax %d tol %.0e: %d products, %d sub-steps, estimate %.1e",
                 creal(coefs[ic]), cimag(coefs[ic]), mmaxs[im], tols[it], res.nprod,
                 res.nstep, res.error);
        /* within the tolerance and within the estimate, up to rounding errors */
        check(name,
              code == 0 && res.done == 1.0 && res.nprod == m->ncall &&
                  res.error <= tols[it] && err <= tols[it] + 1e-12 &&
                  err <= 2.0 * res.error + 1e-12,
              err);
        if (res.nstep > nsub_max) nsub_max = res.nstep;
        if (creal(coefs[ic]) == 0.0) {
          dn = fabs(norm(m->n, psi) / norm(m->n, psi0) - 1.0);
          if (!(dn < 1e-13)) check("  norm is conserved in real time", 0, dn);
        }
      }
  check("some of the cases above needed several sub-steps", nsub_max >= 5,
        (double)nsub_max);
}

/* --- 2. invariant subspaces ------------------------------------------- */

static void test_invariant(model_t *m) {
  double complex psi0[N], psi[N], ref[N];
  komega_expm_problem p = problem(m, 20, 1000, 1e-10);
  komega_expm_result res;
  int i, code;
  double complex c = -5.0 * I;

  for (i = 0; i < m->n; ++i) psi0[i] = (2.0 - I) * m->u[i][7];
  memcpy(psi, psi0, sizeof(psi0));
  code = komega_expm_apply(&p, c, psi, &res);
  exact(m, c, psi0, ref);
  check("eigenvector: one product, one sub-step",
        code == 0 && res.nprod == 1 && res.nstep == 1 && reldiff(m->n, psi, ref) < 1e-13,
        reldiff(m->n, psi, ref));

  for (i = 0; i < m->n; ++i)
    psi0[i] = m->u[i][3] + (0.5 + I) * m->u[i][20] - 2.0 * m->u[i][41];
  memcpy(psi, psi0, sizeof(psi0));
  code = komega_expm_apply(&p, c, psi, &res);
  exact(m, c, psi0, ref);
  /* the residual of the three-dimensional subspace is a rounding error, not
   * zero: it ends there because the estimate is far below the tolerance */
  check("three eigenvectors: three products",
        code == 0 && res.nprod == 3 && reldiff(m->n, psi, ref) < 1e-12,
        reldiff(m->n, psi, ref));

  /* With a residual which is a rounding error instead of zero, a long
   * interval is not taken in one sub-step (the estimate grows with it) ... */
  c = -1e6 * I;
  memcpy(psi, psi0, sizeof(psi0));
  code = komega_expm_apply(&p, c, psi, &res);
  exact(m, res.done * c, psi0, ref);
  check("three eigenvectors, coef = -1e6 i: not finished in three products",
        res.nprod > 3 && (code == 0 || code == KOMEGA_EXPM_ITERMAX) &&
            reldiff(m->n, psi, ref) < 1e-8, reldiff(m->n, psi, ref));

  /* ... but with an exactly invariant subspace it is: the 2x2 block of a
   * matrix whose products are exact in floating point. */
  {
    static model_t m4;
    double e4[4] = {0.0, 0.0, 0.0, 0.0};
    double complex q0[4] = {3.0, 0.0, 0.0, 0.0}, q[4], r4[4];
    double t = 1e6 + 0.25;
    komega_expm_problem p4;
    int k, l;
    model_init(&m4, 4, e4);
    for (k = 0; k < 4; ++k)
      for (l = 0; l < 4; ++l) m4.h[k][l] = 0.0;
    m4.h[0][1] = m4.h[1][0] = 1.0; /* eigenvalues 1 and -1 */
    m4.h[2][2] = 0.5;
    m4.h[3][3] = -2.0;
    p4 = problem(&m4, 20, 1000, 1e-10);
    memcpy(q, q0, sizeof(q0));
    code = komega_expm_apply(&p4, -I * t, q, &res);
    r4[0] = 3.0 * cos(t);
    r4[1] = -3.0 * I * sin(t);
    r4[2] = r4[3] = 0.0;
    check("exactly invariant plane, coef = -1e6 i: two products, one sub-step",
          code == 0 && res.nprod == 2 && res.nstep == 1 && res.error == 0.0 &&
              reldiff(4, q, r4) < 1e-9, reldiff(4, q, r4));
    q[0] = q[1] = q[3] = 0.0;
    q[2] = 1.0 + I;
    code = komega_expm_apply(&p4, -1e9, q, &res);
    check("basis vector of a diagonal block, coef = -1e9: one product",
          code == 0 && res.nprod == 1 && q[0] == 0.0 && q[2] == 0.0, cabs(q[2]));
    q[2] = 0.0;
    q[3] = 1.0 + I;
    code = komega_expm_apply(&p4, -1e9, q, &res);
    check("the same with a growing exponential: overflow", code == KOMEGA_EXPM_NONFINITE,
          (double)code);
  }

  /* zero vector and zero coefficient: nothing to do */
  for (i = 0; i < m->n; ++i) psi[i] = 0.0;
  code = komega_expm_apply(&p, c, psi, &res);
  check("zero vector", code == 0 && res.nprod == 0 && res.done == 1.0 &&
        norm(m->n, psi) == 0.0, 0.0);
  random_vector(m->n, psi0);
  memcpy(psi, psi0, sizeof(psi0));
  code = komega_expm_apply(&p, 0.0, psi, &res);
  check("coef = 0", code == 0 && res.nprod == 0 && res.done == 1.0 &&
        reldiff(m->n, psi, psi0) == 0.0, 0.0);
}

/* --- 3. scales --------------------------------------------------------- */

static void test_scales(model_t *m) {
  static const double hs[] = {1e200, 1e-200, 1.0, 1.0, 1e150};
  static const double vs[] = {1.0, 1.0, 1e200, 1e-200, 1e-250};
  double complex psi0[N], psi1[N], psi[N], ref[N];
  char name[120];
  size_t k;
  int i;
  random_vector(m->n, psi0);
  for (k = 0; k < sizeof(hs) / sizeof(hs[0]); ++k) {
    komega_expm_problem p = problem(m, 12, 100000, 1e-10);
    komega_expm_result res, res1;
    double complex c = -7.0 * I;
    double err;
    int code, code1;
    /* the reference run with the scales one */
    m->scale = 1.0;
    memcpy(psi, psi0, sizeof(psi0));
    code1 = komega_expm_apply(&p, c, psi, &res1);
    m->scale = hs[k];
    for (i = 0; i < m->n; ++i) psi1[i] = vs[k] * psi0[i];
    memcpy(psi, psi1, sizeof(psi1));
    code = komega_expm_apply(&p, c / hs[k], psi, &res);
    exact(m, c / hs[k], psi1, ref);
    err = reldiff(m->n, psi, ref);
    snprintf(name, sizeof(name), "H times %.0e, interval over it, vector times %.0e",
             hs[k], vs[k]);
    /* the same number of products and sub-steps as without the scales */
    check(name, code == 0 && code1 == 0 && err < 1e-10 && res.nprod == res1.nprod &&
          res.nstep == res1.nstep, err);
  }
  m->scale = 1.0;
}

/* --- 4. itermax -------------------------------------------------------- */

static void test_itermax(model_t *m) {
  double complex psi0[N], psi[N], ref[N];
  komega_expm_problem p = problem(m, 8, 30, 1e-10);
  komega_expm_result res, res2;
  double complex c = -30.0 * I;
  int code, n1;

  random_vector(m->n, psi0);
  memcpy(psi, psi0, sizeof(psi0));
  code = komega_expm_apply(&p, c, psi, &res);
  exact(m, res.done * c, psi0, ref);
  check("itermax: the state at the part which was done",
        code == KOMEGA_EXPM_ITERMAX && res.nprod == 30 && res.done > 0.0 &&
            res.done < 1.0 && reldiff(m->n, psi, ref) < 1e-10,
        reldiff(m->n, psi, ref));
  n1 = res.nprod;
  p.itermax = 100000;
  code = komega_expm_apply(&p, (1.0 - res.done) * c, psi, &res2);
  exact(m, c, psi0, ref);
  check("itermax: continued to the end", code == 0 && n1 + res2.nprod > 30 &&
        reldiff(m->n, psi, ref) < 1e-10, reldiff(m->n, psi, ref));

  /* one product only: nothing can be done unless it is exact */
  p.itermax = 1;
  memcpy(psi, psi0, sizeof(psi0));
  code = komega_expm_apply(&p, c, psi, &res);
  check("itermax = 1: nothing done, vector unchanged",
        code == KOMEGA_EXPM_ITERMAX && res.nprod == 1 && res.done == 0.0 &&
            reldiff(m->n, psi, psi0) < 1e-15,
        reldiff(m->n, psi, psi0));
}

/* --- 5. failures ------------------------------------------------------- */

static void test_failures(model_t *m) {
  double complex psi0[N], psi[N], ref[N];
  komega_expm_problem p = problem(m, 8, 100000, 1e-10);
  komega_expm_result res;
  double complex c = -30.0 * I;
  int code, i;

  random_vector(m->n, psi0);

  m->nonherm = 1;
  memcpy(psi, psi0, sizeof(psi0));
  code = komega_expm_apply(&p, c, psi, &res);
  check("non-Hermitian H", code == KOMEGA_EXPM_NOT_HERMITIAN && res.done == 0.0 &&
        reldiff(m->n, psi, psi0) < 1e-15, (double)code);
  m->nonherm = 0;

  /* NaN in the first product, and after some sub-steps */
  m->ncall = 0;
  m->poison = 1;
  memcpy(psi, psi0, sizeof(psi0));
  code = komega_expm_apply(&p, c, psi, &res);
  check("NaN in the first product: vector unchanged",
        code == KOMEGA_EXPM_NONFINITE && res.nprod == 1 && res.done == 0.0 &&
            reldiff(m->n, psi, psi0) < 1e-15, (double)code);
  m->ncall = 0;
  m->poison = 21;
  memcpy(psi, psi0, sizeof(psi0));
  code = komega_expm_apply(&p, c, psi, &res);
  exact(m, res.done * c, psi0, ref);
  check("NaN in the 21st product: the state at the last sub-step",
        code == KOMEGA_EXPM_NONFINITE && res.nprod == 21 && res.done > 0.0 &&
            res.done < 1.0 && res.nstep >= 1 && reldiff(m->n, psi, ref) < 1e-10,
        reldiff(m->n, psi, ref));
  m->poison = 0;

  /* NaN and Inf in the vector */
  memcpy(psi, psi0, sizeof(psi0));
  psi[5] = NAN;
  code = komega_expm_apply(&p, c, psi, &res);
  check("NaN in the vector", code == KOMEGA_EXPM_NONFINITE && res.nprod == 0, (double)code);
  memcpy(psi, psi0, sizeof(psi0));
  psi[5] = INFINITY;
  code = komega_expm_apply(&p, c, psi, &res);
  check("Inf in the vector", code == KOMEGA_EXPM_NONFINITE && res.nprod == 0, (double)code);
  /* a vector of zeros and one NaN must not be taken for the zero vector */
  for (i = 0; i < m->n; ++i) psi[i] = 0.0;
  psi[m->n - 1] = NAN;
  code = komega_expm_apply(&p, c, psi, &res);
  check("zeros and one NaN in the vector", code == KOMEGA_EXPM_NONFINITE, (double)code);

  /* the result overflows / underflows (imaginary time) */
  for (i = 0; i < m->n; ++i) psi0[i] = m->u[i][m->n - 1]; /* eigenvalue eig[n-1] */
  memcpy(psi, psi0, sizeof(psi0));
  code = komega_expm_apply(&p, 800.0 / m->eig[m->n - 1], psi, &res);
  check("exp(800): the result overflows", code == KOMEGA_EXPM_NONFINITE, (double)code);
  memcpy(psi, psi0, sizeof(psi0));
  code = komega_expm_apply(&p, 600.0 / m->eig[m->n - 1], psi, &res);
  exact(m, 600.0 / m->eig[m->n - 1], psi0, ref);
  check("exp(600): finite", code == 0 && reldiff(m->n, psi, ref) < 1e-10,
        reldiff(m->n, psi, ref));
  memcpy(psi, psi0, sizeof(psi0));
  code = komega_expm_apply(&p, -800.0 / m->eig[m->n - 1], psi, &res);
  check("exp(-800): the result underflows to zero", code == 0 &&
        norm(m->n, psi) < 1e-300, norm(m->n, psi));

  /* |coef| |H| far too large: stopped by itermax or because no step exists,
   * never "finished" */
  random_vector(m->n, psi0);
  p.itermax = 200;
  memcpy(psi, psi0, sizeof(psi0));
  code = komega_expm_apply(&p, -1e290 * I, psi, &res);
  check("coef = -1e290 i",
        (code == KOMEGA_EXPM_ITERMAX || code == KOMEGA_EXPM_NO_STEP) && res.done < 1e-200 &&
            isfinite(norm(m->n, psi)), (double)code);
  m->scale = 1e200;
  memcpy(psi, psi0, sizeof(psi0));
  code = komega_expm_apply(&p, -1e200 * I, psi, &res);
  check("coef = -1e200 i, H times 1e200",
        (code == KOMEGA_EXPM_ITERMAX || code == KOMEGA_EXPM_NO_STEP) && res.done < 1e-200 &&
            isfinite(norm(m->n, psi)), (double)code);
  m->scale = 1.0;
  p.itermax = 100000;

  /* invalid arguments (wrapper and library) */
  {
    komega_expm_problem q = p;
    memcpy(psi, psi0, sizeof(psi0));
    q.mmax = 1;
    check("mmax = 1", komega_expm_apply(&q, c, psi, &res) == KOMEGA_EXPM_ERR_ARG, 0.0);
    q = p; q.itermax = 0;
    check("itermax = 0", komega_expm_apply(&q, c, psi, &res) == KOMEGA_EXPM_ERR_ARG, 0.0);
    q = p; q.tol = 0.0;
    check("tol = 0", komega_expm_apply(&q, c, psi, &res) == KOMEGA_EXPM_ERR_ARG, 0.0);
    q = p; q.tol = NAN;
    check("tol = NaN", komega_expm_apply(&q, c, psi, &res) == KOMEGA_EXPM_ERR_ARG, 0.0);
    q = p; q.tol = INFINITY;
    check("tol = Inf", komega_expm_apply(&q, c, psi, &res) == KOMEGA_EXPM_ERR_ARG, 0.0);
    q = p; q.ndim = -1;
    check("ndim = -1", komega_expm_apply(&q, c, psi, &res) == KOMEGA_EXPM_ERR_ARG, 0.0);
    q = p; q.mmax = INT_MAX;
    check("mmax = INT_MAX", komega_expm_apply(&q, c, psi, &res) == KOMEGA_EXPM_ERR_ARG, 0.0);
    check("coef = NaN", komega_expm_apply(&p, NAN, psi, &res) == KOMEGA_EXPM_ERR_ARG, 0.0);
    check("coef = Inf i", komega_expm_apply(&p, I * INFINITY, psi, &res) == KOMEGA_EXPM_ERR_ARG, 0.0);
    check("arguments rejected: vector unchanged", reldiff(m->n, psi, psi0) == 0.0, 0.0);
  }
  /* the library itself */
  {
    int ndim = m->n, mmax = 4, itermax = 10, status[3], iwork[16], bad;
    double tol = 1e-8, est[2], rwork[2 * 4 + 16];
    double complex v[N], hv[N], basis[4 * N];
    bad = 1;
    komega_expm_init(&ndim, &bad, &itermax, &c, &tol, psi, v, basis, rwork, iwork, status, est, comm_ptr);
    check("library: mmax = 1", status[0] == 0 && status[1] == 2, 0.0);
    bad = INT_MAX;
    komega_expm_init(&ndim, &bad, &itermax, &c, &tol, psi, v, basis, rwork, iwork, status, est, comm_ptr);
    check("library: mmax = INT_MAX (2 mmax + 16 overflows)", status[0] == 0 && status[1] == 2, 0.0);
    bad = -1;
    komega_expm_init(&bad, &mmax, &itermax, &c, &tol, psi, v, basis, rwork, iwork, status, est, comm_ptr);
    check("library: ndim = -1", status[0] == 0 && status[1] == 2, 0.0);
    bad = 0;
    komega_expm_init(&ndim, &mmax, &bad, &c, &tol, psi, v, basis, rwork, iwork, status, est, comm_ptr);
    check("library: itermax = 0", status[0] == 0 && status[1] == 2, 0.0);
    /* update after a rejected init, and after the end */
    komega_expm_update(hv, v, psi, basis, rwork, iwork, status, est);
    check("library: update without a running evolution", status[0] == 0 && status[1] == 2, 0.0);
    memcpy(psi, psi0, sizeof(psi0));
    komega_expm_init(&ndim, &mmax, &itermax, &c, &tol, psi, v, basis, rwork, iwork, status, est, comm_ptr);
    while (status[0] > 0) {
      matvec(v, hv, m);
      komega_expm_update(hv, v, psi, basis, rwork, iwork, status, est);
    }
    bad = status[1];
    komega_expm_update(hv, v, psi, basis, rwork, iwork, status, est);
    check("library: update after the stop", bad == 1 && status[0] == 0 && status[1] == 2, 0.0);
  }
}

/* --- 6. together with a solver, and two at once ------------------------- */

static void test_coexist(model_t *m) {
  double complex psi0[N], psia[N], psib[N], ref[N];
  double complex va[N], vb[N], hv[N];
  double complex *basisa = malloc(sizeof(double complex) * N * 10);
  double complex *basisb = malloc(sizeof(double complex) * N * 6);
  double rworka[2 * 10 + 16], rworkb[2 * 6 + 16], esta[2], estb[2], tol = 1e-10;
  int iworka[16], iworkb[16], sta[3], stb[3];
  int ndim = m->n, ma = 10, mb = 6, itermax = 100000;
  double complex ca = -9.0 * I, cb = -2.0 + 3.0 * I;
  /* a shifted solver which stays active */
  int nl = 1, nz = 1, bitermax = 0;
  double complex x[1], z[1] = {5.0 + I};
  double thr = 1e-10;
  double erra, errb;

  komega_bicg_init(&ndim, &nl, &nz, x, z, &bitermax, &thr, comm_ptr);
  random_vector(m->n, psi0);
  memcpy(psia, psi0, sizeof(psi0));
  memcpy(psib, psi0, sizeof(psi0));
  komega_expm_init(&ndim, &ma, &itermax, &ca, &tol, psia, va, basisa, rworka, iworka, sta, esta, comm_ptr);
  komega_expm_init(&ndim, &mb, &itermax, &cb, &tol, psib, vb, basisb, rworkb, iworkb, stb, estb, comm_ptr);
  while (sta[0] > 0 || stb[0] > 0) {
    if (sta[0] > 0) {
      matvec(va, hv, m);
      komega_expm_update(hv, va, psia, basisa, rworka, iworka, sta, esta);
    }
    if (stb[0] > 0) {
      matvec(vb, hv, m);
      komega_expm_update(hv, vb, psib, basisb, rworkb, iworkb, stb, estb);
    }
  }
  komega_bicg_finalize();
  exact(m, ca, psi0, ref);
  erra = reldiff(m->n, psia, ref);
  exact(m, cb, psi0, ref);
  errb = reldiff(m->n, psib, ref);
  check("two interleaved evolutions while komega_bicg is active",
        sta[1] == 0 && stb[1] == 0 && erra < 1e-10 && errb < 1e-10, fmax(erra, errb));
  free(basisa);
  free(basisb);
}

/* --- 7. oscillating error: the estimate must not be fooled ------------- */

/* In two dimensions the last element of exp(s c T) e_1 is proportional to
 * sin(s |c| gap / 2), where gap is the distance of the two eigenvalues of T.
 * A quadrature with a fixed number of points (40 in an earlier version)
 * samples only the zeros of it when |c| gap / 80 is a multiple of pi, takes
 * the error for zero and returns "finished" with a wrong vector. Here such
 * coefficients, and others around them, are tried for several matrices and
 * Krylov dimensions: whenever the code is 0 the result must be accurate. */
static void test_oscillating_estimate(void) {
  static model_t m;
  static const double tols[] = {1e-6, 1e-10};
  static const double mult[] = {1.0, 2.0, 3.0, 0.5, 1.5, 0.999, 7.0};
  double eig[N], gap, beta, a1, a2, err, worst = 0.0;
  double complex psi0[N], psi[N], ref[N], w[N], w2[N];
  komega_expm_problem p;
  komega_expm_result res;
  int n, i, im, it, mmax, code, ncase = 0, nfinished = 0, npart = 0, nbad = 0, ph;
  char name[200];

  for (n = 3; n <= 6; n++) {
    if (n == 3) {
      /* H = [[0,1,0],[1,0,1],[0,1,0]] up to phases: T_2 has the eigenvalues +-1 */
      eig[0] = sqrt(2.0); eig[1] = 0.0; eig[2] = -sqrt(2.0);
    } else {
      for (i = 0; i < n; i++) eig[i] = 4.0 * lcg() - 2.0;
    }
    model_init(&m, n, eig);
    for (i = 0; i < n; i++) psi0[i] = 0.0;
    psi0[0] = 1.0;
    /* T_2 for this vector */
    matvec(psi0, w, &m);
    a1 = creal(w[0]);
    w[0] -= a1;
    beta = norm(n, w);
    for (i = 0; i < n; i++) w[i] /= beta;
    matvec(w, w2, &m);
    a2 = 0.0;
    for (i = 0; i < n; i++) a2 += creal(conj(w[i]) * w2[i]);
    gap = sqrt((a1 - a2) * (a1 - a2) + 4.0 * beta * beta);

    for (mmax = 2; mmax <= 6; mmax++)
      for (im = 0; im < 7; im++)
        for (ph = 0; ph < 3; ph++)
          for (it = 0; it < 2; it++) {
            double complex c = 80.0 * PI * mult[im] / gap *
                               (ph == 0 ? -I : (ph == 1 ? I : -I - 0.001));
            p = problem(&m, mmax, 300, tols[it]);
            memcpy(psi, psi0, sizeof(psi0));
            code = komega_expm_apply(&p, c, psi, &res);
            ncase++;
            if (code == 0) {
              nfinished++;
              exact(&m, c, psi0, ref);
              err = reldiff(n, psi, ref) / tols[it];
            } else {
              npart++;
              exact(&m, res.done * c, psi0, ref);
              err = (code == 1 ? reldiff(n, psi, ref) / tols[it] : 1e300);
            }
            if (err > worst) worst = err;
            if (!(err <= 10.0)) {
              nbad++;
              sprintf(name, "n %d mmax %d coef (%g,%g) tol %.0e: code %d, error / tol", n,
                      mmax, creal(c), cimag(c), tols[it], code);
              check(name, 0, err);
            }
          }
  }
  sprintf(name, "oscillating error: %d cases (%d finished, %d stopped at itermax), "
          "largest error / tol", ncase, nfinished, npart);
  check(name, nbad == 0 && nfinished > 0 && npart > 0, worst);

  /* the case of the report: 40 pi, eigenvalues of T_2 = +-1 */
  eig[0] = sqrt(2.0); eig[1] = 0.0; eig[2] = -sqrt(2.0);
  model_init(&m, 3, eig);
  for (i = 0; i < 3; i++) psi0[i] = 0.0;
  psi0[0] = 1.0;
  memcpy(psi, psi0, sizeof(psi0));
  p = problem(&m, 2, 1000, 1e-10);
  code = komega_expm_apply(&p, -40.0 * PI * I, psi, &res);
  exact(&m, res.done * (-40.0 * PI * I), psi0, ref);
  err = reldiff(3, psi, ref);
  check("3 sites, mmax 2, coef -40 pi i: not finished in 1000 products, state at the part done",
        code == KOMEGA_EXPM_ITERMAX && res.done < 0.5 && err < 1e-9, err);
}

/* --- 8. damaged work arrays --------------------------------------------- */

static void test_workspace(model_t *m) {
  enum { MM = 6 };
  int ndim = m->n, mmax = MM, itermax = 5000, status[3], st2[3], iwork[16], iw[16];
  double tol = 1e-10, est[2], est2[2], rwork[2 * MM + 16], rw[2 * MM + 16], err;
  double complex psi0[N], psi[N], v[N], hv[N], v2[N], hv2[N], psi2[N], ref[N];
  double complex *basis = malloc(sizeof(double complex) * N * MM);
  double complex c = -3.0 * I;
  /* {array (0 = iwork, 1 = rwork), index (C), kind, value}: kind 0 sets the
   * value, 1 adds it */
  static const struct { int arr, idx, kind; double val; const char *what; } dmg[] = {
    {0, 0, 0, 0, "mark"},
    {0, 1, 0, -1, "ndim < 0"}, {0, 1, 1, 1, "ndim changed"},
    {0, 2, 0, 1, "mmax = 1"}, {0, 2, 1, 1, "mmax changed"}, {0, 2, 0, INT_MAX, "mmax = INT_MAX"},
    {0, 3, 0, 0, "itermax = 0"}, {0, 3, 1, 1, "itermax changed"},
    {0, 4, 0, 0, "dimension = 0"}, {0, 4, 0, MM + 1, "dimension > mmax"},
    {0, 4, 0, -3, "dimension < 0"}, {0, 4, 0, MM, "dimension > products + 1"},
    {0, 5, 0, -1, "products < 0"}, {0, 5, 0, 5000, "products = itermax"},
    {0, 6, 0, -1, "sub-steps < 0"}, {0, 6, 0, 50, "sub-steps > products"},
    {0, 7, 0, 2, "communicator flag = 2"}, {0, 7, 0, -1, "communicator flag < 0"},
    {0, 8, 1, 1, "communicator changed"},
    {0, 9, 0, 0, "not running"}, {0, 9, 0, 2, "running flag = 2"},
    {1, 0, 0, -0.1, "part done < 0"}, {1, 0, 0, 1.0, "part done = 1"}, {1, 0, 0, NAN, "part done NaN"},
    {1, 1, 0, -1.0, "estimate < 0"}, {1, 1, 0, INFINITY, "estimate Inf"},
    {1, 2, 0, NAN, "Re coef NaN"}, {1, 3, 0, INFINITY, "Im coef Inf"}, {1, 3, 0, 0.0, "coef = 0"},
    {1, 4, 0, 0.0, "tol = 0"}, {1, 4, 0, NAN, "tol NaN"},
    {1, 5, 0, INFINITY, "log norm Inf"}, {1, 5, 0, NAN, "log norm NaN"},
    {1, 16, 0, NAN, "alpha(1) NaN"}, {1, 17, 0, INFINITY, "alpha(2) Inf"},
    {1, 16 + MM, 0, 0.0, "beta(1) = 0"}, {1, 16 + MM, 0, -1.0, "beta(1) < 0"},
    {1, 17 + MM, 0, NAN, "beta(2) NaN"},
  };
  size_t k;
  int nbad = 0, i;
  char name[100];

  random_vector(m->n, psi0);
  memcpy(psi, psi0, sizeof(psi0));
  komega_expm_init(&ndim, &mmax, &itermax, &c, &tol, psi, v, basis, rwork, iwork, status, est, comm_ptr);
  for (i = 0; i < 3 && status[0] > 0; i++) {
    matvec(v, hv, m);
    komega_expm_update(hv, v, psi, basis, rwork, iwork, status, est);
  }
  check("work arrays: three products done, dimension 4, running",
        status[0] == 4 && iwork[4] == 4 && iwork[9] == 1, (double)status[0]);
  matvec(v, hv, m);

  for (k = 0; k < sizeof(dmg) / sizeof(dmg[0]); k++) {
    memcpy(iw, iwork, sizeof(iwork));
    memcpy(rw, rwork, sizeof(rwork));
    memcpy(v2, v, sizeof(v));
    memcpy(hv2, hv, sizeof(hv));
    memcpy(psi2, psi, sizeof(psi));
    if (dmg[k].arr == 0)
      iw[dmg[k].idx] = (dmg[k].kind ? iw[dmg[k].idx] : 0) + (int)dmg[k].val;
    else
      rw[dmg[k].idx] = (dmg[k].kind ? rw[dmg[k].idx] : 0.0) + dmg[k].val;
    st2[0] = st2[1] = st2[2] = -99;
    komega_expm_update(hv2, v2, psi2, basis, rw, iw, st2, est2);
    if (!(st2[0] == 0 && st2[1] == 2 && memcmp(v2, v, sizeof(v)) == 0 &&
          memcmp(hv2, hv, sizeof(hv)) == 0)) {
      nbad++;
      sprintf(name, "work arrays: %s is rejected", dmg[k].what);
      check(name, 0, (double)st2[1]);
    }
  }
#ifndef KOMEGA_TEST_MPI
  memcpy(iw, iwork, sizeof(iwork));
  iw[7] = 1; /* a communicator in a library without MPI */
  komega_expm_update(hv, v, psi, basis, rwork, iw, st2, est2);
  if (!(st2[0] == 0 && st2[1] == 2)) nbad++;
#endif
  sprintf(name, "work arrays: %d kinds of damage are rejected, nothing is touched",
          (int)(sizeof(dmg) / sizeof(dmg[0])));
  check(name, nbad == 0, (double)nbad);

  /* the intact arrays still continue to the right result */
  komega_expm_update(hv, v, psi, basis, rwork, iwork, status, est);
  while (status[0] > 0) {
    matvec(v, hv, m);
    komega_expm_update(hv, v, psi, basis, rwork, iwork, status, est);
  }
  exact(m, c, psi0, ref);
  err = reldiff(m->n, psi, ref);
  check("work arrays: the undamaged evolution continues", status[1] == 0 && err < 1e-9, err);
  free(basis);
}

int main(int argc, char **argv) {
  static model_t m;
  double eig[N];
  int k;
#ifdef KOMEGA_TEST_MPI
  static int comm;
  MPI_Init(&argc, &argv);
  comm = (int)MPI_Comm_c2f(MPI_COMM_WORLD);
  comm_ptr = &comm;
#else
  (void)argc;
  (void)argv;
#endif
  for (k = 0; k < N; ++k) eig[k] = 4.0 * lcg() - 2.0;
  eig[N - 1] = 2.5;
  model_init(&m, N, eig);

  test_accuracy(&m);
  test_invariant(&m);
  test_scales(&m);
  test_itermax(&m);
  test_failures(&m);
  test_coexist(&m);
  test_oscillating_estimate();
  test_workspace(&m);

  if (nfail == 0)
    printf("test_expm: all checks passed\n");
  else
    printf("test_expm: %d checks FAILED\n", nfail);
#ifdef KOMEGA_TEST_MPI
  MPI_Finalize();
#endif
  return nfail == 0 ? 0 : 1;
}
