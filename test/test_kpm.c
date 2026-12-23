/*
 * ISSP Math Library - A library for solving linear systems in materials science
 * Copyright (C) 2016 Mitsuaki Kawamura
 *
 * Tests of the kernel polynomial method, komega_kpm_* (run by "make check",
 * see run_tests.sh). The matrix is diagonal, so that the exact moments
 * sum_i conj(l_i) r_i T_n(x_i) are known and the vectors can be distributed
 * over any number of processes without communication in the product.
 *
 *  1. Moments for two projection vectors against the exact ones; the same
 *     with H and the vectors multiplied by 1e200 or 1e-200.
 *  2. Doubling (l = r): the same moments from half the products.
 *  3. An eigenvalue outside [emin, emax] (status 2), NaN on one process only
 *     in r or in v_l (status 3 on all of them), invalid arguments, wrong
 *     order of the calls.
 *  4. Moments while komega_bicg is active: both results are right.
 *  5. komega_kpm_dos: its Chebyshev coefficients are g_n mu_n for the three
 *     kernels, the Jackson kernel gives a non-negative peak of the known
 *     width, zero outside the interval.
 *  6. komega_kpm_green: exact resolvent off the real axis and outside the
 *     interval, retarded branch on it (- Im g / pi = dos, sine coefficients
 *     of Re g), Lorentz kernel against the broadened exact one, end points.
 *  7. Small cases: a product H r which would underflow if r were not
 *     normalized before it; the factors of the Lorentz kernel from
 *     lambda = 1e-20 to 800; and an eigenvalue outside the interval with a
 *     small weight, which spoils a moment before the norm test can see it
 *     (this documents a limit of that test, it is not a wanted behaviour).
 *  8. Extreme scales: a right-hand side whose elements span more decades
 *     than the normalization can divide away (the small ones must survive,
 *     or status 3), and results of komega_kpm_green / komega_kpm_dos which
 *     are representable although zeta, s, w^n or the sum are not; the
 *     branch of the Green's function next to the real axis.
 *  9. One arithmetic for all z in komega_kpm_green: moments of very
 *     different sizes in one sum, each of them dominating in turn; zeros
 *     between them; channels of different sizes; a scan over 400 decades
 *     of |z|; kernel factors below the range of double. The references
 *     are evaluated in long double where its exponent range allows it.
 *
 * Build as an MPI program with -DKOMEGA_TEST_MPI when the library was built
 * with -D__MPI; it can then be run on several processes.
 */
#ifdef KOMEGA_TEST_MPI
#include <mpi.h>
#endif
#include <complex.h>
#include <limits.h>
#include <float.h>
#include <stdlib.h>
#include <math.h>
#include <stdio.h>
#include "komega.h"

#define PI 3.14159265358979323846
#define NG 240   /* global dimension */
#define EMIN0 (-3.0)
#define EMAX0 5.0

static int *comm_ptr = NULL;
static int nfail = 0, myrank = 0, nproc = 1, lo = 0, hi = NG;

/* The verdict is reduced over the processes: they must all agree. */
static void check(const char *name, int ok, double err) {
#ifdef KOMEGA_TEST_MPI
  int ok_all;
  double err_all;
  if (!(err == err)) err = HUGE_VAL;
  MPI_Allreduce(&ok, &ok_all, 1, MPI_INT, MPI_LAND, MPI_COMM_WORLD);
  MPI_Allreduce(&err, &err_all, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
  ok = ok_all;
  err = err_all;
#endif
  if (!ok) nfail++;
  if (myrank == 0) {
    printf("%s %s (error %.1e)\n", ok ? "ok    " : "FAILED", name, err);
    fflush(stdout);
  }
}

static double eig(int i) { return EMIN0 + (EMAX0 - EMIN0) * i / (NG - 1.0); }
static double complex rhs(int i) { return cos(1.7 * i + 0.3) + I * sin(0.9 * i * i + 1.1); }
static double complex lvec(int a, int i) {
  return (a == 0) ? sin(0.37 * i + 0.2) - 0.5 * I * cos(1.3 * i)
                  : cos(0.11 * i * i) + I * sin(2.3 * i + 0.7);
}

static double complex gsum(double complex x) {
#ifdef KOMEGA_TEST_MPI
  double complex y;
  MPI_Allreduce(&x, &y, 1, MPI_C_DOUBLE_COMPLEX, MPI_SUM, MPI_COMM_WORLD);
  return y;
#else
  return x;
#endif
}

/* a, b of the scaled interval */
static void scale_ab(double emin, double emax, double margin, double *a, double *b) {
  *a = (0.5 * emax - 0.5 * emin) * (1.0 + margin);
  *b = 0.5 * emax + 0.5 * emin;
}

/* exact moments (all the elements on every process); self != 0: l = r */
static void exact_moments(int nl, int nmom, double emin, double emax, double margin,
                          int self, double complex *mu) {
  double a, b;
  int i, n, il;
  scale_ab(emin, emax, margin, &a, &b);
  for (n = 0; n < nl * nmom; ++n) mu[n] = 0.0;
  for (i = 0; i < NG; ++i) {
    double th = acos((eig(i) - b) / a);
    for (n = 0; n < nmom; ++n)
      for (il = 0; il < nl; ++il)
        mu[il + nl * n] += conj(self ? rhs(i) : lvec(il, i)) * rhs(i) * cos(n * th);
  }
}

static double rel_err(int n, const double complex *x, const double complex *y, double yscale) {
  double d = 0.0, s = 0.0;
  int i;
  for (i = 0; i < n; ++i) {
    double di = cabs(x[i] / yscale - y[i]);
    if (!(di <= d)) d = di;
    if (cabs(y[i]) > s) s = cabs(y[i]);
  }
  return d / s;
}

/* The loop of komega_kpm_update for H = hscale * diag(eig), r = rscale * rhs.
 * bad = 1: NaN in r on the last process; bad = 2: NaN in v_l on the last
 * process at the third call. Returns the number of calls. */
static int run_moments(double hscale, double rscale, double emin, double emax, double margin,
                       int idouble, int nl, int nmom, int bad, double complex *mu, int *status) {
  int ndim = hi - lo, i, il, ncall = 0;
  double complex *v2 = malloc(sizeof(double complex) * (ndim + 1));
  double complex *v12 = malloc(sizeof(double complex) * (ndim + 1));
  double complex v_l[2] = {0.0, 0.0};
  for (i = 0; i < nl * nmom; ++i) mu[i] = 0.0;
  for (i = 0; i < ndim; ++i) v2[i] = rscale * rhs(lo + i);
  if (bad == 1 && myrank == nproc - 1) v2[ndim / 2] = NAN;
  komega_kpm_init(&ndim, &nl, &nmom, &emin, &emax, &margin, &idouble, v2, status, comm_ptr);
  if (status[0] < 0) {
    free(v2);
    free(v12);
    return 0;
  }
  for (;;) {
    if (!idouble) {
      for (il = 0; il < nl; ++il) {
        double complex s = 0.0;
        for (i = 0; i < ndim; ++i) s += conj(lvec(il, lo + i)) * v2[i];
        v_l[il] = gsum(s);
      }
      if (bad == 2 && ncall == 2 && myrank == nproc - 1) v_l[0] = NAN;
    }
    for (i = 0; i < ndim; ++i) v12[i] = hscale * eig(lo + i) * v2[i];
    komega_kpm_update(v12, v2, v_l, mu, status);
    ncall++;
    if (status[0] < 0 || ncall > 100000) break;
  }
  komega_kpm_finalize();
  free(v2);
  free(v12);
  return ncall;
}

static void test_moments(void) {
  enum { NL = 2, NMOM = 64 };
  double complex mu[NL * NMOM], ex[NL * NMOM], mu1[NMOM], ex1[NMOM];
  int status[3], ncall;
  double err;

  exact_moments(NL, NMOM, EMIN0, EMAX0, 0.01, 0, ex);
  ncall = run_moments(1.0, 1.0, EMIN0, EMAX0, 0.01, 0, NL, NMOM, 0, mu, status);
  err = rel_err(NL * NMOM, mu, ex, 1.0);
  check("moments, nl = 2", status[1] == 0 && status[0] == -NMOM && status[2] == NMOM
        && ncall == NMOM && err < 1e-12, err);

  /* no margin: eigenvalues exactly at the ends of the interval */
  exact_moments(NL, NMOM, EMIN0, EMAX0, 0.0, 0, ex);
  run_moments(1.0, 1.0, EMIN0, EMAX0, 0.0, 0, NL, NMOM, 0, mu, status);
  err = rel_err(NL * NMOM, mu, ex, 1.0);
  check("moments, margin = 0", status[1] == 0 && status[2] == NMOM && err < 1e-12, err);

  /* scale of H (the bounds with it) and of r */
  exact_moments(NL, NMOM, EMIN0, EMAX0, 0.01, 0, ex);
  run_moments(1e200, 1.0, EMIN0 * 1e200, EMAX0 * 1e200, 0.01, 0, NL, NMOM, 0, mu, status);
  err = rel_err(NL * NMOM, mu, ex, 1.0);
  check("moments, H times 1e200", status[1] == 0 && status[2] == NMOM && err < 1e-12, err);
  run_moments(1e-200, 1.0, EMIN0 * 1e-200, EMAX0 * 1e-200, 0.01, 0, NL, NMOM, 0, mu, status);
  err = rel_err(NL * NMOM, mu, ex, 1.0);
  check("moments, H times 1e-200", status[1] == 0 && status[2] == NMOM && err < 1e-12, err);
  run_moments(1.0, 1e200, EMIN0, EMAX0, 0.01, 0, NL, NMOM, 0, mu, status);
  err = rel_err(NL * NMOM, mu, ex, 1e200);
  check("moments, r times 1e200", status[1] == 0 && status[2] == NMOM && err < 1e-12, err);
  run_moments(1.0, 1e-200, EMIN0, EMAX0, 0.01, 0, NL, NMOM, 0, mu, status);
  err = rel_err(NL * NMOM, mu, ex, 1e-200);
  check("moments, r times 1e-200", status[1] == 0 && status[2] == NMOM && err < 1e-12, err);

  /* r = 0: zero moments, no failure */
  run_moments(1.0, 0.0, EMIN0, EMAX0, 0.01, 0, NL, NMOM, 0, mu, status);
  err = 0.0;
  for (ncall = 0; ncall < NL * NMOM; ++ncall) err = fmax(err, cabs(mu[ncall]));
  check("moments, r = 0", status[1] == 0 && status[2] == NMOM && err == 0.0, err);

  /* nmom = 1: no product at all is used */
  ncall = run_moments(1.0, 1.0, EMIN0, EMAX0, 0.01, 0, 1, 1, 0, mu1, status);
  err = cabs(mu1[0] - ex[0]) / cabs(ex[0]);
  check("moments, nmom = 1", status[1] == 0 && status[0] == -1 && ncall == 1 && err < 1e-13, err);

  /* doubling */
  exact_moments(1, NMOM, EMIN0, EMAX0, 0.01, 1, ex1);
  ncall = run_moments(1.0, 1.0, EMIN0, EMAX0, 0.01, 1, 1, NMOM, 0, mu1, status);
  err = rel_err(NMOM, mu1, ex1, 1.0);
  check("doubling: nmom moments from nmom / 2 products", status[1] == 0 && status[0] == -NMOM / 2
        && status[2] == NMOM && ncall == NMOM / 2 && err < 1e-12, err);
  run_moments(1e200, 1e-100, EMIN0 * 1e200, EMAX0 * 1e200, 0.01, 1, 1, NMOM, 0, mu1, status);
  err = rel_err(NMOM, mu1, ex1, 1e-200);
  check("doubling, H times 1e200 and r times 1e-100", status[1] == 0 && status[2] == NMOM && err < 1e-12, err);
  run_moments(1.0, 1e-200, EMIN0, EMAX0, 0.01, 1, 1, NMOM, 0, mu1, status);
  err = 0.0;
  for (ncall = 0; ncall < NMOM; ++ncall) err = fmax(err, cabs(mu1[ncall]));
  /* the moments are 1e-400 times the others: they underflow to zero (or to
   * subnormal numbers), which is the nearest representable result */
  check("doubling, r times 1e-200: moments underflow", status[1] == 0 && err < 1e-300, err);
  run_moments(1.0, 1e200, EMIN0, EMAX0, 0.01, 1, 1, NMOM, 0, mu1, status);
  check("doubling, r times 1e200: moments overflow, status 3", status[1] == 3 && status[0] < 0
        && status[2] == 0, (double)status[1]);
}

static void test_failures(void) {
  enum { NL = 2, NMOM = 400 };
  double complex mu[NL * NMOM], ex[NL * NMOM];
  int status[3], ncall, n, ndim = hi - lo, nl, nmom, idouble;
  double err, emin, emax, margin;
  double complex one[1] = {1.0}, v_l[2] = {0.0, 0.0};
  double complex *vini = calloc((size_t)(hi - lo) + 1, sizeof(double complex));

  /* the largest eigenvalue is 5: emax = 4.9 (4.5) leaves some outside */
  ncall = run_moments(1.0, 1.0, EMIN0, 4.9, 0.0, 0, NL, NMOM, 0, mu, status);
  exact_moments(NL, NMOM, EMIN0, 4.9, 0.0, 0, ex); /* acos(> 1) = NaN: only the first */
  check("eigenvalue outside the interval: status 2", status[1] == 2 && status[0] == -ncall
        && status[2] == ncall - 1 && ncall < NMOM, (double)status[1]);
  /* the stored ones are those of vectors not larger than r: bounded */
  err = 0.0;
  for (n = 0; n < NL * status[2]; ++n) err = fmax(err, cabs(mu[n]));
  check("  the stored moments are finite", err < 1e6, err);
  ncall = run_moments(1.0, 1.0, EMIN0, 4.5, 0.0, 1, 1, NMOM, 0, mu, status);
  check("eigenvalue outside the interval, doubling: status 2", status[1] == 2 && status[0] == -ncall
        && status[2] == 2 * (ncall - 1) && ncall < NMOM / 2, (double)status[1]);

  /* NaN on the last process only: all the processes must stop */
  ncall = run_moments(1.0, 1.0, EMIN0, EMAX0, 0.01, 0, NL, 64, 1, mu, status);
  check("NaN in r on one process: init returns status 3", status[1] == 3 && status[0] == -1
        && status[2] == 0 && ncall == 0, (double)status[1]);
  ncall = run_moments(1.0, 1.0, EMIN0, EMAX0, 0.01, 0, NL, 64, 2, mu, status);
  check("NaN in v_l on one process: status 3", status[1] == 3 && status[0] == -3 && status[2] == 2
        && ncall == 3 && mu[NL * 2] == 0.0, (double)status[1]);
  ncall = run_moments(1.0, 1.0, EMIN0, EMAX0, 0.01, 1, 1, 64, 1, mu, status);
  check("NaN in r on one process, doubling: status 3", status[1] == 3 && status[0] == -1
        && ncall == 0, (double)status[1]);
  /* a failed init leaves nothing behind, and does not touch v2 */
  {
    double complex *v = calloc((size_t)ndim + 1, sizeof(double complex));
    nl = 1; nmom = 8; emin = 1.0; emax = 2.0; margin = 0.01; idouble = 0;
    for (n = 0; n < ndim; ++n) v[n] = 8.0;
    if (myrank == nproc - 1 && ndim > 0) v[0] = HUGE_VAL;
    komega_kpm_init(&ndim, &nl, &nmom, &emin, &emax, &margin, &idouble, v, status, comm_ptr);
    check("Inf in r on one process: status 3, v2 untouched", status[0] == -1 && status[1] == 3
          && (ndim < 2 || v[1] == 8.0), (double)status[1]);
    if (myrank == nproc - 1 && ndim > 0) v[0] = 8.0;
    komega_kpm_init(&ndim, &nl, &nmom, &emin, &emax, &margin, &idouble, v, status, comm_ptr);
    /* 8 = 0.5 * 2**4 */
    check("  and init works afterwards; v2 is divided by a power of two", status[0] == 0
          && status[1] == 0 && (ndim < 1 || v[0] == 0.5), (double)status[1]);
    komega_kpm_finalize();
    free(v);
  }

  /* invalid arguments */
#define BAD_INIT(name, ND, NLV, NM, E0, E1, MG, ID) \
  do { \
    int nd_ = (ND); \
    nl = (NLV); nmom = (NM); emin = (E0); emax = (E1); margin = (MG); idouble = (ID); \
    for (n = 0; n < ndim; ++n) vini[n] = 3.0; \
    komega_kpm_init(&nd_, &nl, &nmom, &emin, &emax, &margin, &idouble, vini, status, comm_ptr); \
    check(name, status[0] == -1 && status[1] == 1 && (ndim < 1 || vini[0] == 3.0), (double)status[1]); \
    komega_kpm_finalize(); \
  } while (0)
  BAD_INIT("emin = emax", ndim, 1, 8, 1.0, 1.0, 0.01, 0);
  BAD_INIT("emin > emax", ndim, 1, 8, 2.0, 1.0, 0.01, 0);
  BAD_INIT("emax = NaN", ndim, 1, 8, 1.0, NAN, 0.01, 0);
  BAD_INIT("emax = Inf", ndim, 1, 8, 1.0, HUGE_VAL, 0.01, 0);
  BAD_INIT("margin < 0", ndim, 1, 8, 1.0, 2.0, -0.01, 0);
  BAD_INIT("margin = NaN", ndim, 1, 8, 1.0, 2.0, NAN, 0);
  BAD_INIT("interval too narrow for 2 / a", ndim, 1, 8, 0.0, 1e-320, 0.0, 0);
  BAD_INIT("nl = 0", ndim, 0, 8, 1.0, 2.0, 0.01, 0);
  BAD_INIT("nmom = 0", ndim, 1, 0, 1.0, 2.0, 0.01, 0);
  BAD_INIT("nl nmom overflows", ndim, 3, INT_MAX / 2, 1.0, 2.0, 0.01, 0);
  BAD_INIT("idouble = 2", ndim, 1, 8, 1.0, 2.0, 0.01, 2);
  BAD_INIT("doubling with nl = 2", ndim, 2, 8, 1.0, 2.0, 0.01, 1);
  BAD_INIT("doubling with an odd nmom", ndim, 1, 7, 1.0, 2.0, 0.01, 1);
  BAD_INIT("ndim < 0 on one process", (myrank == nproc - 1) ? -1 : ndim, 1, 8, 1.0, 2.0, 0.01, 0);
  /* Arguments which are valid on each process but not the same on all of
   * them: with another nmom or idouble the processes would do different
   * numbers of reductions (and wait for each other), with another interval
   * they would compute moments of different matrices. Only ndim is local. */
  if (nproc > 1) {
    int last = (myrank == nproc - 1);
    BAD_INIT("nl differs between the processes", ndim, last ? 2 : 1, 8, 1.0, 2.0, 0.01, 0);
    BAD_INIT("nmom differs between the processes", ndim, 1, last ? 10 : 8, 1.0, 2.0, 0.01, 0);
    BAD_INIT("emin differs between the processes", ndim, 1, 8, last ? 0.5 : 1.0, 2.0, 0.01, 0);
    BAD_INIT("emax differs between the processes", ndim, 1, 8, 1.0, last ? 2.5 : 2.0, 0.01, 0);
    BAD_INIT("margin differs between the processes", ndim, 1, 8, 1.0, 2.0, last ? 0.02 : 0.01, 0);
    BAD_INIT("idouble differs between the processes", ndim, 1, 8, 1.0, 2.0, 0.01, last ? 1 : 0);
    /* not a number on one process only: it must not reach the reduction of
     * the values (a maximum with NaN is not defined) */
    BAD_INIT("emin = NaN on one process", ndim, 1, 8, last ? NAN : 1.0, 2.0, 0.01, 0);
    BAD_INIT("emin = +Inf on one process", ndim, 1, 8, last ? HUGE_VAL : 1.0, 2.0, 0.01, 0);
    BAD_INIT("emin = -Inf on one process", ndim, 1, 8, last ? -HUGE_VAL : 1.0, 2.0, 0.01, 0);
    BAD_INIT("emax = NaN on one process", ndim, 1, 8, 1.0, last ? NAN : 2.0, 0.01, 0);
    BAD_INIT("emax = +Inf on one process", ndim, 1, 8, 1.0, last ? HUGE_VAL : 2.0, 0.01, 0);
    BAD_INIT("emax = -Inf on one process", ndim, 1, 8, 1.0, last ? -HUGE_VAL : 2.0, 0.01, 0);
    BAD_INIT("margin = NaN on one process", ndim, 1, 8, 1.0, 2.0, last ? NAN : 0.01, 0);
    BAD_INIT("margin = +Inf on one process", ndim, 1, 8, 1.0, 2.0, last ? HUGE_VAL : 0.01, 0);
    BAD_INIT("margin = -Inf on one process", ndim, 1, 8, 1.0, 2.0, last ? -HUGE_VAL : 0.01, 0);
  }
#undef BAD_INIT

  /* the whole range of double as the interval is accepted */
  nl = 1; nmom = 2; emin = -1.7e308; emax = 1.7e308; margin = 0.0; idouble = 0;
  for (n = 0; n < ndim; ++n) vini[n] = 3.0;
  komega_kpm_init(&ndim, &nl, &nmom, &emin, &emax, &margin, &idouble, vini, status, comm_ptr);
  check("interval of the size of HUGE", status[0] == 0 && status[1] == 0, (double)status[1]);

  /* wrong order of the calls. The second init is refused on all the
   * processes (also with invalid arguments: the order is checked first), and
   * neither the vector nor the computation in progress is touched. */
  for (n = 0; n < ndim; ++n) vini[n] = 3.0;
  komega_kpm_init(&ndim, &nl, &nmom, &emin, &emax, &margin, &idouble, vini, status, comm_ptr);
  check("init twice: status 4, v2 untouched", status[0] == -1 && status[1] == 4
        && (ndim < 1 || vini[0] == 3.0), (double)status[1]);
  komega_kpm_finalize();
#ifdef KOMEGA_TEST_MPI
  /* started on the last process only (without a communicator): init with
   * the communicator is refused on all of them instead of leaving the
   * others alone in the reductions of komega_kpm_update */
  if (nproc > 1) {
    if (myrank == nproc - 1)
      komega_kpm_init(&ndim, &nl, &nmom, &emin, &emax, &margin, &idouble, vini, status, NULL);
    komega_kpm_init(&ndim, &nl, &nmom, &emin, &emax, &margin, &idouble, vini, status, comm_ptr);
    check("init while one process is busy: status 4 on all", status[0] == -1 && status[1] == 4,
          (double)status[1]);
    komega_kpm_finalize();
  }
#endif
  komega_kpm_update(one, one, v_l, mu, status);
  check("update without init: status 4", status[0] < 0 && status[1] == 4, (double)status[1]);
  nmom = 1; emin = EMIN0; emax = EMAX0;
  {
    double complex *v = calloc((size_t)ndim + 1, sizeof(double complex));
    komega_kpm_init(&ndim, &nl, &nmom, &emin, &emax, &margin, &idouble, v, status, comm_ptr);
    komega_kpm_update(v, v, v_l, mu, status);
    n = status[0];
    komega_kpm_update(v, v, v_l, mu, status);
    check("update after the end: status 4", n == -1 && status[0] < 0 && status[1] == 4
          && status[2] == 1, (double)status[1]);
    free(v);
  }
  komega_kpm_finalize();
  komega_kpm_finalize(); /* twice: harmless */
  free(vini);
}

/* komega_bicg is started, the moments are computed, and the solver goes on. */
static void test_with_solver(void) {
  enum { NMOM = 32 };
  int ndim = hi - lo, nl = 1, nz = 2, itermax = 0, st[3], status[3], i, iter;
  double threshold = 1e-12, err;
  double complex z[2] = {-4.0 + 0.5 * I, 6.0 - 0.3 * I}, x[2] = {0.0, 0.0}, r_l[1], gex[2] = {0.0, 0.0};
  double complex mu[2 * NMOM], ex[2 * NMOM];
  double complex *v2 = malloc(sizeof(double complex) * (ndim + 1));
  double complex *v4 = malloc(sizeof(double complex) * (ndim + 1));
  double complex *v12 = malloc(sizeof(double complex) * (ndim + 1));
  double complex *v14 = malloc(sizeof(double complex) * (ndim + 1));

  komega_bicg_init(&ndim, &nl, &nz, x, z, &itermax, &threshold, comm_ptr);
  for (i = 0; i < ndim; ++i) v2[i] = v4[i] = rhs(lo + i);
  st[0] = 0;
  for (iter = 0; iter < 2000; ++iter) {
    double complex s = 0.0;
    if (iter == 3) {
      run_moments(1.0, 1.0, EMIN0, EMAX0, 0.01, 0, 2, NMOM, 0, mu, status);
      exact_moments(2, NMOM, EMIN0, EMAX0, 0.01, 0, ex);
      err = rel_err(2 * NMOM, mu, ex, 1.0);
      check("moments while komega_bicg is active", status[1] == 0 && status[2] == NMOM && err < 1e-12, err);
    }
    for (i = 0; i < ndim; ++i) s += conj(lvec(0, lo + i)) * v2[i];
    r_l[0] = gsum(s);
    for (i = 0; i < ndim; ++i) {
      v12[i] = eig(lo + i) * v2[i];
      v14[i] = eig(lo + i) * v4[i];
    }
    komega_bicg_update(v12, v2, v14, v4, x, r_l, st);
    if (st[0] < 0) break;
  }
  komega_bicg_finalize();
  for (i = 0; i < NG; ++i) {
    gex[0] += conj(lvec(0, i)) * rhs(i) / (z[0] - eig(i));
    gex[1] += conj(lvec(0, i)) * rhs(i) / (z[1] - eig(i));
  }
  err = fmax(cabs(x[0] - gex[0]) / cabs(gex[0]), cabs(x[1] - gex[1]) / cabs(gex[1]));
  check("  and the solver still converges to the right solution", st[1] == 0 && err < 1e-8, err);
  free(v2); free(v4); free(v12); free(v14);
}

/* factors of the kernels, written independently of the library */
static double kernel_g(int kernel, double lambda, int n, int nmom) {
  if (kernel == 1) {
    double q = PI / (nmom + 1.0);
    return ((nmom - n + 1.0) * cos(q * n) + sin(q * n) / tan(q)) / (nmom + 1.0);
  }
  if (kernel == 2) return sinh(lambda * (1.0 - (double)n / nmom)) / sinh(lambda);
  return 1.0;
}

static void test_dos(void) {
  enum { NL = 2, NMOM = 48, M = 2 * NMOM, NE = 2001 };
  double complex mu[NL * NMOM], dos[NL * M], mu1[NMOM], d1[NE];
  double e[M], th[M], e1[NE], a, b, emin = EMIN0, emax = EMAX0, margin = 0.01, kparam = 4.0, err, x0, dmin, dmax;
  int nl = NL, nmom = NMOM, ne = M, kernel, status, k, m, il, one = 1, nbig;
  const char *name[3] = {"dos: Chebyshev coefficients, no kernel", "dos: Chebyshev coefficients, Jackson",
                         "dos: Chebyshev coefficients, Lorentz"};

  scale_ab(emin, emax, margin, &a, &b);
  exact_moments(NL, NMOM, emin, emax, margin, 0, mu);
  for (k = 0; k < M; ++k) {
    th[k] = PI * (k + 0.5) / M;
    e[k] = b + a * cos(th[k]);
  }
  /* pi a sin(theta) dos = sum_n c_n g_n mu_n cos(n theta): by the discrete
   * orthogonality of the cosines at these points, (1/M) sum_k of it times
   * cos(m theta_k) is g_m mu_m. */
  for (kernel = 0; kernel < 3; ++kernel) {
    double scale = 0.0;
    komega_kpm_dos(&nl, &nmom, mu, &emin, &emax, &margin, &kernel, &kparam, &ne, e, dos, &status);
    err = 0.0;
    for (m = 0; m < NMOM; ++m)
      for (il = 0; il < NL; ++il) {
        double complex s = 0.0;
        for (k = 0; k < M; ++k) s += PI * a * sin(th[k]) * dos[il + NL * k] * cos(m * th[k]);
        s /= M;
        err = fmax(err, cabs(s - kernel_g(kernel, kparam, m, NMOM) * mu[il + NL * m]));
        scale = fmax(scale, cabs(mu[il + NL * m]));
      }
    err /= scale;
    check(name[kernel], status == 0 && err < 1e-12, err);
  }

  /* one eigenvalue at x0: mu_n = T_n(x0). The Jackson kernel gives a
   * non-negative peak, nearly a Gaussian of the width
   * sigma = (pi a / N) sqrt(1 - x0^2 + (3 x0^2 - 2) / N); without a kernel
   * the truncated series oscillates around zero. */
  x0 = 0.3;
  for (m = 0; m < NMOM; ++m) mu1[m] = cos(m * acos(x0));
  for (k = 0; k < NE; ++k) e1[k] = b + a * (-1.0 + 2.0 * (k + 0.5) / NE);
  ne = NE;
  kernel = 1;
  komega_kpm_dos(&one, &nmom, mu1, &emin, &emax, &margin, &kernel, &kparam, &ne, e1, d1, &status);
  dmin = dmax = creal(d1[0]);
  for (k = 0; k < NE; ++k) {
    dmin = fmin(dmin, creal(d1[k]));
    dmax = fmax(dmax, creal(d1[k]));
  }
  check("dos: Jackson kernel is non-negative", status == 0 && dmin > -1e-12 * dmax, -dmin / dmax);
  err = (PI * a / NMOM) * sqrt(1.0 - x0 * x0 + (3.0 * x0 * x0 - 2.0) / NMOM);
  err = fabs(dmax * sqrt(2.0 * PI) * err - 1.0);
  check("dos: height of the Jackson peak = 1 / (sqrt(2 pi) sigma)", err < 0.05, err);
  kernel = 0;
  komega_kpm_dos(&one, &nmom, mu1, &emin, &emax, &margin, &kernel, &kparam, &ne, e1, d1, &status);
  dmin = 0.0;
  for (k = 0; k < NE; ++k) dmin = fmin(dmin, creal(d1[k]));
  check("dos: no kernel oscillates below zero", status == 0 && dmin < -0.05 * dmax, -dmin / dmax);

  /* outside the scaled interval, at its ends, and far away */
  e1[0] = b + a; e1[1] = b - a; e1[2] = b + 2.0 * a; e1[3] = -1e308; e1[4] = 1e308; e1[5] = b;
  ne = 6;
  komega_kpm_dos(&one, &nmom, mu1, &emin, &emax, &margin, &kernel, &kparam, &ne, e1, d1, &status);
  err = 0.0;
  for (k = 0; k < 5; ++k) err = fmax(err, cabs(d1[k]));
  check("dos: zero outside the interval", status == 0 && err == 0.0 && cabs(d1[5]) > 0.0, err);

  /* moments times 1e200 and energies times 1e-200: dos times 1e400 = Inf */
  {
    double complex mus[NMOM];
    double es[1], emin_s = emin * 1e200, emax_s = emax * 1e200;
    for (m = 0; m < NMOM; ++m) mus[m] = 1e200 * mu1[m];
    es[0] = (b + 0.123 * a) * 1e200;
    e1[0] = b + 0.123 * a;
    ne = 1; kernel = 1;
    komega_kpm_dos(&one, &nmom, mu1, &emin, &emax, &margin, &kernel, &kparam, &ne, e1, d1, &status);
    komega_kpm_dos(&one, &nmom, mus, &emin_s, &emax_s, &margin, &kernel, &kparam, &ne, es, d1 + 1, &status);
    err = cabs(d1[1] - d1[0]) / cabs(d1[0]);
    check("dos: moments and energies times 1e200", status == 0 && err < 1e-12, err);
    emin_s = emin * 1e-200; emax_s = emax * 1e-200; es[0] = (b + 0.123 * a) * 1e-200;
    komega_kpm_dos(&one, &nmom, mus, &emin_s, &emax_s, &margin, &kernel, &kparam, &ne, es, d1 + 1, &status);
    check("dos: result overflows, status 3", status == 3, (double)status);
  }

  /* invalid arguments and NaN */
  ne = 1; e1[0] = b;
#define BAD_DOS(name, NLV, NM, E0, E1, MG, KN, KP, NEV, expect) \
  do { \
    int nl_ = (NLV), nm_ = (NM), kn_ = (KN), ne_ = (NEV); \
    double e0_ = (E0), e1_ = (E1), mg_ = (MG), kp_ = (KP); \
    komega_kpm_dos(&nl_, &nm_, mu1, &e0_, &e1_, &mg_, &kn_, &kp_, &ne_, e1, d1, &status); \
    check(name, status == (expect), (double)status); \
  } while (0)
  nbig = INT_MAX;
  BAD_DOS("dos: nl = 0", 0, NMOM, emin, emax, margin, 1, 4.0, 1, 1);
  BAD_DOS("dos: nmom = 0", 1, 0, emin, emax, margin, 1, 4.0, 1, 1);
  BAD_DOS("dos: ne < 0", 1, NMOM, emin, emax, margin, 1, 4.0, -1, 1);
  BAD_DOS("dos: ne = 0 is allowed", 1, NMOM, emin, emax, margin, 1, 4.0, 0, 0);
  BAD_DOS("dos: nl nmom overflows", 3, nbig / 2, emin, emax, margin, 1, 4.0, 1, 1);
  BAD_DOS("dos: emin > emax", 1, NMOM, emax, emin, margin, 1, 4.0, 1, 1);
  BAD_DOS("dos: kernel = 3", 1, NMOM, emin, emax, margin, 3, 4.0, 1, 1);
  BAD_DOS("dos: kernel = -1", 1, NMOM, emin, emax, margin, -1, 4.0, 1, 1);
  BAD_DOS("dos: Lorentz with lambda = 0", 1, NMOM, emin, emax, margin, 2, 0.0, 1, 1);
  BAD_DOS("dos: Lorentz with lambda = NaN", 1, NMOM, emin, emax, margin, 2, NAN, 1, 1);
  BAD_DOS("dos: Lorentz with lambda = 1e4", 1, NMOM, emin, emax, margin, 2, 1e4, 1, 0);
  e1[0] = NAN;
  BAD_DOS("dos: NaN in e", 1, NMOM, emin, emax, margin, 1, 4.0, 1, 3);
  e1[0] = b;
  mu1[3] = NAN;
  BAD_DOS("dos: NaN in mu", 1, NMOM, emin, emax, margin, 1, 4.0, 1, 3);
#undef BAD_DOS
}

static void test_green(void) {
  enum { NL = 2, NMOM = 600, M = 2 * NMOM, NZ = 9, NLOR = 4000 };
  double complex *mu = malloc(sizeof(double complex) * NL * NLOR);
  double complex *mur = malloc(sizeof(double complex) * NLOR);
  double complex *g = malloc(sizeof(double complex) * NL * M);
  double complex *dos = malloc(sizeof(double complex) * M);
  double complex *zz = malloc(sizeof(double complex) * M);
  double *e = malloc(sizeof(double) * M), *th = malloc(sizeof(double) * M);
  double complex z[NZ], gz[NL * NZ];
  double a, b, emin = EMIN0, emax = EMAX0, margin = 0.01, kparam = 6.0, err, err2, scale, lam;
  int nl = NL, nmom = NMOM, nz = NZ, kernel = 0, status, k, m, il, i, one = 1, ne = M, nlor = NLOR;

  scale_ab(emin, emax, margin, &a, &b);
  exact_moments(NL, NMOM, emin, emax, margin, 0, mu);

  /* away from the real axis (both sides), and on it outside the interval:
   * the series converges as |w|^n to the exact resolvent */
  z[0] = b + 0.2 * a + 0.5 * a * I;
  z[1] = b - 0.7 * a - 0.5 * a * I;
  z[2] = b + 1.5 * a;
  z[3] = b - 1.3 * a;
  z[4] = b + 3.0 * a * I;
  z[5] = 1e6 + 2e6 * I;
  z[6] = -1e150 + 1e150 * I;
  z[7] = b + 0.99 * a + 0.2 * a * I;
  z[8] = b - 1.01 * a - 0.2 * a * I;
  komega_kpm_green(&nl, &nmom, mu, &emin, &emax, &margin, &kernel, &kparam, &nz, z, gz, &status);
  err = 0.0;
  for (k = 0; k < NZ; ++k)
    for (il = 0; il < NL; ++il) {
      double complex ex = 0.0;
      for (i = 0; i < NG; ++i) ex += conj(lvec(il, i)) * rhs(i) / (z[k] - eig(i));
      err = fmax(err, cabs(gz[il + NL * k] - ex) / cabs(ex));
    }
  check("green: exact resolvent off the interval, no kernel", status == 0 && err < 1e-10, err);

  /* on the interval, l = r (real moments): - Im g / pi = dos, and
   * - a sin(theta) Re g = sum_n 2 g_n mu_n sin(n theta), whose sine
   * coefficients are g_m mu_m */
  exact_moments(1, NMOM, emin, emax, margin, 1, mur);
  for (k = 0; k < M; ++k) {
    th[k] = PI * (k + 0.5) / M;
    e[k] = b + a * cos(th[k]);
    zz[k] = e[k];
  }
  kernel = 1;
  komega_kpm_green(&one, &nmom, mur, &emin, &emax, &margin, &kernel, &kparam, &ne, zz, g, &status);
  k = status;
  komega_kpm_dos(&one, &nmom, mur, &emin, &emax, &margin, &kernel, &kparam, &ne, e, dos, &status);
  err = 0.0;
  scale = 0.0;
  for (i = 0; i < M; ++i) {
    err = fmax(err, cabs(-cimag(g[i]) / PI - dos[i]));
    scale = fmax(scale, cabs(dos[i]));
  }
  err /= scale;
  /* (the two routines evaluate the same sum in different ways, with
   * cos(n theta) and by the Horner scheme in w, each to the order of nmom
   * rounding errors: 600 * 1.1e-16 here) */
  check("green: - Im g / pi = dos on the interval (retarded)", k == 0 && status == 0 && err < 1e-11
        && creal(dos[M / 2]) > 0.0, err);
  err = 0.0;
  for (m = 1; m < NMOM; ++m) {
    double s = 0.0;
    for (k = 0; k < M; ++k) s += -a * sin(th[k]) * creal(g[k]) * sin(m * th[k]);
    s /= M;
    err = fmax(err, fabs(s - kernel_g(1, 0.0, m, NMOM) * creal(mur[m])));
  }
  err /= creal(mur[0]);
  check("green: sine coefficients of Re g", err < 1e-12, err);

  /* Lorentz kernel: nearly the exact resolvent at b + a cos(theta - i lambda / N)
   * (relative error of the order lambda / N and exp(-2 lambda)) */
  exact_moments(1, NLOR, emin, emax, margin, 1, mur);
  kernel = 2;
  lam = kparam;
  nz = 5;
  for (k = 0; k < 5; ++k) z[k] = b + a * cos(PI * (k + 1) / 6.0);
  komega_kpm_green(&one, &nlor, mur, &emin, &emax, &margin, &kernel, &lam, &nz, z, gz, &status);
  err = 0.0;
  for (k = 0; k < 5; ++k) {
    double complex zb = b + a * ccos(PI * (k + 1) / 6.0 - I * lam / NLOR), ex = 0.0;
    for (i = 0; i < NG; ++i) ex += conj(rhs(i)) * rhs(i) / (zb - eig(i));
    err = fmax(err, cabs(gz[k] - ex) / cabs(ex));
  }
  check("green: Lorentz kernel = Lorentzian broadening", status == 0 && err < 1e-2, err);

  /* the two ends of the scaled interval: status 2, 0 there, others computed */
  z[0] = b + a; z[1] = b; z[2] = b - a;
  nz = 3; kernel = 0;
  komega_kpm_green(&one, &nmom, mur, &emin, &emax, &margin, &kernel, &kparam, &nz, z, gz, &status);
  check("green: end points of the interval, status 2", status == 2 && gz[0] == 0.0 && gz[2] == 0.0
        && cabs(gz[1]) > 0.0, (double)status);

  /* scale: energies and moments times 1e200 -> the same g; moments times
   * 1e200 and energies times 1e-200 -> g times 1e400 = Inf */
  {
    double complex zs[1], g0[1], gs[1], *mus = malloc(sizeof(double complex) * NMOM);
    double emin_s = emin * 1e200, emax_s = emax * 1e200;
    for (m = 0; m < NMOM; ++m) mus[m] = 1e200 * mur[m];
    z[0] = b + 0.3 * a + 0.1 * a * I;
    zs[0] = z[0] * 1e200;
    nz = 1;
    komega_kpm_green(&one, &nmom, mur, &emin, &emax, &margin, &kernel, &kparam, &nz, z, g0, &status);
    komega_kpm_green(&one, &nmom, mus, &emin_s, &emax_s, &margin, &kernel, &kparam, &nz, zs, gs, &status);
    err = cabs(gs[0] - g0[0]) / cabs(g0[0]);
    check("green: energies and moments times 1e200", status == 0 && err < 1e-12, err);
    emin_s = emin * 1e-200; emax_s = emax * 1e-200; zs[0] = z[0] * 1e-200;
    komega_kpm_green(&one, &nmom, mus, &emin_s, &emax_s, &margin, &kernel, &kparam, &nz, zs, gs, &status);
    check("green: result overflows, status 3", status == 3, (double)status);
    free(mus);
  }

  /* invalid arguments and NaN */
  nz = 1;
  z[0] = b + I;
  k = 3;
  komega_kpm_green(&one, &nmom, mur, &emin, &emax, &margin, &k, &kparam, &nz, z, gz, &status);
  err2 = (double)status;
  check("green: kernel = 3", status == 1, err2);
  k = 0; m = 0;
  komega_kpm_green(&m, &nmom, mur, &emin, &emax, &margin, &k, &kparam, &nz, z, gz, &status);
  check("green: nl = 0", status == 1, (double)status);
  m = -1;
  komega_kpm_green(&one, &nmom, mur, &emin, &emax, &margin, &k, &kparam, &m, z, gz, &status);
  check("green: nz < 0", status == 1, (double)status);
  komega_kpm_green(&one, &nmom, mur, &emax, &emin, &margin, &k, &kparam, &nz, z, gz, &status);
  check("green: emin > emax", status == 1, (double)status);
  z[0] = NAN;
  komega_kpm_green(&one, &nmom, mur, &emin, &emax, &margin, &k, &kparam, &nz, z, gz, &status);
  check("green: NaN in z", status == 3, (double)status);
  z[0] = b + I;
  mur[5] = HUGE_VAL;
  komega_kpm_green(&one, &nmom, mur, &emin, &emax, &margin, &k, &kparam, &nz, z, gz, &status);
  check("green: Inf in mu", status == 3, (double)status);

  free(mu); free(mur); free(g); free(dos); free(zz); free(e); free(th);
}

/* Moments of a small diagonal matrix h[0:n-1], held by the first process
 * (the others have ndim = 0 and call the same routines). bra = 0: doubling. */
static int run_small(int n, const double *h, const double complex *r, const double complex *bra,
                     double emin, double emax, int nmom, double complex *mu, int *status) {
  int ndim = (myrank == 0) ? n : 0, nl = 1, idouble = (bra == NULL), i, ncall = 0;
  double margin = 0.0;
  double complex v2[4] = {0.0, 0.0, 0.0, 0.0}, v12[4] = {0.0, 0.0, 0.0, 0.0}, v_l[1] = {0.0};
  for (i = 0; i < ndim; ++i) v2[i] = r[i];
  for (i = 0; i < nmom; ++i) mu[i] = 0.0;
  komega_kpm_init(&ndim, &nl, &nmom, &emin, &emax, &margin, &idouble, v2, status, comm_ptr);
  if (status[0] < 0) return 0;
  for (;;) {
    if (bra) {
      double complex s = 0.0;
      for (i = 0; i < ndim; ++i) s += conj(bra[i]) * v2[i];
      v_l[0] = gsum(s);
    }
    for (i = 0; i < ndim; ++i) v12[i] = h[i] * v2[i];
    komega_kpm_update(v12, v2, v_l, mu, status);
    ncall++;
    if (status[0] < 0 || ncall > 1000) break;
  }
  komega_kpm_finalize();
  return ncall;
}

static void test_small(void) {
  int status[3], ncall, n, k;
  double err;
  double complex mu[8];

  /* H = 1e-200, r = 1e-200, l = 1e200, interval [-2e-200, 2e-200]: x = 1/2,
   * mu_n = T_n(1/2) = 1, 1/2, -1/2, -1. The product H r of the vector as
   * given would be 1e-400 = 0. */
  {
    double h[1] = {1e-200};
    double complex r[1] = {1e-200}, l[1] = {1e200};
    const double ex[4] = {1.0, 0.5, -0.5, -1.0};
    run_small(1, h, r, l, -2e-200, 2e-200, 2, mu, status);
    err = fmax(cabs(mu[0] - 1.0), cabs(mu[1] - 0.5));
    check("H = r = 1e-200, l = 1e200: mu = 1, 1/2", status[1] == 0 && status[2] == 2 && err < 1e-14, err);
    run_small(1, h, r, l, -2e-200, 2e-200, 4, mu, status);
    for (err = 0.0, n = 0; n < 4; ++n) err = fmax(err, cabs(mu[n] - ex[n]));
    check("  four moments", status[1] == 0 && status[2] == 4 && err < 1e-14, err);
    /* doubling with r = 1e-100 (mu_n = 1e-200 T_n) and with the smallest
     * normal number as H */
    r[0] = 1e-100;
    run_small(1, h, r, NULL, -2e-200, 2e-200, 4, mu, status);
    for (err = 0.0, n = 0; n < 4; ++n) err = fmax(err, cabs(mu[n] * 1e200 - ex[n]));
    check("  doubling, r = 1e-100", status[1] == 0 && status[2] == 4 && err < 1e-14, err);
    h[0] = 2.3e-308; r[0] = 3e-308 * I; l[0] = 1e308 * I;
    run_small(1, h, r, l, -4.6e-308, 4.6e-308, 4, mu, status);
    for (err = 0.0, n = 0; n < 4; ++n) err = fmax(err, cabs(mu[n] / 3.0 - ex[n]));
    check("  H = 2.3e-308, r = 3e-308 i, l = 1e308 i", status[1] == 0 && status[2] == 4 && err < 1e-14, err);
    h[0] = 1e300; r[0] = 1e300; l[0] = 1e-300;
    run_small(1, h, r, l, -2e300, 2e300, 4, mu, status);
    for (err = 0.0, n = 0; n < 4; ++n) err = fmax(err, cabs(mu[n] - ex[n]));
    check("  H = r = 1e300, l = 1e-300", status[1] == 0 && status[2] == 4 && err < 1e-14, err);
  }

  /* Scaled H = diag(0, 2): the second eigenvalue is outside [-1, 1], with
   * the weight 0.01 in r = (sqrt(0.99), 0.1). The squared norms of v_0 and
   * v_1 are 1 and 0.04, so that the norm test sees nothing in the two calls
   * which give four moments, but mu_3 = 0.01 T_3(2) = 0.26, while no
   * eigenvalue inside the interval with this weight can contribute more
   * than 0.01. The test is a heuristic; the bounds are the caller's. */
  {
    double h[2] = {0.0, 2.0};
    double complex r[2];
    const double ex[4] = {1.0, 0.02, -0.92, 0.26};
    r[0] = sqrt(0.99); r[1] = 0.1;
    ncall = run_small(2, h, r, NULL, -1.0, 1.0, 4, mu, status);
    for (err = 0.0, n = 0; n < 4; ++n) err = fmax(err, cabs(mu[n] - ex[n]));
    check("small weight outside the interval: NOT detected in 4 moments (documented limit)",
          status[1] == 0 && status[2] == 4 && ncall == 2 && err < 1e-14, err);
    /* the third vector has the squared norm 1.48: detected */
    ncall = run_small(2, h, r, NULL, -1.0, 1.0, 6, mu, status);
    for (err = 0.0, n = 0; n < 4; ++n) err = fmax(err, cabs(mu[n] - ex[n]));
    check("  detected at the third vector: status 2, 4 moments stored", status[1] == 2
          && status[2] == 4 && ncall == 3 && err < 1e-14, err);
  }

  /* Factors of the Lorentz kernel: with mu = delta(n, m) the result of
   * komega_kpm_dos is proportional to g_m, so that the ratio to that
   * without a kernel is g_m. Reference: with expm1, no cancellation. */
  {
    enum { N = 16 };
    const double lambda[7] = {1e-20, 1e-8, 1e-3, 1.0, 50.0, 800.0, 5e-324};
    double emin = -1.0, emax = 1.0, margin = 0.0, e[1] = {0.3};
    int nl = 1, nmom = N, ne = 1, m, st0, st2, k0 = 0, k2 = 2;
    char name[80];
    for (k = 0; k < 7; ++k) {
      int ok = 1;
      err = 0.0;
      for (m = 0; m < N; ++m) {
        double complex mm[N], d0[1], d2[1];
        double lam = lambda[k], u = 1.0 - (double)m / N, ref, g;
        for (n = 0; n < N; ++n) mm[n] = (n == m) ? 1.0 : 0.0;
        komega_kpm_dos(&nl, &nmom, mm, &emin, &emax, &margin, &k0, &lam, &ne, e, d0, &st0);
        komega_kpm_dos(&nl, &nmom, mm, &emin, &emax, &margin, &k2, &lam, &ne, e, d2, &st2);
        g = creal(d2[0]) / creal(d0[0]);
        ref = (lam < 1e-300) ? u : exp(-lam * (1.0 - u)) * expm1(-2.0 * lam * u) / expm1(-2.0 * lam);
        if (st0 != 0 || st2 != 0 || !(fabs(g - ref) <= 1e-13 * ref + 1e-300)) ok = 0;
        if (ref > 1e-290) err = fmax(err, fabs(g - ref) / ref);
        if (!(g == g)) err = HUGE_VAL;
      }
      sprintf(name, "Lorentz kernel, lambda = %g: g_n", lambda[k]);
      check(name, ok, err);
    }
  }
}

static double crel(double complex x, double complex ref) { return cabs(x - ref) / cabs(ref); }

static void test_extreme(void) {
  int status[3], ncall, n, st;
  double err;
  double complex mu[8];

  /* --- right-hand side with a wide range of elements --- */
  {
    double h0[2] = {0.0, 0.0}, h[2] = {0.5, -0.5};
    double complex r[2] = {1e300, 1e-100}, l[2] = {0.0, 1e100};
    const double t[4] = {1.0, 0.5, -0.5, -1.0};
    /* 1e-100 / 2**997 would be zero: mu_0 = <l|r> = 1 */
    ncall = run_small(2, h0, r, l, -1.0, 1.0, 1, mu, status);
    err = cabs(mu[0] - 1.0);
    check("r = [1e300, 1e-100], l = [0, 1e100]: mu_0 = 1", status[1] == 0 && status[2] == 1
          && ncall == 1 && err < 1e-14, err);
    /* both elements: mu_n = T_n(1/2) + T_n(-1/2) = 2, 0, -1, 0 */
    l[0] = 1e-300;
    run_small(2, h, r, l, -1.0, 1.0, 4, mu, status);
    err = fmax(fmax(cabs(mu[0] - 2.0), cabs(mu[1])), fmax(cabs(mu[2] + 1.0), cabs(mu[3])));
    check("  l = [1e-300, 1e100], four moments", status[1] == 0 && status[2] == 4 && err < 1e-14, err);
    /* more decades than a double has: no exponent keeps both the norm and
     * the small element, and the failure is reported */
    r[1] = 1e-300; l[0] = 0.0; l[1] = 1e300;
    ncall = run_small(2, h0, r, l, -1.0, 1.0, 1, mu, status);
    check("r = [1e300, 1e-300]: status 3, not a wrong moment", status[1] == 3 && status[0] == -1
          && status[2] == 0 && ncall == 1 && mu[0] == 0.0, (double)status[1]);
    r[1] = 4.94e-324;
    run_small(2, h0, r, l, -1.0, 1.0, 1, mu, status);
    check("r = [1e300, 4.9e-324]: status 3", status[1] == 3 && status[2] == 0, (double)status[1]);
    r[0] = 1e200; r[1] = 1e-300;
    run_small(2, h0, r, l, -1.0, 1.0, 1, mu, status);
    check("r = [1e200, 1e-300]: status 3", status[1] == 3 && status[2] == 0, (double)status[1]);
    /* a small right-hand side is multiplied, which is exact also for a
     * subnormal element */
    r[0] = 1e-300; r[1] = 1e-320; l[1] = 1e300;
    run_small(2, h0, r, l, -1.0, 1.0, 1, mu, status);
    err = crel(mu[0], creal(r[1]) * 1e300);
    check("r = [1e-300, 1e-320 (subnormal)]: exact", status[1] == 0 && err < 1e-15, err);
    /* doubling with the clamped exponent: mu_n = 1e300 T_n(1/2) */
    r[0] = 1e150; r[1] = 1e-150;
    run_small(2, h, r, NULL, -1.0, 1.0, 4, mu, status);
    for (err = 0.0, n = 0; n < 4; ++n) err = fmax(err, cabs(mu[n] / 1e300 - t[n]));
    check("r = [1e150, 1e-150], doubling", status[1] == 0 && status[2] == 4 && err < 1e-14, err);
  }
  /* the exponent taken by komega_kpm_init: that of the largest element as
   * long as the smallest stays 2**53 above the smallest normal number */
  {
    int ndim = (myrank == 0) ? 2 : 0, nl = 1, nmom = 2, idouble = 0, k;
    double emin = -1.0, emax = 1.0, margin = 0.0;
    const double small[3] = {1e-200, 1e-290, 1e-300}, expect[3] = {0.5, 0.5, 8.0};
    const char *name[3] = {"init: r = [8, 1e-200] is divided by 16", "init: r = [8, 1e-290] is divided by 16",
                           "init: r = [8, 1e-300] is not divided"};
    for (k = 0; k < 3; ++k) {
      double complex v[2];
      v[0] = 8.0; v[1] = small[k] * I;
      komega_kpm_init(&ndim, &nl, &nmom, &emin, &emax, &margin, &idouble, v, status, comm_ptr);
      check(name[k], status[0] == 0 && (ndim == 0 || (creal(v[0]) == expect[k]
            && cimag(v[1]) == small[k] * expect[k] / 8.0 && cimag(v[1]) != 0.0)), (double)status[1]);
      komega_kpm_finalize();
    }
  }

  /* --- komega_kpm_green --- */
  {
    int nl = 1, nmom = 1, nz = 1, k0 = 0, k1 = 1, i, nbad;
    double emin = -1e-200, emax = 1e-200, margin = 0.0, kparam = 1.0;
    double complex z[1], g[1], gr[1];
    /* a = 1e-200, zeta = 1e300, mu / (a s) = 1e-300: (mu / s) / a was 0 */
    mu[0] = 1e-200; z[0] = 1e100;
    komega_kpm_green(&nl, &nmom, mu, &emin, &emax, &margin, &k0, &kparam, &nz, z, g, &st);
    err = crel(g[0], 1e-300);
    check("green: mu = a = 1e-200, z = 1e100: g = 1e-300", st == 0 && err < 1e-14, err);
    /* zeta = 1e400 is not representable, g = mu / z is */
    mu[0] = 1e-100; z[0] = 1e200;
    komega_kpm_green(&nl, &nmom, mu, &emin, &emax, &margin, &k0, &kparam, &nz, z, g, &st);
    err = crel(g[0], 1e-300);
    check("green: zeta = 1e400", st == 0 && err < 1e-14, err);
    /* with a center: g = mu / (z - b) */
    emin = 1e-200; emax = 3e-200; mu[0] = 1e-200 * I; z[0] = 1e100 + 1e100 * I;
    komega_kpm_green(&nl, &nmom, mu, &emin, &emax, &margin, &k0, &kparam, &nz, z, g, &st);
    err = crel(g[0], (1e-150 * I) / (1e150 + 1e150 * I));
    check("green: complex zeta = (1 + i) 1e300", st == 0 && err < 1e-14, err);
    /* the result overflows / is below the range */
    emin = -1e-200; emax = 1e-200; mu[0] = 1e300; z[0] = 1e-150;
    komega_kpm_green(&nl, &nmom, mu, &emin, &emax, &margin, &k0, &kparam, &nz, z, g, &st);
    check("green: mu / z = 1e450: status 3", st == 3, (double)st);
    emin = -1.0; emax = 1.0; mu[0] = 1e-300; z[0] = 1e300;
    komega_kpm_green(&nl, &nmom, mu, &emin, &emax, &margin, &k0, &kparam, &nz, z, g, &st);
    check("green: mu / z = 1e-600: zero", st == 0 && g[0] == 0.0, cabs(g[0]));
    mu[0] = 1e-300; z[0] = 1e10;
    komega_kpm_green(&nl, &nmom, mu, &emin, &emax, &margin, &k0, &kparam, &nz, z, g, &st);
    err = crel(g[0], 1e-310);
    check("green: mu / z = 1e-310: subnormal", st == 0 && err < 1e-10, err);
    /* only the second moment: g = 2 mu_1 w / s = mu_1 / zeta^2 far away */
    nmom = 2; mu[0] = 0.0; mu[1] = 1e300; z[0] = 1e155;
    komega_kpm_green(&nl, &nmom, mu, &emin, &emax, &margin, &k0, &kparam, &nz, z, g, &st);
    err = crel(g[0], 1e-10);
    check("green: mu = (0, 1e300), zeta = 1e155: g = 1e-10", st == 0 && err < 1e-13, err);
    /* w^3 = 1.25e-361 is not representable, 2 mu_3 w^3 / s = 2.5e-173 is */
    nmom = 4; mu[0] = mu[1] = mu[2] = 0.0; mu[3] = 1e308; z[0] = 1e120;
    komega_kpm_green(&nl, &nmom, mu, &emin, &emax, &margin, &k0, &kparam, &nz, z, g, &st);
    err = crel(g[0], 2.5e-173);
    check("green: mu = (0, 0, 0, 1e308), zeta = 1e120: g = 2.5e-173", st == 0 && err < 1e-13, err);
    z[0] = 1e120 * I; /* w = -i / (2 |zeta|), s = i |zeta|: 2 mu_3 w^3 / s = 2.5e-173 */
    komega_kpm_green(&nl, &nmom, mu, &emin, &emax, &margin, &k0, &kparam, &nz, z, g, &st);
    err = crel(g[0], 2.5e-173);
    check("  the same on the imaginary axis", st == 0 && err < 1e-13, err);
    /* many moments of one eigenvalue at 0.4: the sum is 1 / (z - 0.4), by
     * w^n which stays in the range of double (100 moments) or not */
    {
      enum { NBIG = 5000 };
      static double complex mub[NBIG];
      const int nm[3] = {100, 600, NBIG};
      const char *name[3] = {"green: 100 moments", "green: 600 moments", "green: 5000 moments"};
      for (n = 0; n < NBIG; ++n) mub[n] = 1e250 * cos(n * acos(0.4));
      z[0] = 3.0 + 0.5 * I;
      for (i = 0; i < 3; ++i) {
        nmom = nm[i];
        komega_kpm_green(&nl, &nmom, mub, &emin, &emax, &margin, &k0, &kparam, &nz, z, g, &st);
        err = crel(g[0], 1e250 / (z[0] - 0.4));
        check(name[i], st == 0 && err < 1e-13, err);
      }
    }
    /* next to the real axis, below it: the advanced value, i.e. the
     * conjugate of the retarded one for real moments. (The branch was
     * decided by a rounded |zeta + s| < 1.) */
    nmom = 3; mu[0] = 1.0; mu[1] = 0.3; mu[2] = -0.2;
    nbad = 0; err = 0.0;
    for (i = 0; i < 397; ++i) { /* x = -0.99, ..., 0.99 */
      double x = -0.99 + 0.005 * i;
      z[0] = x;
      komega_kpm_green(&nl, &nmom, mu, &emin, &emax, &margin, &k1, &kparam, &nz, z, gr, &st);
      z[0] = x - 1e-20 * I;
      komega_kpm_green(&nl, &nmom, mu, &emin, &emax, &margin, &k1, &kparam, &nz, z, g, &st);
      if (st != 0 || !(crel(g[0], conj(gr[0])) < 1e-12)) nbad++;
      z[0] = x + 1e-20 * I;
      komega_kpm_green(&nl, &nmom, mu, &emin, &emax, &margin, &k1, &kparam, &nz, z, g, &st);
      if (st != 0 || !(crel(g[0], gr[0]) < 1e-12)) nbad++;
      err = fmax(err, crel(g[0], gr[0]));
    }
    check("green: Im z = -1e-20 / +1e-20 is advanced / retarded at 397 points", nbad == 0, (double)nbad);
    /* Im z / a underflows to zero: its sign still selects the branch */
    emin = -1e10; emax = 1e10;
    z[0] = 3e9;
    komega_kpm_green(&nl, &nmom, mu, &emin, &emax, &margin, &k1, &kparam, &nz, z, gr, &st);
    z[0] = 3e9 - 1e-320 * I;
    komega_kpm_green(&nl, &nmom, mu, &emin, &emax, &margin, &k1, &kparam, &nz, z, g, &st);
    err = crel(g[0], conj(gr[0]));
    check("green: Im z / a = -1e-330: advanced", st == 0 && cimag(gr[0]) < 0.0 && err < 1e-14, err);
    z[0] = 3e9 + 1e-320 * I;
    komega_kpm_green(&nl, &nmom, mu, &emin, &emax, &margin, &k1, &kparam, &nz, z, g, &st);
    err = crel(g[0], gr[0]);
    check("green: Im z / a = +1e-330: retarded", st == 0 && err < 1e-14, err);
    /* real z outside the interval, on both sides: real g = sum / (a s) */
    emin = -1.0; emax = 1.0; nmom = 1; mu[0] = 1.0;
    z[0] = -3.0;
    komega_kpm_green(&nl, &nmom, mu, &emin, &emax, &margin, &k0, &kparam, &nz, z, g, &st);
    err = crel(g[0], -1.0 / sqrt(8.0));
    z[0] = 3.0 - 1e-320 * I;
    komega_kpm_green(&nl, &nmom, mu, &emin, &emax, &margin, &k0, &kparam, &nz, z, gr, &st);
    err = fmax(err, crel(gr[0], 1.0 / sqrt(8.0)));
    check("green: real z outside the interval, s has the sign of zeta", st == 0 && err < 1e-14, err);
  }

  /* --- komega_kpm_dos --- */
  {
    int nl = 1, nmom = 2, ne = 1, k0 = 0;
    double emin = -1e10, emax = 1e10, margin = 0.0, kparam = 1.0, e[1] = {3e9};
    double complex d[1];
    /* 2 mu_1 = 3e308 overflows, the result does not */
    mu[0] = 1.5e308; mu[1] = -1.5e308 * I;
    komega_kpm_dos(&nl, &nmom, mu, &emin, &emax, &margin, &k0, &kparam, &ne, e, d, &st);
    err = crel(d[0], (1.5e298 - 0.9e298 * I) / (PI * sqrt(0.91)));
    check("dos: mu = 1.5e308 (1, -i), a = 1e10", st == 0 && err < 1e-14, err);
    /* subnormal moments, small a */
    emin = -1e-10; emax = 1e-10; e[0] = 3e-11;
    mu[0] = 1e-310; mu[1] = 0.0;
    komega_kpm_dos(&nl, &nmom, mu, &emin, &emax, &margin, &k0, &kparam, &ne, e, d, &st);
    err = crel(d[0], (creal(mu[0]) * 1e10) / (PI * sqrt(0.91)));
    check("dos: mu = 1e-310 (subnormal), a = 1e-10", st == 0 && err < 1e-14, err);
    emin = -1e-200; emax = 1e-200; e[0] = 3e-201; mu[0] = 1e200;
    komega_kpm_dos(&nl, &nmom, mu, &emin, &emax, &margin, &k0, &kparam, &ne, e, d, &st);
    check("dos: mu / a = 1e400: status 3", st == 3, (double)st);
    emin = -1e200; emax = 1e200; e[0] = 3e199; mu[0] = 1e-200;
    komega_kpm_dos(&nl, &nmom, mu, &emin, &emax, &margin, &k0, &kparam, &ne, e, d, &st);
    check("dos: mu / a = 1e-400: zero", st == 0 && d[0] == 0.0, cabs(d[0]));
  }
}

#if LDBL_MAX_EXP >= 16384
/* the formula of komega_kpm_green without a kernel, in long double (its
 * exponent range is +-4932 decades: nothing underflows in these tests) */
static long double complex green_ref(int nmom, const double complex *mu, int stride, double a, double b,
                                     double complex z) {
  long double complex zeta = ((long double complex)z - b) / a;
  long double complex s = csqrtl(zeta - 1.0L) * csqrtl(zeta + 1.0L);
  long double complex w = 1.0L / (zeta + s), sum = 0.0L, wn = 1.0L;
  int n;
  for (n = 0; n < nmom; ++n) {
    sum += (n ? 2.0L : 1.0L) * (long double complex)mu[stride * n] * wn;
    wn *= w;
  }
  return sum / s / a;
}
#endif

static void test_uniform(void) {
  int st, n, i;
  double err;
  int nl = 1, nmom, nz = 1, k0 = 0, k2 = 2;
  double emin = -1.0, emax = 1.0, margin = 0.0, kparam = 1.0;
  double complex mu[8], z[1], g[4];

  /* mu_0 + 2 mu_1 w = 1e-200 + 1e-150: the second term must not be dropped
   * as "200 binary digits below" the first */
  nmom = 2; mu[0] = 1e-200; mu[1] = 1.0; z[0] = 1e150;
  komega_kpm_green(&nl, &nmom, mu, &emin, &emax, &margin, &k0, &kparam, &nz, z, g, &st);
  err = crel(g[0], 1e-300);
  check("green: mu = (1e-200, 1), z = 1e150: g = 1e-300", st == 0 && err < 1e-14, err);
  /* a = 1e-200, zeta = 1e410: (mu_0 + mu_1 / zeta) / (a zeta) = 1.01e-310;
   * mu_0 is 408 decades below mu_1 and dominates */
  emin = -1e-200; emax = 1e-200; mu[0] = 1e-100; mu[1] = 1e308; z[0] = 1e210;
  komega_kpm_green(&nl, &nmom, mu, &emin, &emax, &margin, &k0, &kparam, &nz, z, g, &st);
  err = crel(g[0], 1.01e-310);
  check("green: mu = (1e-100, 1e308), a = 1e-200, z = 1e210: g = 1.01e-310 (subnormal)",
        st == 0 && err < 1e-10, err);
  emin = -1.0; emax = 1.0;

#if LDBL_MAX_EXP >= 16384
  /* mu_n zeta^(-n) for mu = (1e-50, 1e100, 1e220, 1e300): the term n = 3
   * is the largest at zeta = 1e50, n = 2 at 1e100, n = 1 at 1e140, n = 0 at
   * 1e200; 1e110 and 1e120 are the crossings */
  {
    const double zabs[7] = {1e50, 1e100, 1e110, 1e120, 1e140, 1e200, 3.0};
    int nbad = 0;
    nmom = 4; mu[0] = 1e-50; mu[1] = -1e100 * I; mu[2] = 1e220; mu[3] = 1e300 + 1e300 * I;
    err = 0.0;
    for (i = 0; i < 7; ++i)
      for (n = 0; n < 3; ++n) {
        double complex ref;
        z[0] = zabs[i] * (n == 0 ? 1.0 : n == 1 ? -0.6 + 0.8 * I : -1.0 * I);
        ref = (double complex)green_ref(nmom, mu, 1, 1.0, 0.0, z[0]);
        komega_kpm_green(&nl, &nmom, mu, &emin, &emax, &margin, &k0, &kparam, &nz, z, g, &st);
        if (st != 0 || !(crel(g[0], ref) < 1e-13)) nbad++;
        err = fmax(err, crel(g[0], ref));
      }
    check("green: each of four moments 100 decades apart dominates in turn", nbad == 0, err);
    /* zeros between them */
    mu[1] = 0.0; mu[2] = 0.0; nbad = 0; err = 0.0;
    for (i = 0; i < 7; ++i) {
      double complex ref;
      z[0] = zabs[i] * (0.6 - 0.8 * I);
      ref = (double complex)green_ref(nmom, mu, 1, 1.0, 0.0, z[0]);
      komega_kpm_green(&nl, &nmom, mu, &emin, &emax, &margin, &k0, &kparam, &nz, z, g, &st);
      if (st != 0 || !(crel(g[0], ref) < 1e-13)) nbad++;
      err = fmax(err, crel(g[0], ref));
    }
    check("green: mu = (1e-50, 0, 0, 1e300 (1 + i))", nbad == 0, err);
    mu[0] = 0.0; mu[3] = 0.0; mu[2] = 1e-300; z[0] = 1e-3 * I; /* only the third, small */
    komega_kpm_green(&nl, &nmom, mu, &emin, &emax, &margin, &k0, &kparam, &nz, z, g, &st);
    err = crel(g[0], (double complex)green_ref(nmom, mu, 1, 1.0, 0.0, z[0]));
    check("green: mu = (0, 0, 1e-300, 0)", st == 0 && err < 1e-13, err);
  }
  /* a scan over |z|: 30 moments of one eigenvalue at 0.4 a, a = 1e-100,
   * zeta = 10 ... 1e400; g = 1 / (z - 0.4 a) to the rounding error, since
   * |w|^30 < 1e-39. No step anywhere. */
  {
    enum { NS = 30 };
    double complex mus[NS];
    int nbad = 0, nmax = 0;
    double a = 1e-100;
    emin = -a; emax = a; nmom = NS;
    for (n = 0; n < NS; ++n) mus[n] = cos(n * acos(0.4));
    err = 0.0;
    for (i = 0; i <= 1560; ++i) {
      double complex ref;
      z[0] = pow(10.0, -99.0 + 0.25 * i) * ((i % 3 == 0) ? 1.0 : (i % 3 == 1) ? 0.8 + 0.6 * I : -I);
      if (!(cabs(z[0]) < 1e290)) break;
      ref = (double complex)green_ref(NS, mus, 1, a, 0.0, z[0]);
      komega_kpm_green(&nl, &nmom, mus, &emin, &emax, &margin, &k0, &kparam, &nz, z, g, &st);
      if (st != 0 || !(crel(g[0], ref) < 1e-13) || !(crel(g[0], 1.0 / (z[0] - 0.4 * a)) < 1e-13)) nbad++;
      err = fmax(err, crel(g[0], ref));
      nmax++;
    }
    check("green: scan of |zeta| from 10 to 1e390, 4 points per decade", nbad == 0 && nmax > 1500, err);
    emin = -1.0; emax = 1.0;
  }
#else
  if (myrank == 0) printf("skip   green: references in long double (its range is that of double here)\n");
#endif

  /* channels of the sizes 1e300 and 1e-300, and one which is zero */
  {
    enum { NC = 60 };
    static double complex mu3[3 * NC];
    double complex ex;
    int nl3 = 3;
    nmom = NC;
    for (n = 0; n < NC; ++n) {
      mu3[3 * n] = 1e300 * cos(n * acos(0.4));
      mu3[3 * n + 1] = 0.0;
      mu3[3 * n + 2] = 1e-300 * I * cos(n * acos(0.4));
    }
    z[0] = 3.0 + 0.5 * I;
    ex = 1.0 / (z[0] - 0.4);
    komega_kpm_green(&nl3, &nmom, mu3, &emin, &emax, &margin, &k0, &kparam, &nz, z, g, &st);
    err = fmax(crel(g[0], 1e300 * ex), crel(g[2], 1e-300 * I * ex));
    check("green: channels 1e300, 0 and 1e-300 i", st == 0 && err < 1e-13 && g[1] == 0.0, err);
    {
      double e1[1] = {0.3};
      double complex d[3];
      int ne = 1, k1 = 1;
      komega_kpm_dos(&nl3, &nmom, mu3, &emin, &emax, &margin, &k1, &kparam, &ne, e1, d, &st);
      check("dos: channels 1e300, 0 and 1e-300 i", st == 0 && d[1] == 0.0 && creal(d[0]) > 1e299
            && crel(d[2] * 1e300, I * (d[0] * 1e-300)) < 1e-14, crel(d[2] * 1e300, I * (d[0] * 1e-300)));
    }
  }

  /* Lorentz kernel with factors below the range of double:
   * g_1 = sinh(lambda / 2) / sinh(lambda) for nmom = 2 */
  {
    double e1[1];
    double complex d[1];
    int ne = 1;
    nmom = 2;
    /* the factor exp(-1500) is erased, the result is mu_0 / (pi a) */
    emin = -1e-300; emax = 1e-300; kparam = 3000.0; e1[0] = 0.0;
    mu[0] = 1e-300; mu[1] = 1e308;
    komega_kpm_dos(&nl, &nmom, mu, &emin, &emax, &margin, &k2, &kparam, &ne, e1, d, &st);
    err = crel(d[0], 1.0 / PI);
    check("dos: Lorentz, lambda = 3000: 1e-300 + 2 exp(-1500) 1e308 cos = 1e-300", st == 0 && err < 1e-14, err);
#if LDBL_MAX_EXP >= 16384
    {
      const double lam[9] = {199.0, 199.999999, 200.0, 200.000001, 201.0, 800.0, 2000.0, 3000.0, 10990.0};
      int nbad = 0;
      err = 0.0;
      /* only mu_1: 2 g_1 mu_1 x / (pi a sqrt(1 - x^2)) with x = 1/2; the
       * factor is evaluated in two ways below and above lambda / 2 = 100 */
      e1[0] = 5e-301; mu[0] = 0.0; mu[1] = 1.0;
      for (i = 0; i < 9; ++i) {
        long double l = lam[i], g1 = expl(-0.5L * l) * (-expm1l(-l)) / (-expm1l(-2.0L * l));
        long double ref = 2.0L * g1 * 0.5L / (3.14159265358979323846264338327950288L * 1e-300L * sqrtl(0.75L));
        kparam = lam[i];
        komega_kpm_dos(&nl, &nmom, mu, &emin, &emax, &margin, &k2, &kparam, &ne, e1, d, &st);
        if (ref < 1e-320L) { /* below the range: zero */
          if (st != 0 || cabs(d[0]) > 1e-300) nbad++;
        } else {
          if (st != 0 || !(crel(d[0], (double)ref) < 2e-12)) nbad++;
          err = fmax(err, crel(d[0], (double)ref));
        }
        z[0] = 3e-300 + 1e-300 * I;
        komega_kpm_green(&nl, &nmom, mu, &emin, &emax, &margin, &k2, &kparam, &nz, z, g, &st);
        {
          long double complex zeta = 3.0L + 1.0L * I, s = csqrtl(zeta - 1.0L) * csqrtl(zeta + 1.0L);
          long double complex gr = 2.0L * g1 / (zeta + s) / s / 1e-300L;
          if (cabsl(gr) >= 1e-320L) {
            if (st != 0 || !(crel(g[0], (double complex)gr) < 2e-12)) nbad++;
            err = fmax(err, crel(g[0], (double complex)gr));
          }
        }
      }
      check("dos, green: Lorentz factor exp(-lambda / 2) for lambda = 199 ... 10990", nbad == 0, err);
    }
#endif
    /* a kernel factor of 2**(-137) on a moment of 2**150: the product is
     * 5.5e3 against mu_0 = 1, and both count (a term must enter the sum
     * with the exponent of the product, not with that of the moment) */
    {
      double g1 = exp(-95.0);
      double complex zeta = 3.0 + 1.0 * I, sq = csqrt(zeta - 1.0) * csqrt(zeta + 1.0);
      emin = -1.0; emax = 1.0; kparam = 190.0; e1[0] = 0.5;
      mu[0] = 1.0; mu[1] = 1e45;
      komega_kpm_dos(&nl, &nmom, mu, &emin, &emax, &margin, &k2, &kparam, &ne, e1, d, &st);
      err = crel(d[0], (1.0 + 2.0 * g1 * 1e45 * 0.5) / (PI * sqrt(0.75)));
      z[0] = zeta;
      komega_kpm_green(&nl, &nmom, mu, &emin, &emax, &margin, &k2, &kparam, &nz, z, g, &i);
      err = fmax(err, crel(g[0], (1.0 + 2.0 * g1 * 1e45 / (zeta + sq)) / sq));
      check("dos, green: Lorentz factor exp(-95) on mu_1 = 1e45, mu_0 = 1", st == 0 && i == 0 && err < 1e-13, err);
    }
    /* the same in the middle of the sum of komega_kpm_green: three moments,
     * 2 g_1 mu_1 w and 2 g_2 mu_2 w^2 of the same size */
    {
      double ga = exp(-285.0 * (1.0 / 3.0)), gb = exp(-285.0 * (2.0 / 3.0));
      double complex zeta = 3.0 + 1.0 * I, sq = csqrt(zeta - 1.0) * csqrt(zeta + 1.0), w = 1.0 / (zeta + sq);
      nmom = 3; kparam = 285.0;
      mu[0] = 0.0; mu[1] = 1e45; mu[2] = 1e87 * I;
      z[0] = zeta;
      komega_kpm_green(&nl, &nmom, mu, &emin, &emax, &margin, &k2, &kparam, &nz, z, g, &st);
      err = crel(g[0], (2.0 * ga * mu[1] * w + 2.0 * gb * mu[2] * w * w) / sq);
      check("green: Lorentz factors exp(-95), exp(-190) on mu = (0, 1e45, 1e87 i)", st == 0 && err < 1e-12, err);
      nmom = 2;
    }
    /* the largest lambda: every factor but g_0 = 1 is zero */
    kparam = 1.7e308; mu[0] = 2.0; mu[1] = 1e308; emin = -1.0; emax = 1.0; e1[0] = 0.5;
    komega_kpm_dos(&nl, &nmom, mu, &emin, &emax, &margin, &k2, &kparam, &ne, e1, d, &st);
    err = crel(d[0], 2.0 / (PI * sqrt(0.75)));
    check("dos: Lorentz, lambda = 1.7e308", st == 0 && err < 1e-14, err);
  }
}

int main(int argc, char **argv) {
#ifdef KOMEGA_TEST_MPI
  int comm;
  MPI_Init(&argc, &argv);
  comm = (int)MPI_Comm_c2f(MPI_COMM_WORLD);
  comm_ptr = &comm;
  MPI_Comm_rank(MPI_COMM_WORLD, &myrank);
  MPI_Comm_size(MPI_COMM_WORLD, &nproc);
  lo = (int)((long)NG * myrank / nproc);
  hi = (int)((long)NG * (myrank + 1) / nproc);
#else
  (void)argc;
  (void)argv;
#endif
  test_moments();
  test_failures();
  test_with_solver();
  test_dos();
  test_green();
  test_small();
  test_extreme();
  test_uniform();
#ifdef KOMEGA_TEST_MPI
  MPI_Finalize();
#endif
  if (myrank == 0) {
    if (nfail == 0) printf("test_kpm: all checks passed\n");
    else printf("test_kpm: %d checks FAILED\n", nfail);
  }
  return nfail != 0;
}
