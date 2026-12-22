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
 *
 * Build as an MPI program with -DKOMEGA_TEST_MPI when the library was built
 * with -D__MPI; it can then be run on several processes.
 */
#ifdef KOMEGA_TEST_MPI
#include <mpi.h>
#endif
#include <complex.h>
#include <limits.h>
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
  komega_kpm_init(&ndim, &nl, &nmom, &emin, &emax, &margin, &idouble, status, comm_ptr);
  if (status[0] < 0) {
    free(v2);
    free(v12);
    return 0;
  }
  for (i = 0; i < ndim; ++i) v2[i] = rscale * rhs(lo + i);
  if (bad == 1 && myrank == nproc - 1) v2[ndim / 2] = NAN;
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
  check("NaN in r on one process: status 3", status[1] == 3 && status[0] == -1 && status[2] == 0
        && ncall == 1, (double)status[1]);
  ncall = run_moments(1.0, 1.0, EMIN0, EMAX0, 0.01, 0, NL, 64, 2, mu, status);
  check("NaN in v_l on one process: status 3", status[1] == 3 && status[0] == -3 && status[2] == 2
        && ncall == 3 && mu[NL * 2] == 0.0, (double)status[1]);
  ncall = run_moments(1.0, 1.0, EMIN0, EMAX0, 0.01, 1, 1, 64, 1, mu, status);
  check("NaN in r on one process, doubling: status 3", status[1] == 3 && status[0] == -1
        && ncall == 1, (double)status[1]);

  /* invalid arguments */
#define BAD_INIT(name, ND, NLV, NM, E0, E1, MG, ID) \
  do { \
    int nd_ = (ND); \
    nl = (NLV); nmom = (NM); emin = (E0); emax = (E1); margin = (MG); idouble = (ID); \
    komega_kpm_init(&nd_, &nl, &nmom, &emin, &emax, &margin, &idouble, status, comm_ptr); \
    check(name, status[0] == -1 && status[1] == 1, (double)status[1]); \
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
#undef BAD_INIT

  /* the whole range of double as the interval is accepted */
  nl = 1; nmom = 2; emin = -1.7e308; emax = 1.7e308; margin = 0.0; idouble = 0;
  komega_kpm_init(&ndim, &nl, &nmom, &emin, &emax, &margin, &idouble, status, comm_ptr);
  check("interval of the size of HUGE", status[0] == 0 && status[1] == 0, (double)status[1]);

  /* wrong order of the calls */
  komega_kpm_init(&ndim, &nl, &nmom, &emin, &emax, &margin, &idouble, status, comm_ptr);
  check("init twice: status 4", status[0] == -1 && status[1] == 4, (double)status[1]);
  komega_kpm_finalize();
  komega_kpm_update(one, one, v_l, mu, status);
  check("update without init: status 4", status[0] < 0 && status[1] == 4, (double)status[1]);
  nmom = 1; emin = EMIN0; emax = EMAX0;
  komega_kpm_init(&ndim, &nl, &nmom, &emin, &emax, &margin, &idouble, status, comm_ptr);
  {
    double complex *v = calloc((size_t)ndim + 1, sizeof(double complex));
    komega_kpm_update(v, v, v_l, mu, status);
    n = status[0];
    komega_kpm_update(v, v, v_l, mu, status);
    check("update after the end: status 4", n == -1 && status[0] < 0 && status[1] == 4
          && status[2] == 1, (double)status[1]);
    free(v);
  }
  komega_kpm_finalize();
  komega_kpm_finalize(); /* twice: harmless */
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
  check("green: - Im g / pi = dos on the interval (retarded)", k == 0 && status == 0 && err < 1e-13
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
#ifdef KOMEGA_TEST_MPI
  MPI_Finalize();
#endif
  if (myrank == 0) {
    if (nfail == 0) printf("test_kpm: all checks passed\n");
    else printf("test_kpm: %d checks FAILED\n", nfail);
  }
  return nfail != 0;
}
