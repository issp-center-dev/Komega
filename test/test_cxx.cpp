/*
 * ISSP Math Library - A library for solving linear systems in materials science
 * Copyright (C) 2016 Mitsuaki Kawamura
 *
 * The public headers in a C++ program.
 *
 * komega.h, komega_wrap.h and komega_expm_wrap.h are included in one C++
 * translation unit, and the solvers are called through the prototypes of
 * komega.h with the data kept in std::complex<double>:
 *
 *   1. shifted BiCG (komega_bicg_*): <i0|(z - H)^{-1}|i0> of a chain with an
 *      absorbing end (H is not Hermitian), against a direct solution;
 *   2. shifted CG for a real matrix (komega_cg_r_*), the same chain without
 *      the absorbing end and real shifts below the spectrum.
 *
 * What it checks: the headers compile as C++, and the names have C linkage
 * (without the extern "C" block of komega.h this program does not link).
 * std::complex<double> has the layout of "double _Complex" (two doubles:
 * real part, imaginary part), so that the arrays are passed with a cast.
 *
 * The program uses neither exceptions nor the C++ run-time library: the
 * object is linked by the Fortran compiler, like the tests in C.
 */
#include <cmath>
#include <complex>
#include <cstdio>
#include "komega.h"
#include "komega_wrap.h"
#include "komega_expm_wrap.h"

typedef std::complex<double> cplx;

static const int NSITE = 20;
static const int SITE0 = NSITE / 2;
static const double HOPPING = 1.0;

static double _Complex *c_ptr(cplx *p) { return reinterpret_cast<double _Complex *>(p); }

/* out = H v; gamma: H_{N-1,N-1} = -i gamma (sign = -1) or its conjugate (+1) */
static void matvec(const cplx *v, cplx *out, double gamma, double sign) {
  for (int i = 0; i < NSITE; i++) {
    out[i] = 0.0;
    if (i > 0) out[i] -= HOPPING * v[i - 1];
    if (i < NSITE - 1) out[i] -= HOPPING * v[i + 1];
  }
  out[NSITE - 1] += cplx(0.0, sign * gamma) * v[NSITE - 1];
}

/* <i0|(z - H)^{-1}|i0> by Gaussian elimination of the tridiagonal matrix */
static cplx direct(cplx z, double gamma) {
  cplx diag[NSITE], rhs[NSITE], x = 0.0;
  for (int i = 0; i < NSITE; i++) {
    diag[i] = z;
    rhs[i] = (i == SITE0) ? 1.0 : 0.0;
  }
  diag[NSITE - 1] += cplx(0.0, gamma);
  for (int i = 1; i < NSITE; i++) {
    cplx f = HOPPING / diag[i - 1];
    diag[i] -= f * HOPPING;
    rhs[i] -= f * rhs[i - 1];
  }
  for (int i = NSITE - 1; i >= SITE0; i--)
    x = (rhs[i] - (i < NSITE - 1 ? HOPPING * x : cplx(0.0))) / diag[i];
  return x;
}

static int check_bicg() {
  const int NZ = 5;
  const double gamma = 0.5;
  int ndim = NSITE, nl = 1, nz = NZ, itermax = 200, status[3] = {0, 0, 0};
  double threshold = 1e-12, res[NZ], err = 0.0;
  cplx z[NZ], x[NZ], v2[NSITE], v4[NSITE], v12[NSITE], v14[NSITE], r_l[1];

  for (int k = 0; k < NZ; k++) z[k] = cplx(-2.0 + k, 0.2);
  for (int i = 0; i < NSITE; i++) v2[i] = v4[i] = 0.0;
  v2[SITE0] = v4[SITE0] = 1.0;

  komega_bicg_init(&ndim, &nl, &nz, c_ptr(x), c_ptr(z), &itermax, &threshold, NULL);
  for (int iter = 0; iter < itermax; iter++) {
    r_l[0] = v2[SITE0];
    matvec(v2, v12, gamma, -1.0);
    matvec(v4, v14, gamma, +1.0);
    komega_bicg_update(c_ptr(v12), c_ptr(v2), c_ptr(v14), c_ptr(v4), c_ptr(x), c_ptr(r_l),
                       status);
    if (status[0] < 0) break;
  }
  komega_bicg_getresidual(res);
  komega_bicg_finalize();
  int ok = status[0] < 0 && status[1] == 0;
  for (int k = 0; k < NZ; k++) {
    double d = std::abs(x[k] - direct(z[k], gamma));
    if (!(d < 1e-10) || !(res[k] < 1e-10)) ok = 0; /* false also for a NaN, at any shift */
    if (d > err) err = d;
  }
  std::printf("%s bicg: status (%d,%d), max |G - G_direct| = %.1e\n", ok ? "ok" : "FAILED",
              status[0], status[1], err);
  return ok;
}

static int check_cg_r() {
  const int NZ = 3;
  int ndim = NSITE, nl = 1, nz = NZ, itermax = 200, status[3] = {0, 0, 0};
  double threshold = 1e-12, err = 0.0;
  double z[NZ] = {-4.0, -3.0, -2.5}, x[NZ], v2[NSITE], v12[NSITE], r_l[1];

  for (int i = 0; i < NSITE; i++) v2[i] = 0.0;
  v2[SITE0] = 1.0;
  komega_cg_r_init(&ndim, &nl, &nz, x, z, &itermax, &threshold, NULL);
  for (int iter = 0; iter < itermax; iter++) {
    r_l[0] = v2[SITE0];
    for (int i = 0; i < NSITE; i++) {
      v12[i] = 0.0;
      if (i > 0) v12[i] -= HOPPING * v2[i - 1];
      if (i < NSITE - 1) v12[i] -= HOPPING * v2[i + 1];
    }
    komega_cg_r_update(v12, v2, x, r_l, status);
    if (status[0] < 0) break;
  }
  komega_cg_r_finalize();
  int ok = status[0] < 0 && status[1] == 0;
  for (int k = 0; k < NZ; k++) {
    double d = std::abs(x[k] - direct(cplx(z[k], 0.0), 0.0));
    if (!(d < 1e-10)) ok = 0; /* false also for a NaN, at any shift */
    if (d > err) err = d;
  }
  std::printf("%s cg_r: status (%d,%d), max |x - x_direct| = %.1e\n", ok ? "ok" : "FAILED",
              status[0], status[1], err);
  return ok;
}

int main() {
  /* the status codes of the wrappers are visible from C++ */
  int nfail = (KOMEGA_CONVERGED != 0) + (KOMEGA_EXPM_FINISHED != 0);
  nfail += !check_bicg();
  nfail += !check_cg_r();
  if (nfail == 0) std::printf("test_cxx: all checks passed\n");
  else std::printf("test_cxx: %d checks FAILED\n", nfail);
  return nfail != 0;
}
