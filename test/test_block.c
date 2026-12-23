/*
 * ISSP Math Library - A library for solving linear systems in materials science
 * Copyright (C) 2016 Mitsuaki Kawamura
 *
 * Tests of the shifted block BiCG solver komega_bbicg_* (libkomega_block; run
 * by "make check", see run_tests.sh):
 *
 *  1. Random non-Hermitian H, several shifts, nrhs = 1, 2, 3: the projected
 *     solutions against a dense solution; a shadow block different from B.
 *  2. nrhs = 1 against komega_bicg.
 *  3. Scale: B, and H with the shifts, multiplied by 1e+-30, 1e+-120 and
 *     1e+-250.
 *  4. Blocks which become linearly dependent: at the start (status 6 from
 *     init), during the iteration with all the shifts converged (normal end)
 *     and before convergence (status 6).
 *  5. Breakdowns and bad data: singular u_k (2), W^dagger V singular (4),
 *     NaN (5), itermax (1), invalid arguments and a busy solver (7). x and v2
 *     must be untouched where the header says so.
 *     A calculation of komega_kpm_* in the middle of a block solve.
 *     The work space cannot be allocated (address-space limit, Linux): 7,
 *     nothing left allocated.
 *  6. End to end with komega_ss_eig: ring with doubly degenerate eigenvalues,
 *     nl = nrhs = 2.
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
#include <stdlib.h>
#include <string.h>
#include "komega.h"

#define PI 3.14159265358979323846
#define NMAX 60
#define SMAX 3
#define NLMAX 3
#define NZMAX 64

static int *comm_ptr = NULL;
static int nfail = 0;

static void check(const char *name, int ok, double err) {
  if (!ok) nfail++;
  printf("%s %s (error %.1e)\n", ok ? "ok    " : "FAILED", name, err);
  fflush(stdout);
}

/* deterministic pseudo-random numbers in (-1, 1) */
static unsigned long long seed = 20261223ULL;
static double rnd(void) {
  seed = seed * 6364136223846793005ULL + 1442695040888963407ULL;
  return (double)(seed >> 11) / 9007199254740992.0 * 2.0 - 1.0;
}
static double complex crnd(void) {
  double a = rnd(), b = rnd();
  return a + I * b;
}

/* out = H v or H^dagger v for a block of s vectors (dense H, column-major) */
static void matvec(int n, int s, const double complex *h, const double complex *v,
                   double complex *out, int dagger) {
  int i, j, b;
  for (b = 0; b < s; ++b)
    for (i = 0; i < n; ++i) {
      double complex t = 0.0;
      for (j = 0; j < n; ++j)
        t += (dagger ? conj(h[j + n * i]) : h[i + n * j]) * v[j + n * b];
      out[i + n * b] = t;
    }
}

/* Dense solution of (z - H) X = B by Gaussian elimination; X overwrites b. */
static void dense_solve(int n, int s, const double complex *h, double complex z,
                        double complex *b) {
  static double complex a[NMAX * NMAX];
  int i, j, k, c;
  for (j = 0; j < n; ++j)
    for (i = 0; i < n; ++i) a[i + n * j] = (i == j ? z : 0.0) - h[i + n * j];
  for (k = 0; k < n; ++k) {
    int p = k;
    for (i = k + 1; i < n; ++i)
      if (cabs(a[i + n * k]) > cabs(a[p + n * k])) p = i;
    if (p != k) {
      for (j = 0; j < n; ++j) { double complex t = a[k + n * j]; a[k + n * j] = a[p + n * j]; a[p + n * j] = t; }
      for (c = 0; c < s; ++c) { double complex t = b[k + n * c]; b[k + n * c] = b[p + n * c]; b[p + n * c] = t; }
    }
    for (i = k + 1; i < n; ++i) {
      double complex f = a[i + n * k] / a[k + n * k];
      for (j = k; j < n; ++j) a[i + n * j] -= f * a[k + n * j];
      for (c = 0; c < s; ++c) b[i + n * c] -= f * b[k + n * c];
    }
  }
  for (c = 0; c < s; ++c)
    for (i = n - 1; i >= 0; --i) {
      double complex t = b[i + n * c];
      for (j = i + 1; j < n; ++j) t -= a[i + n * j] * b[j + n * c];
      b[i + n * c] = t / a[i + n * i];
    }
}

/* ref[a + nl*(b + s*k)] = p_a^dagger (z_k - H)^{-1} B_b */
static void reference(int n, int s, int nl, int nz, const double complex *h,
                      const double complex *b, const double complex *p,
                      const double complex *z, double complex *ref) {
  static double complex xx[NMAX * SMAX];
  int a, c, i, k;
  for (k = 0; k < nz; ++k) {
    memcpy(xx, b, sizeof(double complex) * (size_t)(n * s));
    dense_solve(n, s, h, z[k], xx);
    for (c = 0; c < s; ++c)
      for (a = 0; a < nl; ++a) {
        double complex t = 0.0;
        for (i = 0; i < n; ++i) t += conj(p[i + n * a]) * xx[i + n * c];
        ref[a + nl * (c + s * k)] = t;
      }
  }
}

/* What to spoil in the iteration "at" (from 1; 0 = nothing); kpm: a whole
 * calculation of komega_kpm_* is done in that iteration */
typedef struct {
  int at;
  int nan_rl;
  int nan_v12;
  int kpm;
} fault_t;

/* A complete kernel polynomial calculation (moments of a diagonal matrix),
 * to be run in the middle of a block solve: komega_kpm_* keeps a state of
 * its own. Returns its status code, and mu[1] = <v|H/2|v> = 0.25 here. */
static int run_kpm(double complex *mu1) {
  enum { ND = 8, NMOM = 6 };
  double complex v2[ND], v12[ND], v_l[1], mu[NMOM];
  double emin = -2.0, emax = 2.0, margin = 0.0;
  int ndim = ND, nl = 1, nmom = NMOM, idouble = 0, st[3], i, ncall = 0;
  for (i = 0; i < ND; ++i) v2[i] = (i == 2) ? 1.0 : 0.0;
  for (i = 0; i < NMOM; ++i) mu[i] = 0.0;
  komega_kpm_init(&ndim, &nl, &nmom, &emin, &emax, &margin, &idouble, v2, st, comm_ptr);
  if (st[0] < 0) return 100 + st[1];
  for (;;) {
    v_l[0] = v2[2];
    for (i = 0; i < ND; ++i) v12[i] = (i == 2 ? 0.5 : -1.0) * v2[i];
    komega_kpm_update(v12, v2, v_l, mu, st);
    if (st[0] < 0 || ++ncall > 100) break;
  }
  komega_kpm_finalize();
  *mu1 = mu[1];
  return st[1];
}

/* The solver loop. Returns status[1]; *iter = number of iterations. */
static int solve(int n, int s, int nl, int nz, const double complex *h,
                 const double complex *b, const double complex *shadow,
                 const double complex *p, double complex *z, int itermax,
                 double threshold, double complex *x, int *status, const fault_t *fault,
                 double complex *v2_out) {
  static double complex v2[NMAX * SMAX], v4[NMAX * SMAX], v12[NMAX * SMAX], v14[NMAX * SMAX];
  static double complex r_l[NLMAX * SMAX];
  int a, c, i, it;
  memcpy(v2, b, sizeof(double complex) * (size_t)(n * s));
  memcpy(v4, shadow ? shadow : b, sizeof(double complex) * (size_t)(n * s));
  komega_bbicg_init(&n, &s, &nl, &nz, x, z, &itermax, &threshold, v2, v4, status, comm_ptr);
  if (status[1] != 0) return status[1];
  for (it = 1; it <= 100000; ++it) {
    matvec(n, s, h, v2, v12, 0);
    matvec(n, s, h, v4, v14, 1);
    for (c = 0; c < s; ++c)
      for (a = 0; a < nl; ++a) {
        double complex t = 0.0;
        for (i = 0; i < n; ++i) t += conj(p[i + n * a]) * v2[i + n * c];
        r_l[a + nl * c] = t;
      }
    if (fault && fault->at == it) {
      if (fault->nan_rl) r_l[nl * s - 1] = NAN;
      if (fault->nan_v12) v12[0] = NAN;
      if (fault->kpm) {
        double complex mu1 = 0.0;
        int code = run_kpm(&mu1);
        check("komega_kpm_* during a block solve", code == 0 && cabs(mu1 - 0.25) < 1e-14,
              code != 0 ? (double)code : cabs(mu1 - 0.25));
      }
    }
    if (v2_out) memcpy(v2_out, v2, sizeof(double complex) * (size_t)(n * s));
    komega_bbicg_update(v12, v2, v14, v4, x, r_l, status);
    if (status[0] < 0) break;
  }
  if (v2_out) { /* difference of v2 before and after the last call */
    double d = 0.0;
    for (i = 0; i < n * s; ++i) d = fmax(d, cabs(v2_out[i] - v2[i]));
    v2_out[0] = d;
  }
  return status[1];
}

static double maxdiff(int m, const double complex *a, const double complex *b, double scale) {
  double d = 0.0, r = 0.0;
  int i;
  for (i = 0; i < m; ++i) {
    d = fmax(d, cabs(a[i] * scale - b[i]));
    r = fmax(r, cabs(b[i]));
  }
  return (r > 0.0) ? d / r : d;
}

/* H = diagonal with a real spread + a non-Hermitian random part */
static void make_h(int n, double complex *h) {
  int i, j;
  for (j = 0; j < n; ++j)
    for (i = 0; i < n; ++i) h[i + n * j] = 0.5 / sqrt(n) * crnd() + (i == j ? 2.0 * i / n : 0.0);
}

/* shifts away from the spectrum (real parts 0 ... 2, radius about 0.5), so
 * that the iteration converges long before the space is exhausted */
static double complex zshift[4] = {-3.0 + 1.0 * I, 1.0 + 3.0 * I, 6.0 - 1.0 * I, 1.0 - 3.5 * I};

static void test_dense(void) {
  enum { N = 60, NL = 2, NZ = 4 };
  static double complex h[N * N], b[N * SMAX], sh[N * SMAX], p[N * NL];
  static double complex x[NL * SMAX * NZ], ref[NL * SMAX * NZ], xb[NL * NZ];
  double res[NZ], err, rmax;
  int status[3], s, i, k;
  char name[100];

  make_h(N, h);
  for (i = 0; i < N * SMAX; ++i) { b[i] = crnd(); sh[i] = crnd(); }
  for (i = 0; i < N * NL; ++i) p[i] = crnd();

  for (s = 1; s <= SMAX; ++s) {
    solve(N, s, NL, NZ, h, b, NULL, p, zshift, 200, 1e-12, x, status, NULL, NULL);
    komega_bbicg_getresidual(res);
    komega_bbicg_finalize();
    rmax = 0.0;
    for (k = 0; k < NZ; ++k) rmax = fmax(rmax, res[k]);
    reference(N, s, NL, NZ, h, b, p, zshift, ref);
    err = maxdiff(NL * s * NZ, x, ref, 1.0);
    sprintf(name, "dense solution, nrhs = %d (%d iterations)", s, -status[0]);
    check(name, status[0] < 0 && -status[0] * s < N && status[1] == 0 && err < 1e-10 && rmax <= 1e-12, err);
  }

  /* another module of the library used in the middle of the solve */
  {
    fault_t kpm = {5, 0, 0, 1};
    int it0;
    solve(N, 2, NL, NZ, h, b, NULL, p, zshift, 200, 1e-12, x, status, NULL, NULL);
    komega_bbicg_finalize();
    it0 = status[0];
    solve(N, 2, NL, NZ, h, b, NULL, p, zshift, 200, 1e-12, x, status, &kpm, NULL);
    komega_bbicg_finalize();
    reference(N, 2, NL, NZ, h, b, p, zshift, ref);
    err = maxdiff(NL * 2 * NZ, x, ref, 1.0);
    check("... and the block solve is not disturbed", status[1] == 0 && status[0] == it0 && err < 1e-10, err);
  }

  /* a shadow block which is not B */
  solve(N, 2, NL, NZ, h, b, sh, p, zshift, 200, 1e-12, x, status, NULL, NULL);
  komega_bbicg_finalize();
  reference(N, 2, NL, NZ, h, b, p, zshift, ref);
  err = maxdiff(NL * 2 * NZ, x, ref, 1.0);
  check("random shadow block, nrhs = 2", status[1] == 0 && err < 1e-10, err);

  /* nrhs = 1 against komega_bicg (normalized b: its threshold is absolute) */
  {
    static double complex bb[N], v2[N], v4[N], v12[N], v14[N], r_l[NL];
    int n = N, nl = NL, nz = NZ, itermax = 200, st[3], a, it;
    double thr = 1e-12, nrm = 0.0;
    for (i = 0; i < N; ++i) nrm += creal(b[i] * conj(b[i]));
    nrm = sqrt(nrm);
    for (i = 0; i < N; ++i) bb[i] = b[i] / nrm;
    solve(N, 1, NL, NZ, h, bb, NULL, p, zshift, 200, 1e-12, x, status, NULL, NULL);
    komega_bbicg_finalize();
    komega_bicg_init(&n, &nl, &nz, xb, zshift, &itermax, &thr, comm_ptr);
    memcpy(v2, bb, sizeof(v2));
    memcpy(v4, bb, sizeof(v4));
    for (it = 0; it < 200; ++it) {
      for (a = 0; a < NL; ++a) {
        r_l[a] = 0.0;
        for (i = 0; i < N; ++i) r_l[a] += conj(p[i + N * a]) * v2[i];
      }
      matvec(N, 1, h, v2, v12, 0);
      matvec(N, 1, h, v4, v14, 1);
      komega_bicg_update(v12, v2, v14, v4, xb, r_l, st);
      if (st[0] < 0) break;
    }
    komega_bicg_finalize();
    err = maxdiff(NL * NZ, x, xb, 1.0);
    sprintf(name, "nrhs = 1 against komega_bicg (%d and %d iterations)", -status[0], -st[0]);
    check(name, status[1] == 0 && st[1] == 0 && err < 1e-10, err);
  }
}

static void test_scale(void) {
  enum { N = 30, NL = 2, NZ = 4, S = 2 };
  static double complex h[N * N], b[N * S], p[N * NL], hs[N * N], bs[N * S], zs[NZ];
  static double complex x[NL * S * NZ], ref[NL * S * NZ];
  /* 1e+-250: the squares of the norms overflow and underflow */
  double scales[6] = {1e30, 1e-30, 1e120, 1e-120, 1e250, 1e-250}, err;
  int status[3], i, k, it0;
  char name[100];

  make_h(N, h);
  for (i = 0; i < N * S; ++i) b[i] = crnd();
  for (i = 0; i < N * NL; ++i) p[i] = crnd();
  reference(N, S, NL, NZ, h, b, p, zshift, ref);
  solve(N, S, NL, NZ, h, b, NULL, p, zshift, 200, 1e-12, x, status, NULL, NULL);
  komega_bbicg_finalize();
  it0 = status[0];

  for (k = 0; k < 6; ++k) {
    for (i = 0; i < N * S; ++i) bs[i] = b[i] * scales[k];
    solve(N, S, NL, NZ, h, bs, NULL, p, zshift, 200, 1e-12, x, status, NULL, NULL);
    komega_bbicg_finalize();
    err = maxdiff(NL * S * NZ, x, ref, 1.0 / scales[k]);
    sprintf(name, "B times %.0e", scales[k]);
    check(name, status[1] == 0 && status[0] == it0 && err < 1e-10, err);

    for (i = 0; i < N * N; ++i) hs[i] = h[i] * scales[k];
    for (i = 0; i < NZ; ++i) zs[i] = zshift[i] * scales[k];
    solve(N, S, NL, NZ, hs, b, NULL, p, zs, 200, 1e-12, x, status, NULL, NULL);
    komega_bbicg_finalize();
    err = maxdiff(NL * S * NZ, x, ref, scales[k]);
    sprintf(name, "H and z times %.0e", scales[k]);
    check(name, status[1] == 0 && status[0] == it0 && err < 1e-10, err);
  }
}

static void test_dependent(void) {
  enum { N = 6, NL = 3, NZ = 2, S = 3 };
  static double complex h[N * N], b[N * S], p[N * NL], x[NL * S * NZ], ref[NL * S * NZ];
  double complex z[NZ] = {0.3 + 1.0 * I, -2.0};
  int status[3], i, n = N, s = S, nl = NL, nz = NZ, itermax = 50;
  double thr = 1e-12, err;

  for (i = 0; i < N * N; ++i) h[i] = 0.0;
  for (i = 0; i < N; ++i) h[i + N * i] = 1.0 + i;
  for (i = 0; i < N * NL; ++i) p[i] = crnd();

  /* B: second column = 2 * first */
  for (i = 0; i < N; ++i) { b[i] = crnd(); b[i + N] = 2.0 * b[i]; b[i + 2 * N] = crnd(); }
  solve(N, S, NL, NZ, h, b, NULL, p, z, 50, 1e-12, x, status, NULL, NULL);
  check("dependent columns of B: status 6 from init", status[0] == -1 && status[1] == 6, 0.0);
  /* nothing is left allocated: the next init works without finalize */
  for (i = 0; i < N; ++i) b[i + N] = crnd();
  solve(N, S, NL, NZ, h, b, NULL, p, z, 50, 1e-12, x, status, NULL, NULL);
  komega_bbicg_finalize();
  reference(N, S, NL, NZ, h, b, p, z, ref);
  err = maxdiff(NL * S * NZ, x, ref, 1.0);
  check("init after a refused init; N = 6 exhausted in 2 iterations", status[1] == 0 && status[0] == -2 && err < 1e-10, err);

  /* N = 7 = 2 * 3 + 1: the third block has one new direction only. Without
   * deflation this cannot be finished: status 6 (or 0 if it is converged),
   * and never a wrong result with status 0. */
  {
    enum { M = 7 };
    static double complex hh[M * M], bb[M * S], pp[M * NL], rr[NL * S * NZ];
    make_h(M, hh);
    for (i = 0; i < M * S; ++i) bb[i] = crnd();
    for (i = 0; i < M * NL; ++i) pp[i] = crnd();
    solve(M, S, NL, NZ, hh, bb, NULL, pp, z, 50, 1e-12, x, status, NULL, NULL);
    komega_bbicg_finalize();
    reference(M, S, NL, NZ, hh, bb, pp, z, rr);
    err = maxdiff(NL * S * NZ, x, rr, 1.0);
    check("N = 7, nrhs = 3: status 6 at the partly new block, no stall",
          status[0] >= -3 && (status[1] == 6 || (status[1] == 0 && err < 1e-10)), (double)status[1]);
  }

  /* B = 0 */
  for (i = 0; i < N * S; ++i) b[i] = 0.0;
  solve(N, S, NL, NZ, h, b, NULL, p, z, 50, 1e-12, x, status, NULL, NULL);
  check("B = 0: status 6 from init", status[0] == -1 && status[1] == 6, 0.0);

  /* dependent shadow block */
  for (i = 0; i < N * S; ++i) b[i] = crnd();
  {
    static double complex sh[N * S];
    for (i = 0; i < N; ++i) { sh[i] = crnd(); sh[i + N] = sh[i]; sh[i + 2 * N] = crnd(); }
    solve(N, S, NL, NZ, h, b, sh, p, z, 50, 1e-12, x, status, NULL, NULL);
    check("dependent shadow block: status 6 from init", status[0] == -1 && status[1] == 6, 0.0);
  }

  /* B spans an invariant subspace: the new block is exactly zero in the
   * first iteration, and all the shifts are converged: normal end */
  for (i = 0; i < N * S; ++i) b[i] = 0.0;
  b[0] = 1.0; b[1 + N] = 2.0; b[2 + 2 * N] = -1.0;
  solve(N, S, NL, NZ, h, b, NULL, p, z, 50, 1e-12, x, status, NULL, NULL);
  komega_bbicg_finalize();
  reference(N, S, NL, NZ, h, b, p, z, ref);
  err = maxdiff(NL * S * NZ, x, ref, 1.0);
  check("invariant subspace: converged in 1 iteration", status[0] == -1 && status[1] == 0 && err < 1e-13, err);

  /* one column is an eigenvector, the others are not: the new block is
   * dependent before convergence, which this solver cannot continue */
  for (i = 0; i < N * S; ++i) b[i] = 0.0;
  b[0] = 1.0; b[1 + N] = 1.0; b[2 + N] = 1.0; b[3 + 2 * N] = 1.0; b[5 + 2 * N] = 1.0;
  solve(N, S, NL, NZ, h, b, NULL, p, z, 50, 1e-12, x, status, NULL, NULL);
  check("dependent block before convergence: status 6", status[0] == -1 && status[1] == 6, 0.0);
  /* the same when the eigenvector is not exact in floating point: columns
   * (e0 + e1) / sqrt(2) with H(0,0) = H(1,1) = 0.3 */
  {
    static double complex hh[N * N];
    komega_bbicg_finalize();
    for (i = 0; i < N * N; ++i) hh[i] = h[i];
    hh[0] = 0.3; hh[1 + N] = 0.3;
    for (i = 0; i < N * S; ++i) b[i] = 0.0;
    b[0] = 1.0; b[1] = 1.0; b[2 + N] = 1.0; b[3 + N] = 1.0; b[4 + 2 * N] = 1.0; b[5 + 2 * N] = 1.0;
    solve(N, S, NL, NZ, hh, b, NULL, p, z, 50, 1e-12, x, status, NULL, NULL);
    komega_bbicg_finalize();
    check("eigenvector up to rounding among the columns: status 6", status[0] == -1 && status[1] == 6, (double)status[1]);
    b[0] = 1.0; b[1] = 0.0; b[1 + N] = 1.0; b[2 + N] = 1.0; b[3 + N] = 0.0; b[3 + 2 * N] = 1.0; b[4 + 2 * N] = 0.0;
    solve(N, S, NL, NZ, h, b, NULL, p, z, 50, 1e-12, x, status, NULL, NULL);
  }
  /* the code is kept */
  {
    static double complex w[N * S], rl[NL * S];
    for (i = 0; i < N * S; ++i) w[i] = 0.0;
    for (i = 0; i < NL * S; ++i) rl[i] = 0.0;
    komega_bbicg_update(w, w, w, w, x, rl, status);
    check("further call returns the same code", status[0] < 0 && status[1] == 6, 0.0);
  }
  komega_bbicg_finalize();
  (void)n; (void)s; (void)nl; (void)nz; (void)itermax; (void)thr;
}

/* Address-space limit for the "no memory" test: Linux only (the limit is not
 * enforced everywhere, and the present size is read from /proc). */
#if defined(__linux__)
#include <sys/resource.h>
#include <unistd.h>
#if defined(__SANITIZE_ADDRESS__)
#define KOMEGA_TEST_ASAN 1
#elif defined(__has_feature)
#if __has_feature(address_sanitizer)
#define KOMEGA_TEST_ASAN 1
#endif
#endif
static struct rlimit as_saved;
/* Limit the address space to the present size + extra bytes; 0 if it could
 * not be done. */
static int limit_address_space(size_t extra) {
  FILE *fp;
  unsigned long pages = 0;
  long page = sysconf(_SC_PAGESIZE);
  struct rlimit lim;
#if defined(KOMEGA_TEST_ASAN)
  /* (this allocator aborts where malloc would return NULL) */
  (void)extra; (void)fp; (void)pages; (void)page; (void)lim;
  return 0;
#endif
  /* KOMEGA_TEST_NO_RLIMIT: for a run time which cannot work under the limit */
  if (getenv("KOMEGA_TEST_NO_RLIMIT") != NULL || page <= 0) return 0;
  fp = fopen("/proc/self/statm", "r");
  if (fp == NULL) return 0;
  if (fscanf(fp, "%lu", &pages) != 1) pages = 0;
  fclose(fp);
  if (pages == 0 || getrlimit(RLIMIT_AS, &as_saved) != 0) return 0;
  lim = as_saved;
  if (pages > (RLIM_INFINITY - (rlim_t)extra) / (rlim_t)page) return 0;
  lim.rlim_cur = (rlim_t)pages * (rlim_t)page + (rlim_t)extra;
  if (as_saved.rlim_max != RLIM_INFINITY && lim.rlim_cur > as_saved.rlim_max) return 0;
  return setrlimit(RLIMIT_AS, &lim) == 0;
}
static void restore_address_space(void) { setrlimit(RLIMIT_AS, &as_saved); }
#else
static int limit_address_space(size_t extra) { (void)extra; return 0; }
static void restore_address_space(void) {}
#endif

/* The work space cannot be allocated: status 7, nothing is left allocated
 * (the solver is not "busy" afterwards) and the next init works. nl is
 * large, so that three arrays of nl elements are needed (32 MB each), and
 * the address space is limited to 48 MB more than the present one: the
 * first of them is allocated, the next is not. */
static void test_no_memory(void) {
  enum { N = 2, NZ = 1, S = 1, NLBIG = 2000000 };
  double complex h[N * N] = {1.0, 0.0, 0.0, 3.0}, b[N] = {1.0, 1.0}, p[N] = {1.0, 0.5};
  double complex z[NZ] = {0.5 * I}, v2[N], v4[N], ref, xs[1];
  double complex *x = (double complex *)calloc((size_t)NLBIG, sizeof(double complex));
  int status[3], n = N, s = S, nl = NLBIG, nz = NZ, itermax = 10, limited, i;
  double thr = 1e-12;
  if (x == NULL) {
    check("no memory: buffer of the test", 0, 0.0);
    return;
  }
  for (i = 0; i < N; ++i) v2[i] = v4[i] = b[i];
  x[0] = 7.0;
  limited = limit_address_space((size_t)48 << 20);
  komega_bbicg_init(&n, &s, &nl, &nz, x, z, &itermax, &thr, v2, v4, status, comm_ptr);
  if (limited) restore_address_space();
  if (!limited || status[1] == 0) {
    printf("  skip  work space which cannot be allocated (no address-space limit here)\n");
    komega_bbicg_finalize();
    free(x);
    return;
  }
  check("work space cannot be allocated: status 7, x and v2 untouched",
        status[0] == -1 && status[1] == 7 && x[0] == 7.0 && v2[0] == b[0] && v2[1] == b[1], 0.0);
  free(x);
  /* nothing is held: a solve of another kind and a block solve both start */
  {
    double complex mu1;
    check("... komega_kpm_* afterwards", run_kpm(&mu1) == 0, 0.0);
  }
  solve(N, S, 1, NZ, h, b, NULL, p, z, 10, 1e-12, xs, status, NULL, NULL);
  komega_bbicg_finalize();
  reference(N, S, 1, NZ, h, b, p, z, &ref);
  check("... and the next block solve", status[1] == 0 && cabs(xs[0] - ref) < 1e-12, cabs(xs[0] - ref));
}

static void test_failures(void) {
  enum { N = 2, NL = 1, NZ = 3, S = 1 };
  double complex h[N * N] = {1.0, 0.0, 0.0, 3.0}, b[N] = {1.0, 1.0}, p[N] = {1.0, 0.5};
  double complex z[NZ] = {0.5 * I, 2.0, -1.0}, x[NL * S * NZ], v2d[N];
  double complex e1[N] = {1.0, 0.0}, e2[N] = {0.0, 1.0};
  int status[3], i, n = N, s = S, nl = NL, nz = NZ, itermax = 10, bad;
  double thr = 1e-12, d, badthr;
  fault_t fault = {0, 0, 0, 0};

  /* H = diag(1, 3), b = (1, 1): A_1 = 2, so that u_1 = z - A_1 = 0 at the
   * second shift z = 2 although 2 - H is regular */
  solve(N, S, NL, NZ, h, b, NULL, p, z, 10, 1e-12, x, status, NULL, v2d);
  komega_bbicg_finalize();
  d = creal(v2d[0]);
  for (i = 0; i < NL * S * NZ; ++i) d = fmax(d, cabs(x[i]));
  check("singular u_1 at shift 2: status 2, x and v2 untouched", status[0] == -1 && status[1] == 2 && status[2] == 2 && d == 0.0, d);

  /* shadow vector orthogonal to b */
  solve(N, S, NL, NZ, h, e1, e2, p, z, 10, 1e-12, x, status, NULL, v2d);
  komega_bbicg_finalize();
  d = creal(v2d[0]);
  for (i = 0; i < NL * S * NZ; ++i) d = fmax(d, cabs(x[i]));
  check("W^dagger V = 0: status 4, x and v2 untouched", status[0] == -1 && status[1] == 4 && d == 0.0, d);

  /* NaN in the projection and in H V */
  z[1] = 2.5;
  fault.at = 1; fault.nan_rl = 1;
  solve(N, S, NL, NZ, h, b, NULL, p, z, 10, 1e-12, x, status, &fault, v2d);
  d = creal(v2d[0]);
  for (i = 0; i < NL * S * NZ; ++i) d = fmax(d, cabs(x[i]));
  check("NaN in r_l: status 5, x and v2 untouched", status[0] == -1 && status[1] == 5 && d == 0.0, d);
  {
    double complex w[N] = {1.0, 0.0}, rl[1] = {0.0};
    komega_bbicg_update(w, w, w, w, x, rl, status);
    check("further call after NaN: status 5", status[0] < 0 && status[1] == 5, 0.0);
  }
  komega_bbicg_finalize();
  fault.nan_rl = 0; fault.nan_v12 = 1;
  solve(N, S, NL, NZ, h, b, NULL, p, z, 10, 1e-12, x, status, &fault, v2d);
  komega_bbicg_finalize();
  d = creal(v2d[0]);
  for (i = 0; i < NL * S * NZ; ++i) d = fmax(d, cabs(x[i]));
  check("NaN in H V: status 5, x and v2 untouched", status[0] == -1 && status[1] == 5 && d == 0.0, d);

  b[0] = NAN;
  solve(N, S, NL, NZ, h, b, NULL, p, z, 10, 1e-12, x, status, NULL, NULL);
  check("NaN in B: status 5 from init", status[0] == -1 && status[1] == 5, 0.0);
  b[0] = 1.0;

  /* itermax */
  {
    enum { M = 30 };
    static double complex hh[M * M], bb[M * 2], pp[M], xx[2 * NZ];
    make_h(M, hh);
    for (i = 0; i < M * 2; ++i) bb[i] = crnd();
    for (i = 0; i < M; ++i) pp[i] = crnd();
    solve(M, 2, 1, NZ, hh, bb, NULL, pp, z, 3, 1e-12, xx, status, NULL, NULL);
    komega_bbicg_finalize();
    check("itermax = 3: status 1", status[0] == -3 && status[1] == 1 && status[2] >= 1 && status[2] <= NZ, 0.0);
  }

  /* invalid arguments: nothing is touched, nothing is allocated */
  bad = 0;
  komega_bbicg_init(&n, &bad, &nl, &nz, x, z, &itermax, &thr, b, b, status, comm_ptr);
  check("nrhs = 0", status[0] == -1 && status[1] == 7, 0.0);
  komega_bbicg_init(&n, &s, &bad, &nz, x, z, &itermax, &thr, b, b, status, comm_ptr);
  check("nl = 0", status[0] == -1 && status[1] == 7, 0.0);
  komega_bbicg_init(&n, &s, &nl, &bad, x, z, &itermax, &thr, b, b, status, comm_ptr);
  check("nz = 0", status[0] == -1 && status[1] == 7, 0.0);
  bad = -1;
  komega_bbicg_init(&bad, &s, &nl, &nz, x, z, &itermax, &thr, b, b, status, comm_ptr);
  check("ndim < 0", status[0] == -1 && status[1] == 7, 0.0);
  komega_bbicg_init(&n, &s, &nl, &nz, x, z, &bad, &thr, b, b, status, comm_ptr);
  check("itermax < 0", status[0] == -1 && status[1] == 7, 0.0);
  badthr = -1.0;
  komega_bbicg_init(&n, &s, &nl, &nz, x, z, &itermax, &badthr, b, b, status, comm_ptr);
  check("threshold < 0", status[0] == -1 && status[1] == 7, 0.0);
  badthr = NAN;
  komega_bbicg_init(&n, &s, &nl, &nz, x, z, &itermax, &badthr, b, b, status, comm_ptr);
  check("threshold = NaN", status[0] == -1 && status[1] == 7, 0.0);
  z[0] = NAN;
  komega_bbicg_init(&n, &s, &nl, &nz, x, z, &itermax, &thr, b, b, status, comm_ptr);
  check("NaN in z", status[0] == -1 && status[1] == 7, 0.0);
  z[0] = 0.5 * I;

  /* not initialized, busy */
  {
    double complex w[N] = {1.0, 0.0}, rl[1] = {0.0}, v2[N], v4[N], xb[NZ];
    double res[NZ] = {-1.0, -1.0, -1.0};
    komega_bbicg_update(w, w, w, w, x, rl, status);
    check("update without init: status 7", status[0] < 0 && status[1] == 7, 0.0);
    komega_bbicg_getresidual(res);
    check("getresidual without init does nothing", res[0] == -1.0, 0.0);
    komega_bbicg_finalize();
    komega_bbicg_finalize();

    memcpy(v2, b, sizeof(v2));
    memcpy(v4, b, sizeof(v4));
    komega_bbicg_init(&n, &s, &nl, &nz, x, z, &itermax, &thr, v2, v4, status, comm_ptr);
    check("init", status[0] == 0 && status[1] == 0, 0.0);
    komega_bbicg_init(&n, &s, &nl, &nz, x, z, &itermax, &thr, v2, v4, status, comm_ptr);
    check("second init while active: status 7", status[0] == -1 && status[1] == 7, 0.0);
    /* the first solve is still usable */
    matvec(N, 1, h, v2, w, 0);
    {
      double complex w2[N];
      matvec(N, 1, h, v4, w2, 1);
      rl[0] = conj(p[0]) * v2[0] + conj(p[1]) * v2[1];
      komega_bbicg_update(w, v2, w2, v4, x, rl, status);
    }
    check("the active solve goes on", status[1] == 0, 0.0);
    komega_bbicg_finalize();

    /* another solver of the library is active */
    komega_bicg_init(&n, &nl, &nz, xb, z, &itermax, &thr, comm_ptr);
    komega_bbicg_init(&n, &s, &nl, &nz, x, z, &itermax, &thr, v2, v4, status, comm_ptr);
    check("init while komega_bicg is active: status 7", status[0] == -1 && status[1] == 7, 0.0);
    komega_bicg_finalize();
  }
}

/* Ring of N sites, hopping 1: E_k = -2 cos(2 pi k / N), doubly degenerate
 * for 0 < k < N/2. Block solve from two sites, then komega_ss_eig (nl = 2):
 * each eigenvalue inside the circle must appear twice, and the weights of a
 * pair add up to the projector, (2/N) cos(2 pi k (i - j) / N). */
static void test_ring_ss(void) {
  enum { N = 24, S = 2, NQ = 64, NMOM = 8 };
  static double complex h[N * N], b[N * S], g[S * S * NQ], z[NQ], eig[S * NMOM], w[S * S * S * NMOM];
  int site[S] = {0, 5}, status[3], sst[2], i, k, a, c, nq = NQ, nl = S, nmom = NMOM, neig = -1;
  double complex center = 0.76;
  double radius = 0.45, tol = 1e-12, erre = 0.0, errw = 0.0;
  int kin[2] = {7, 8}; /* E = 0.5176..., 1.0 */

  for (i = 0; i < N * N; ++i) h[i] = 0.0;
  for (i = 0; i < N; ++i) {
    h[i + N * ((i + 1) % N)] = -1.0;
    h[((i + 1) % N) + N * i] = -1.0;
  }
  for (i = 0; i < N * S; ++i) b[i] = 0.0;
  for (c = 0; c < S; ++c) b[site[c] + N * c] = 1.0;

  komega_ss_points(&nq, &center, &radius, z);
  solve(N, S, S, NQ, h, b, NULL, b, z, 100, 1e-13, g, status, NULL, NULL);
  komega_bbicg_finalize();
  check("ring: block solve at the quadrature points", status[0] < 0 && status[1] == 0, (double)status[1]);

  komega_ss_eig(&nq, &nl, &center, &radius, g, &nmom, &tol, &neig, eig, w, sst);
  if (sst[0] == 0 && neig == 4) {
    for (k = 0; k < 2; ++k) {
      double e = -2.0 * cos(2.0 * PI * kin[k] / N);
      erre = fmax(erre, fmax(cabs(eig[2 * k] - e), cabs(eig[2 * k + 1] - e)));
      for (a = 0; a < S; ++a)
        for (c = 0; c < S; ++c) {
          double complex sum = w[a + S * (c + S * (2 * k))] + w[a + S * (c + S * (2 * k + 1))];
          double exact = 2.0 / N * cos(2.0 * PI * kin[k] * (site[a] - site[c]) / N);
          errw = fmax(errw, cabs(sum - exact));
        }
    }
  } else {
    erre = errw = 1.0;
  }
  check("ring: each degenerate eigenvalue found twice", sst[0] == 0 && neig == 4 && erre < 1e-9, erre);
  check("ring: weights of a pair add up to the projector", errw < 1e-9, errw);
}

int main(int argc, char **argv) {
#ifdef KOMEGA_TEST_MPI
  int comm;
  MPI_Init(&argc, &argv);
  comm = (int)MPI_Comm_c2f(MPI_COMM_WORLD);
  comm_ptr = &comm;
#else
  (void)argc;
  (void)argv;
#endif
  test_dense();
  test_scale();
  test_dependent();
  test_failures();
  test_no_memory();
  test_ring_ss();
#ifdef KOMEGA_TEST_MPI
  MPI_Finalize();
#endif
  if (nfail == 0) printf("test_block: all checks passed\n");
  else printf("test_block: %d checks FAILED\n", nfail);
  return nfail != 0;
}
