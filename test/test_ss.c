/*
 * ISSP Math Library - A library for solving linear systems in materials science
 * Copyright (C) 2016 Mitsuaki Kawamura
 *
 * Tests of the Sakurai-Sugiura routines komega_ss_points / komega_ss_eig
 * (libkomega_ss; run by "make check", see run_tests.sh):
 *
 *  1. Quadrature points.
 *  2. Resolvent made of known poles and residues, some of them outside the
 *     circle (nl = 1): eigenvalues, weights, and the rank (= number of poles).
 *  3. Block version (nl = 2) with a doubly degenerate eigenvalue: both copies
 *     are found, and their weights add up to the residue.
 *  4. End to end: tight-binding chain, resolvent at the quadrature points
 *     from komega_bicg; eigenvalues 2 cos(k pi / (n+1)) inside the circle and
 *     weights |<phi_k|b>|^2.
 *  5. Invalid arguments, NaN in the input, and a vanishing resolvent.
 *
 * Build as an MPI program (single process) with -DKOMEGA_TEST_MPI when the
 * library was built with -D__MPI.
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

static int *comm_ptr = NULL;
static int nfail = 0;

static void check(const char *name, int ok, double err) {
  if (!ok) nfail++;
  printf("%s %s (error %.1e)\n", ok ? "ok    " : "FAILED", name, err);
  fflush(stdout);
}

static void test_points(void) {
  int nq = 4, j;
  double complex center = 1.0 + 2.0 * I, z[4];
  double radius = 0.5, err = 0.0;
  komega_ss_points(&nq, &center, &radius, z);
  for (j = 0; j < nq; ++j) {
    double th = 2 * PI * (j + 0.5) / nq;
    double d = cabs(z[j] - (center + radius * (cos(th) + I * sin(th))));
    if (!(d <= err)) err = d;
  }
  check("quadrature points", err < 1e-14, err);
}

/* nl = 1: three poles inside the circle |z - 0.1| < 1 and two outside.
 * The eigenvalues must not depend on the scale of the resolvent, and the
 * weights are proportional to it (scale = 1e200, 1e-200: no overflow or
 * underflow in the normalization by the singular values). */
static void test_scalar(double scale) {
  enum { NQ = 32, NP = 5, NMOM = 8 };
  int nq = NQ, nl = 1, nmom = NMOM, neig = -1, status[2], i, j;
  double complex center = 0.1, z[NQ], g[NQ], eig[NMOM], weight[NMOM];
  double complex pole[NP] = {-0.6, 0.2 + 0.3 * I, 0.7, 1.4, -1.5 - 0.5 * I};
  double complex res[NP] = {0.5, 1.0 - 0.2 * I, 2.0, 3.0, 1.5};
  int order[3] = {0, 1, 2}; /* inside, sorted by the real part */
  double radius = 1.0, tol = 1e-10, err = 0.0;
  char name[80];

  komega_ss_points(&nq, &center, &radius, z);
  for (j = 0; j < nq; ++j) {
    g[j] = 0;
    for (i = 0; i < NP; ++i) g[j] += res[i] / (z[j] - pole[i]);
    g[j] *= scale;
  }
  komega_ss_eig(&nq, &nl, &center, &radius, g, &nmom, &tol, &neig, eig, weight, status);
  if (neig == 3)
    for (i = 0; i < 3; ++i) {
      double d = fmax(cabs(eig[i] - pole[order[i]]), cabs(weight[i] / scale - res[order[i]]));
      if (!(d <= err)) err = d;
    }
  sprintf(name, "poles and residues, nl = 1, scale %.0e", scale);
  check(name, status[0] == 0 && neig == 3 && err < 1e-9, err);
  sprintf(name, "rank = number of poles, scale %.0e", scale);
  check(name, status[1] == NP, (double)status[1]);
}

/* nl = 2: eigenvalue 0.3 with a rank-2 residue (doubly degenerate), a simple
 * one at -0.4, and one outside the circle |z| < 1 */
static void test_block(void) {
  enum { NQ = 32, NMOM = 6, NL = 2 };
  int nq = NQ, nl = NL, nmom = NMOM, neig = -1, status[2], i, j, a, b, ndeg = 0;
  double complex center = 0.0, z[NQ], g[NL * NL * NQ], eig[NL * NMOM], weight[NL * NL * NL * NMOM];
  double complex rdeg[4] = {2.0, 0.5 - 0.5 * I, 0.5 + 0.5 * I, 1.0};  /* rank 2, [a + 2 b] */
  double complex u1[2] = {1.0, 0.5 * I}, uo[2] = {0.3, 1.0};          /* rank 1: u u^dagger */
  double complex sum[4] = {0, 0, 0, 0}, simple[4] = {0, 0, 0, 0};
  double radius = 1.0, tol = 1e-10, err = 0.0, d;

  komega_ss_points(&nq, &center, &radius, z);
  for (j = 0; j < nq; ++j)
    for (b = 0; b < 2; ++b)
      for (a = 0; a < 2; ++a)
        g[a + 2 * (b + 2 * j)] = rdeg[a + 2 * b] / (z[j] - 0.3)
                               + u1[a] * conj(u1[b]) / (z[j] + 0.4)
                               + uo[a] * conj(uo[b]) / (z[j] - 1.3);
  komega_ss_eig(&nq, &nl, &center, &radius, g, &nmom, &tol, &neig, eig, weight, status);
  for (i = 0; i < neig && neig <= NL * NMOM; ++i) {
    if (cabs(eig[i] - 0.3) < 1e-7) {
      ndeg++;
      for (a = 0; a < 4; ++a) sum[a] += weight[a + 4 * i];
    } else if (cabs(eig[i] + 0.4) < 1e-7) {
      for (a = 0; a < 4; ++a) simple[a] += weight[a + 4 * i];
    }
  }
  for (b = 0; b < 2; ++b)
    for (a = 0; a < 2; ++a) {
      d = cabs(sum[a + 2 * b] - rdeg[a + 2 * b]);
      if (!(d <= err)) err = d;
      d = cabs(simple[a + 2 * b] - u1[a] * conj(u1[b]));
      if (!(d <= err)) err = d;
    }
  check("degenerate eigenvalue, nl = 2", status[0] == 0 && neig == 3 && ndeg == 2 && err < 1e-9, err);
}

/* Chain of N sites with hopping -1; g(z) = <b|(z - H)^{-1}|b> from komega_bicg */
static void test_chain(void) {
  enum { N = 12, NQ = 32, NMOM = 12 };
  int n = N, nq = NQ, nl = 1, nmom = NMOM, itermax = 200, neig = -1, status[2];
  int st[3] = {0, 0, 0}, i, k, step, nin = 0;
  double complex center = 0.3, z[NQ], g[NQ], eig[NMOM], weight[NMOM];
  double complex r[N], s[N], hr[N], hs[N], r_l[1];
  double b[N], exact_e[N], exact_w[N], radius = 0.45, tol = 1e-12, threshold = 1e-13;
  double err_e = 0.0, err_w = 0.0;

  for (i = 0; i < N; ++i) {
    b[i] = 1.0 / (1.0 + i) + 0.1 * ((i * 7) % 5);
    r[i] = s[i] = b[i];
  }
  komega_ss_points(&nq, &center, &radius, z);
  komega_bicg_init(&n, &nl, &nq, g, z, &itermax, &threshold, comm_ptr);
  for (step = 0; step < itermax && st[0] >= 0; ++step) {
    for (i = 0; i < N; ++i) {
      hr[i] = -(i > 0 ? r[i - 1] : 0) - (i < N - 1 ? r[i + 1] : 0);
      hs[i] = -(i > 0 ? s[i - 1] : 0) - (i < N - 1 ? s[i + 1] : 0);
    }
    r_l[0] = 0;
    for (i = 0; i < N; ++i) r_l[0] += b[i] * r[i];
    komega_bicg_update(hr, r, hs, s, g, r_l, st);
  }
  komega_bicg_finalize();
  check("chain: komega_bicg converged at the quadrature points", st[0] < 0 && st[1] == 0, (double)st[1]);

  /* exact eigenvalues inside the circle, in ascending order */
  for (k = N; k >= 1; --k) {
    double e = 2 * cos(k * PI / (N + 1)), c = 0;
    if (fabs(e - creal(center)) >= radius) continue;
    /* the eigenvector of the hopping -1 chain with the eigenvalue e */
    for (i = 0; i < N; ++i)
      c += sqrt(2.0 / (N + 1)) * sin((i + 1) * (N + 1 - k) * PI / (N + 1)) * b[i];
    exact_e[nin] = e;
    exact_w[nin] = c * c;
    nin++;
  }
  komega_ss_eig(&nq, &nl, &center, &radius, g, &nmom, &tol, &neig, eig, weight, status);
  if (neig == nin)
    for (i = 0; i < nin; ++i) {
      double d = cabs(eig[i] - exact_e[i]);
      if (!(d <= err_e)) err_e = d;
      d = cabs(weight[i] - exact_w[i]);
      if (!(d <= err_w)) err_w = d;
    }
  check("chain: eigenvalues inside the circle", status[0] == 0 && nin == 2 && neig == nin && err_e < 1e-8, err_e);
  check("chain: weights |<phi|b>|^2", neig == nin && err_w < 1e-8, err_w);
}

static void test_arguments(void) {
  enum { NQ = 8, NMOM = 2 };
  int nq = NQ, nl = 1, nmom = NMOM, neig = -1, status[2], bad, j;
  double complex center = 0.0, g[NQ], eig[NMOM], weight[NMOM];
  double radius = 1.0, tol = 1e-10, x;

  for (j = 0; j < NQ; ++j) g[j] = 0;
  komega_ss_eig(&nq, &nl, &center, &radius, g, &nmom, &tol, &neig, eig, weight, status);
  check("vanishing resolvent: no eigenvalue, rank 0", status[0] == 0 && status[1] == 0 && neig == 0, 0.0);

  /* a constant (no pole): the moments are rounding errors only, whatever the
   * scale; and the sums must not overflow for the largest finite values */
  for (j = 0; j < NQ; ++j) g[j] = 0.7 - 0.2 * I;
  komega_ss_eig(&nq, &nl, &center, &radius, g, &nmom, &tol, &neig, eig, weight, status);
  check("constant resolvent: no eigenvalue, rank 0", status[0] == 0 && status[1] == 0 && neig == 0, (double)status[1]);
  for (j = 0; j < NQ; ++j) g[j] = 1e308;
  komega_ss_eig(&nq, &nl, &center, &radius, g, &nmom, &tol, &neig, eig, weight, status);
  check("constant resolvent 1e308: no eigenvalue, rank 0", status[0] == 0 && status[1] == 0 && neig == 0, (double)status[1]);

  /* two independent channels of very different size: G11 = 1e8 / (z - 100)
   * (no pole inside), G22 = 1e-9 / z. The pole at 0 must not be taken for
   * rounding noise of the large channel. Also with the channels swapped in
   * size, and with tol = 0. */
  {
    int n64 = 64, two = 2, k;
    double one = 1.0, tol0 = 0.0;
    double complex zero = 0.0;
    double big[2] = {1e8, 1e-8}, small[2] = {1e-9, 1e9};
    double complex zz[64], gg[4 * 64], e2[4], w2[16];
    komega_ss_points(&n64, &zero, &one, zz);
    for (k = 0; k < 2; ++k) {
      for (j = 0; j < 4 * 64; ++j) gg[j] = 0.0;
      for (j = 0; j < 64; ++j) {
        gg[0 + 2 * (0 + 2 * j)] = big[k] / (zz[j] - 100.0);
        gg[1 + 2 * (1 + 2 * j)] = small[k] / zz[j];
      }
      komega_ss_eig(&n64, &two, &zero, &one, gg, &two, &tol0, &neig, e2, w2, status);
      x = (neig == 1) ? fmax(cabs(e2[0]), fmax(cabs(w2[3] / small[k] - 1.0),
                                               cabs(w2[0]) / small[k])) : 1.0;
      check("pole in the small channel of two", status[0] == 0 && neig == 1 && status[1] == 1 && x < 1e-10, x);
    }
  }

  /* the pole only in an off-diagonal element, next to a huge element without
   * a pole inside: G11 = 1e32 / (z - 100), G12 = 1 / z, second row zero; and
   * the transpose. */
  {
    int n64 = 64, two = 2, k;
    double one = 1.0, tol0 = 0.0;
    double complex zero = 0.0;
    double complex zz[64], gg[4 * 64], e2[4], w2[16];
    komega_ss_points(&n64, &zero, &one, zz);
    for (k = 0; k < 2; ++k) {
      int off = (k == 0) ? 2 : 1; /* (a,b) = (0,1) or (1,0) */
      for (j = 0; j < 4 * 64; ++j) gg[j] = 0.0;
      for (j = 0; j < 64; ++j) {
        gg[0 + 4 * j] = 1e32 / (zz[j] - 100.0);
        gg[off + 4 * j] = 1.0 / zz[j];
      }
      komega_ss_eig(&n64, &two, &zero, &one, gg, &two, &tol0, &neig, e2, w2, status);
      x = (neig == 1) ? fmax(cabs(e2[0]), cabs(w2[off] - 1.0)) : 1.0;
      check("pole only in an off-diagonal element", status[0] == 0 && neig == 1 && x < 1e-10, x);
    }
  }

  /* the result must not depend on the lengths of the vectors u_a and v_b:
   * g(a,b) -> d1(a) g(a,b) d2(b) for a full 2x2 g with three poles inside
   * and a background */
  {
    int n64 = 64, two = 2, four = 4, k, a, b, neig0, rank0;
    double one = 1.0, tol0 = 0.0;
    double complex zero = 0.0;
    double d1[2] = {1e30, 1e-20}, d2[2] = {1e-25, 1e40};
    double complex pole[4] = {0.3, -0.5 + 0.2 * I, 0.1 - 0.6 * I, 3.0};
    double complex ra[4][2] = {{1.0, 0.5}, {0.3 * I, 1.0}, {1.0, -1.0}, {2.0, 1.0}};
    double complex rb[4][2] = {{1.0, -0.2}, {0.7, 1.0}, {0.4, 0.4 * I}, {1.0, 3.0}};
    double complex zz[64], g0[4 * 64], gg[4 * 64], e0[8], w0[32], e2[8], w2[32];
    komega_ss_points(&n64, &zero, &one, zz);
    for (j = 0; j < 64; ++j)
      for (a = 0; a < 2; ++a)
        for (b = 0; b < 2; ++b) {
          g0[a + 2 * (b + 2 * j)] = 0.0;
          for (k = 0; k < 4; ++k) g0[a + 2 * (b + 2 * j)] += ra[k][a] * rb[k][b] / (zz[j] - pole[k]);
          gg[a + 2 * (b + 2 * j)] = d1[a] * g0[a + 2 * (b + 2 * j)] * d2[b];
        }
    komega_ss_eig(&n64, &two, &zero, &one, g0, &four, &tol0, &neig0, e0, w0, status);
    rank0 = status[1];
    x = 1.0;
    if (neig0 == 3) {
      x = 0.0;
      for (k = 0; k < 3; ++k) { /* sorted by the real part: poles 1, 2, 0 */
        int kp = (k == 0) ? 1 : (k == 1) ? 2 : 0;
        x = fmax(x, cabs(e0[k] - pole[kp]));
        for (a = 0; a < 2; ++a)
          for (b = 0; b < 2; ++b) x = fmax(x, cabs(w0[a + 2 * (b + 2 * k)] - ra[kp][a] * rb[kp][b]));
      }
    }
    check("2x2 with three poles inside", status[0] == 0 && neig0 == 3 && x < 1e-10, x);
    komega_ss_eig(&n64, &two, &zero, &one, gg, &four, &tol0, &neig, e2, w2, status);
    x = 1.0;
    if (neig == neig0) {
      x = 0.0;
      for (k = 0; k < neig; ++k) {
        x = fmax(x, cabs(e2[k] - e0[k]));
        for (a = 0; a < 2; ++a)
          for (b = 0; b < 2; ++b)
            x = fmax(x, cabs(w2[a + 2 * (b + 2 * k)] / (d1[a] * d2[b]) - w0[a + 2 * (b + 2 * k)]));
      }
    }
    check("the same with other lengths of u and v", status[0] == 0 && neig == neig0 && status[1] == rank0 && x < 1e-10, x);
  }

  /* a sparse pattern for which the scaling exponents form a long chain:
   * 64 channels, G(j,j) = G(j-1,j) = 1/z, G(31,31) = 1/(z - 0.5), with the
   * columns 0..31 times 2^-1000 and 32..63 times 2^1000. The result must be
   * that of the unscaled input. */
  {
    int n32 = 32, n64 = 64, two = 2, k, a, neig0, rank0;
    double one = 1.0, tol12 = 1e-12;
    double complex zero = 0.0;
    double complex zz[32];
    double complex *g0 = calloc((size_t)64 * 64 * 32, sizeof(double complex));
    double complex *gs = calloc((size_t)64 * 64 * 32, sizeof(double complex));
    double complex *e0 = calloc(128, sizeof(double complex));
    double complex *e2 = calloc(128, sizeof(double complex));
    double complex *w0 = calloc((size_t)64 * 64 * 128, sizeof(double complex));
    double complex *w2 = calloc((size_t)64 * 64 * 128, sizeof(double complex));
    komega_ss_points(&n32, &zero, &one, zz);
    for (j = 0; j < 32; ++j)
      for (k = 0; k < 64; ++k) {
        g0[k + 64 * (k + 64 * j)] = (k == 31) ? 1.0 / (zz[j] - 0.5) : 1.0 / zz[j];
        if (k > 0) g0[(k - 1) + 64 * (k + 64 * j)] = 1.0 / zz[j];
        for (a = 0; a < 64; ++a)
          gs[a + 64 * (k + 64 * j)] = ldexp(creal(g0[a + 64 * (k + 64 * j)]), k < 32 ? -1000 : 1000)
                                    + I * ldexp(cimag(g0[a + 64 * (k + 64 * j)]), k < 32 ? -1000 : 1000);
      }
    komega_ss_eig(&n32, &n64, &zero, &one, g0, &two, &tol12, &neig0, e0, w0, status);
    rank0 = status[1];
    x = 1.0;
    for (k = 0; k < neig0; ++k) x = fmin(x, cabs(e0[k] - 0.5));
    check("chain of 64 channels: eigenvalue 0.5 found", status[0] == 0 && x < 1e-10, x);
    komega_ss_eig(&n32, &n64, &zero, &one, gs, &two, &tol12, &neig, e2, w2, status);
    x = 1.0;
    if (neig == neig0) {
      x = 0.0;
      for (k = 0; k < neig; ++k) x = fmax(x, cabs(e2[k] - e0[k]));
    }
    check("the same with columns times 2^-1000 and 2^1000", status[0] == 0 && neig == neig0 && status[1] == rank0 && x < 1e-10, x);
    free(g0); free(gs); free(e0); free(e2); free(w0); free(w2);
  }

  /* a pole outside, not near the circle, still gives rank 1 (and no eigenvalue) */
  {
    int n8 = 8, one_i = 1, two = 2;
    double one = 1.0, tol0 = 0.0;
    double complex zero = 0.0;
    double complex zz[8], gg[8], e2[2], w2[2];
    komega_ss_points(&n8, &zero, &one, zz);
    for (j = 0; j < 8; ++j) gg[j] = 1.0 / (zz[j] - 2.0);
    komega_ss_eig(&n8, &one_i, &zero, &one, gg, &two, &tol0, &neig, e2, w2, status);
    check("pole at twice the radius: rank 1, no eigenvalue", status[0] == 0 && status[1] == 1 && neig == 0, (double)status[1]);
  }

  /* huge radius, finite residue 1 at radius / 2: radius times the quadrature
   * correction alone would overflow */
  {
    int two = 2, one = 1;
    double big = 1.6e308;
    double complex zz[2], gg[2], e1[1], w1[1];
    komega_ss_points(&two, &center, &radius, zz); /* zeta on the unit circle */
    for (j = 0; j < 2; ++j) gg[j] = (1.0 / big) / (zz[j] - 0.5);
    komega_ss_eig(&two, &nl, &center, &big, gg, &one, &tol, &neig, e1, w1, status);
    x = (neig == 1) ? fmax(cabs(e1[0] / big - 0.5), cabs(w1[0] - 1.0)) : 1.0;
    check("radius 1.6e308, residue 1", status[0] == 0 && neig == 1 && x < 1e-12, x);
  }

  bad = 1;
  komega_ss_eig(&bad, &nl, &center, &radius, g, &nmom, &tol, &neig, eig, weight, status);
  check("nq < 2", status[0] == 1 && neig == 0, 0.0);
  bad = 0;
  komega_ss_eig(&nq, &bad, &center, &radius, g, &nmom, &tol, &neig, eig, weight, status);
  check("nl < 1", status[0] == 1 && neig == 0, 0.0);
  komega_ss_eig(&nq, &nl, &center, &radius, g, &bad, &tol, &neig, eig, weight, status);
  check("nmom < 1", status[0] == 1 && neig == 0, 0.0);
  bad = NQ / 2 + 1;
  komega_ss_eig(&nq, &nl, &center, &radius, g, &bad, &tol, &neig, eig, weight, status);
  check("2 nmom > nq", status[0] == 1 && neig == 0, 0.0);
  /* sizes whose products do not fit into an int: rejected before g, eig and
   * weight are touched */
  bad = 1073741825; /* 2 * bad wraps to 2 */
  komega_ss_eig(&nq, &nl, &center, &radius, g, &bad, &tol, &neig, eig, weight, status);
  check("2 nmom overflows", status[0] == 1 && neig == 0, 0.0);
  bad = INT_MAX;
  komega_ss_eig(&nq, &bad, &center, &radius, g, &nmom, &tol, &neig, eig, weight, status);
  check("nl nmom overflows", status[0] == 1 && neig == 0, 0.0);
  x = 0.0;
  komega_ss_eig(&nq, &nl, &center, &x, g, &nmom, &tol, &neig, eig, weight, status);
  check("radius = 0", status[0] == 1 && neig == 0, 0.0);
  x = 1.0;
  komega_ss_eig(&nq, &nl, &center, &radius, g, &nmom, &x, &neig, eig, weight, status);
  check("tol = 1", status[0] == 1 && neig == 0, 0.0);
  x = NAN;
  komega_ss_eig(&nq, &nl, &center, &x, g, &nmom, &tol, &neig, eig, weight, status);
  check("radius = NaN", status[0] == 3 && neig == 0, 0.0);
  g[3] = NAN;
  komega_ss_eig(&nq, &nl, &center, &radius, g, &nmom, &tol, &neig, eig, weight, status);
  check("NaN in g", status[0] == 3 && neig == 0, 0.0);
  g[3] = INFINITY * I;
  komega_ss_eig(&nq, &nl, &center, &radius, g, &nmom, &tol, &neig, eig, weight, status);
  check("Inf in g", status[0] == 3 && neig == 0, 0.0);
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
  test_points();
  test_scalar(1.0);
  test_scalar(1e200);
  test_scalar(1e-200);
  test_block();
  test_chain();
  test_arguments();
#ifdef KOMEGA_TEST_MPI
  MPI_Finalize();
#endif
  if (nfail == 0) printf("test_ss: all checks passed\n");
  else printf("test_ss: %d checks FAILED\n", nfail);
  return nfail != 0;
}
