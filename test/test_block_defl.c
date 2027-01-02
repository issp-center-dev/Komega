/*
 * ISSP Math Library - A library for solving linear systems in materials science
 * Copyright (C) 2016 Mitsuaki Kawamura
 *
 * Tests of the deflation of the shifted block BiCG solver
 * (komega_bbicg_init_defl, komega_bbicg_getdefl, komega_bbicg_getresidual_col;
 * run by "make check", see run_tests.sh). Everything is compared with dense
 * solutions.
 *
 *  1. Right-hand sides which are dependent at the start: repeated columns
 *     and linear combinations, a zero column, rank 1 of 4, B = 0; the
 *     solutions for the original columns, in their order.
 *  2. Nearly dependent columns and the tolerance deftol: which columns are
 *     kept, the norm of what is dropped, the residual norms which include
 *     it, and the status 6 when it alone is above the threshold.
 *  3. Rank lost during the iteration: by both blocks (Hermitian H: narrower
 *     blocks), by the right block only and by the left block only (restart
 *     from the new right block), and a Krylov subspace which is exhausted.
 *  4. Many shifts, some of them near eigenvalues; projection nl < ndim.
 *  5. Scale: B, single columns of B, and H with the shifts, times 1e+-30:
 *     the same decisions.
 *  6. The shadow block; a caller which ignores the width; columns beyond
 *     the width which are not referenced; arguments; full rank: the same
 *     numbers as komega_bbicg_init.
 *  7. Cost: iterations and products with H (and H^dagger) against separate
 *     solves of the columns (lines "cost:").
 *
 * With MPI (-DKOMEGA_TEST_MPI) the vectors are distributed by rows over the
 * processes, unevenly; the expected decisions (widths, counts of deflations
 * and restarts, status codes) are the same for any number of processes, and
 * they are compared between the processes in every run: a process which
 * decided otherwise would leave the others waiting in a reduction (timeout
 * of run_tests.sh).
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

#define NMAX 48
#define SMAX 6
#define NZMAX 40

typedef double complex cplx;

static int *comm_ptr = NULL;
static int nfail = 0, myrank = 0, nprocs = 1;
static int cnt[64], dsp[64];
static int empty_last = 0; /* the last process owns no row */

static void check(const char *name, int ok, double err) {
  if (!ok) nfail++;
  if (myrank == 0) {
    printf("%s %s (%.1e)\n", ok ? "ok    " : "FAILED", name, err);
    fflush(stdout);
  }
}

/* deterministic pseudo-random numbers in (-1, 1) */
static unsigned long long seed = 20270102ULL;
static double rnd(void) {
  seed = seed * 6364136223846793005ULL + 1442695040888963407ULL;
  return (double)(seed >> 11) / 9007199254740992.0 * 2.0 - 1.0;
}
static cplx crnd(void) {
  double a = rnd(), b = rnd();
  return a + I * b;
}

/* ------------------------------------------------------------------ */
/* Distribution of the rows over the processes                         */
/* ------------------------------------------------------------------ */
static void set_dist(int n) {
  int r, np = nprocs, left = n;
  if (empty_last && nprocs > 1) np = nprocs - 1;
  for (r = 0; r < nprocs; ++r) cnt[r] = 0;
  /* uneven: each process but the first gets about half of what is left */
  for (r = np - 1; r >= 1; --r) {
    cnt[r] = left / (2 * r + 1);
    left -= cnt[r];
  }
  cnt[0] = left;
  dsp[0] = 0;
  for (r = 1; r < nprocs; ++r) dsp[r] = dsp[r - 1] + cnt[r - 1];
}

/* local rows of a global block (n x s) -> packed local block (nloc x s) */
static void to_local(int n, int s, const cplx *g, cplx *l) {
  int c, i, nloc = cnt[myrank], lo = dsp[myrank];
  for (c = 0; c < s; ++c)
    for (i = 0; i < nloc; ++i) l[i + nloc * c] = g[lo + i + n * c];
}

/* packed local blocks of all the processes -> global block */
static void to_global(int n, int s, const cplx *l, cplx *g) {
  int c, nloc = cnt[myrank];
#ifdef KOMEGA_TEST_MPI
  for (c = 0; c < s; ++c)
    MPI_Allgatherv((void *)(l + nloc * c), nloc, MPI_C_DOUBLE_COMPLEX, g + n * c, cnt, dsp,
                   MPI_C_DOUBLE_COMPLEX, MPI_COMM_WORLD);
#else
  for (c = 0; c < s; ++c) memcpy(g + n * c, l + nloc * c, sizeof(cplx) * (size_t)n);
#endif
}

/* .TRUE. if the integers are the same on all the processes */
static int agree(int nval, const int *val) {
#ifdef KOMEGA_TEST_MPI
  int lo[16], hi[16], i, ok = 1;
  MPI_Allreduce((void *)val, lo, nval, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
  MPI_Allreduce((void *)val, hi, nval, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
  for (i = 0; i < nval; ++i)
    if (lo[i] != hi[i]) ok = 0;
  return ok;
#else
  (void)nval;
  (void)val;
  return 1;
#endif
}

/* ------------------------------------------------------------------ */
/* Dense linear algebra                                                */
/* ------------------------------------------------------------------ */
/* out = H v or H^dagger v for the first s columns */
static void matvec(int n, int s, const cplx *h, const cplx *v, cplx *out, int dagger) {
  int i, j, b;
  for (b = 0; b < s; ++b)
    for (i = 0; i < n; ++i) {
      cplx t = 0.0;
      for (j = 0; j < n; ++j) t += (dagger ? conj(h[j + n * i]) : h[i + n * j]) * v[j + n * b];
      out[i + n * b] = t;
    }
}

/* Dense solution of (z - H) X = B by Gaussian elimination; X overwrites b. */
static void dense_solve(int n, int s, const cplx *h, cplx z, cplx *b) {
  static cplx a[NMAX * NMAX];
  int i, j, k, c;
  for (j = 0; j < n; ++j)
    for (i = 0; i < n; ++i) a[i + n * j] = (i == j ? z : 0.0) - h[i + n * j];
  for (k = 0; k < n; ++k) {
    int p = k;
    for (i = k + 1; i < n; ++i)
      if (cabs(a[i + n * k]) > cabs(a[p + n * k])) p = i;
    if (p != k) {
      for (j = 0; j < n; ++j) { cplx t = a[k + n * j]; a[k + n * j] = a[p + n * j]; a[p + n * j] = t; }
      for (c = 0; c < s; ++c) { cplx t = b[k + n * c]; b[k + n * c] = b[p + n * c]; b[p + n * c] = t; }
    }
    for (i = k + 1; i < n; ++i) {
      cplx f = a[i + n * k] / a[k + n * k];
      for (j = k; j < n; ++j) a[i + n * j] -= f * a[k + n * j];
      for (c = 0; c < s; ++c) b[i + n * c] -= f * b[k + n * c];
    }
  }
  for (c = 0; c < s; ++c)
    for (i = n - 1; i >= 0; --i) {
      cplx t = b[i + n * c];
      for (j = i + 1; j < n; ++j) t -= a[i + n * j] * b[j + n * c];
      b[i + n * c] = t / a[i + n * i];
    }
}

static double norm2(int n, const cplx *v) {
  double big = 0.0, t = 0.0;
  int i;
  for (i = 0; i < n; ++i)
    if (cabs(v[i]) > big) big = cabs(v[i]);
  if (big == 0.0) return 0.0;
  for (i = 0; i < n; ++i) t += (cabs(v[i]) / big) * (cabs(v[i]) / big);
  return big * sqrt(t);
}

/* Random unitary matrix (Gram-Schmidt applied twice to random columns) */
static void unitary(int n, cplx *u) {
  int i, j, k, pass;
  for (j = 0; j < n; ++j) {
    for (i = 0; i < n; ++i) u[i + n * j] = crnd();
    for (pass = 0; pass < 2; ++pass)
      for (k = 0; k < j; ++k) {
        cplx t = 0.0;
        for (i = 0; i < n; ++i) t += conj(u[i + n * k]) * u[i + n * j];
        for (i = 0; i < n; ++i) u[i + n * j] -= t * u[i + n * k];
      }
    {
      double nrm = norm2(n, u + n * j);
      for (i = 0; i < n; ++i) u[i + n * j] /= nrm;
    }
  }
}

/* h = u t u^dagger */
static void rotate(int n, const cplx *u, const cplx *t, cplx *h) {
  static cplx w[NMAX * NMAX];
  int i, j, k;
  for (j = 0; j < n; ++j)
    for (i = 0; i < n; ++i) {
      cplx a = 0.0;
      for (k = 0; k < n; ++k) a += u[i + n * k] * t[k + n * j];
      w[i + n * j] = a;
    }
  for (j = 0; j < n; ++j)
    for (i = 0; i < n; ++i) {
      cplx a = 0.0;
      for (k = 0; k < n; ++k) a += w[i + n * k] * conj(u[j + n * k]);
      h[i + n * j] = a;
    }
}

/* ------------------------------------------------------------------ */
/* Problem, solver loop, reference                                     */
/* ------------------------------------------------------------------ */
typedef struct {
  int n, s, nl, nz;
  cplx h[NMAX * NMAX];
  cplx b[NMAX * SMAX];
  cplx shadow[NMAX * SMAX];
  int has_shadow;
  cplx p[NMAX * NMAX]; /* nl columns; nl = n: the unit matrix */
  cplx z[NZMAX];
} prob_t;

typedef struct {
  int st[3], iters, nprod, info[6], same, tail_zero, width_max, width_min;
  double drop[SMAX], res[NZMAX], rescol[SMAX * NZMAX];
  cplx x[NMAX * SMAX * NZMAX];
} res_t;

static prob_t q, q2;
static res_t r1, r2;

/* Projection: the unit matrix (nl = n) or nl random vectors */
static void set_proj(prob_t *pr, int nl) {
  int i, a, n = pr->n;
  pr->nl = nl;
  for (a = 0; a < nl; ++a)
    for (i = 0; i < n; ++i) pr->p[i + n * a] = (nl == n) ? (i == a ? 1.0 : 0.0) : crnd();
}

/* Random non-Hermitian (herm = 0) or Hermitian (1) matrix whose spectrum is
 * within about 2 of the segment [0, 0.1 n] */
static void set_h(prob_t *pr, int n, int herm) {
  int i, j;
  pr->n = n;
  for (i = 0; i < n * n; ++i) pr->h[i] = crnd() * 0.3;
  for (i = 0; i < n; ++i) pr->h[i + n * i] += 0.1 * i;
  if (herm)
    for (i = 0; i < n; ++i) {
      for (j = 0; j < i; ++j) pr->h[i + n * j] = conj(pr->h[j + n * i]);
      pr->h[i + n * i] = creal(pr->h[i + n * i]);
    }
}

static void set_z4(prob_t *pr) {
  pr->nz = 4;
  pr->z[0] = -3.0 + 1.0 * I;
  pr->z[1] = 1.0 + 3.0 * I;
  pr->z[2] = 7.0 - 1.0 * I;
  pr->z[3] = 1.0 - 3.5 * I;
}

/*
 * The solver loop. mode: 0 komega_bbicg_init, 1 komega_bbicg_init_defl.
 * aware: only the first m columns (m = the width) are multiplied by H and
 * projected, and the others are filled with NaN before the update: they
 * must not be referenced. Returns status[1].
 */
static int run(const prob_t *pr, int mode, double deftol, int itermax, double thr, int aware,
               res_t *r) {
  static cplx l2[NMAX * SMAX], l4[NMAX * SMAX], l12[NMAX * SMAX], l14[NMAX * SMAX];
  static cplx g2[NMAX * SMAX], g4[NMAX * SMAX], g12[NMAX * SMAX], g14[NMAX * SMAX];
  static cplx rl[NMAX * SMAX];
  int n = pr->n, s = pr->s, nl = pr->nl, nz = pr->nz, nloc, a, c, i, it, w, mu, all[12];
  double dummy[SMAX];

  set_dist(n);
  nloc = cnt[myrank];
  to_local(n, s, pr->b, l2);
  to_local(n, s, pr->has_shadow ? pr->shadow : pr->b, l4);
  memset(r, 0, sizeof(*r));
  r->same = 1;
  r->tail_zero = 1;
  r->width_min = s;
  for (i = 0; i < nl * s * nz; ++i) r->x[i] = 777.0;

  if (mode)
    komega_bbicg_init_defl(&nloc, &s, &nl, &nz, r->x, (cplx *)pr->z, &itermax, &thr, &deftol,
                           l2, l4, r->st, comm_ptr);
  else
    komega_bbicg_init(&nloc, &s, &nl, &nz, r->x, (cplx *)pr->z, &itermax, &thr, l2, l4, r->st,
                      comm_ptr);
  if (!agree(3, r->st)) r->same = 0;
  if (r->st[1] != 0) return r->st[1];

  for (it = 1; it <= 100000 && r->st[0] >= 0; ++it) {
    komega_bbicg_getdefl(r->info, dummy);
    if (!agree(6, r->info)) r->same = 0;
    w = r->info[0];
    if (w > r->width_max) r->width_max = w;
    if (w < r->width_min) r->width_min = w;
    mu = aware ? w : s;
    to_global(n, s, l2, g2);
    to_global(n, s, l4, g4);
    for (c = w; c < s; ++c)
      for (i = 0; i < n; ++i)
        if (g2[i + n * c] != 0.0 || g4[i + n * c] != 0.0) r->tail_zero = 0;
    matvec(n, mu, pr->h, g2, g12, 0);
    matvec(n, mu, pr->h, g4, g14, 1);
    for (c = 0; c < mu; ++c)
      for (a = 0; a < nl; ++a) {
        cplx t = 0.0;
        for (i = 0; i < n; ++i) t += conj(pr->p[i + n * a]) * g2[i + n * c];
        rl[a + nl * c] = t;
      }
    for (c = mu; c < s; ++c) {
      for (i = 0; i < n; ++i) g12[i + n * c] = g14[i + n * c] = NAN;
      for (a = 0; a < nl; ++a) rl[a + nl * c] = NAN;
    }
    to_local(n, s, g12, l12);
    to_local(n, s, g14, l14);
    komega_bbicg_update(l12, l2, l14, l4, r->x, rl, r->st);
    if (!agree(3, r->st)) r->same = 0;
    r->iters++;
    r->nprod += 2 * w;
  }
  komega_bbicg_getresidual(r->res);
  komega_bbicg_getresidual_col(r->rescol);
  komega_bbicg_getdefl(r->info, r->drop);
  for (i = 0; i < 6; ++i) all[i] = r->info[i];
  all[6] = r->iters;
  all[7] = r->nprod;
  if (!agree(8, all)) r->same = 0;
  komega_bbicg_finalize();
  return r->st[1];
}

/* Largest error of x against the dense solutions for the right-hand sides
 * b (n x s), relative to the largest element of the reference at each
 * shift; columns c0 <= c < c1 only */
static double error(const prob_t *pr, const cplx *b, const cplx *x, int c0, int c1) {
  static cplx xx[NMAX * SMAX];
  int n = pr->n, s = pr->s, nl = pr->nl, a, c, i, k;
  double worst = 0.0;
  for (k = 0; k < pr->nz; ++k) {
    double big = 0.0, err = 0.0;
    memcpy(xx, b, sizeof(cplx) * (size_t)(n * s));
    dense_solve(n, s, pr->h, pr->z[k], xx);
    for (c = c0; c < c1; ++c)
      for (a = 0; a < nl; ++a) {
        cplx t = 0.0;
        double d;
        for (i = 0; i < n; ++i) t += conj(pr->p[i + n * a]) * xx[i + n * c];
        d = cabs(t - x[a + nl * (c + s * k)]);
        if (!(d <= err)) err = d;
        if (cabs(t) > big) big = cabs(t);
      }
    if (big > 0.0) err /= big;
    if (!(err <= worst)) worst = err;
  }
  return worst;
}

/* True residual norm of the column c at the shift k divided by the norm of
 * the column (nl = n and the unit matrix as the projection) */
static double true_res(const prob_t *pr, const cplx *x, int c, int k) {
  static cplx hx[NMAX], rr[NMAX];
  int n = pr->n, s = pr->s, i;
  double bn = norm2(n, pr->b + n * c);
  matvec(n, 1, pr->h, x + n * (c + s * k), hx, 0);
  for (i = 0; i < n; ++i) rr[i] = pr->b[i + n * c] - (pr->z[k] * x[i + n * (c + s * k)] - hx[i]);
  return bn > 0.0 ? norm2(n, rr) / bn : norm2(n, rr);
}

/* Largest of (true residual - reported residual) over the columns and the
 * shifts: the reported one must be an upper bound up to the rounding */
static double res_excess(const prob_t *pr, const res_t *r) {
  int c, k;
  double worst = 0.0;
  for (k = 0; k < pr->nz; ++k)
    for (c = 0; c < pr->s; ++c) {
      double d = true_res(pr, r->x, c, k) - r->rescol[c + pr->s * k];
      if (!(d <= worst)) worst = d;
    }
  return worst;
}

static void cost(const char *name, const res_t *r) {
  if (myrank == 0)
    printf("cost: %-46s status %d, %3d iterations, %4d products with H or H^dagger\n", name,
           r->st[1], r->iters, r->nprod);
}

/* Separate solves of the columns c0 <= c < c1 (blocks of width 1): total
 * numbers of iterations and of products; the largest error */
static void separate(const prob_t *pr, int c0, int c1, double thr, res_t *tot, double *err) {
  static prob_t one;
  static res_t rr;
  int c, n = pr->n;
  memset(tot, 0, sizeof(*tot));
  *err = 0.0;
  one = *pr;
  one.s = 1;
  one.has_shadow = 0;
  for (c = c0; c < c1; ++c) {
    double e;
    memcpy(one.b, pr->b + n * c, sizeof(cplx) * (size_t)n);
    if (norm2(n, one.b) == 0.0) continue;
    run(&one, 0, 0.0, 0, thr, 1, &rr);
    if (rr.st[1] != 0) tot->st[1] = rr.st[1];
    tot->iters += rr.iters;
    tot->nprod += rr.nprod;
    e = error(&one, one.b, rr.x, 0, 1);
    if (e > *err) *err = e;
  }
}

/* ------------------------------------------------------------------ */
/* 1. Dependent right-hand sides at the start                          */
/* ------------------------------------------------------------------ */
static void test_initial(void) {
  int n = 40, i, c, k, ok;
  double e, e2, thr = 1e-11, big;
  res_t sep;

  /* repeated columns and combinations: rank 2 of 4 */
  set_h(&q, n, 0);
  set_z4(&q);
  set_proj(&q, 3);
  q.s = 4;
  q.has_shadow = 0;
  for (i = 0; i < 2 * n; ++i) q.b[i] = crnd();
  for (i = 0; i < n; ++i) {
    q.b[i + 2 * n] = 2.0 * q.b[i] - 3.0 * I * q.b[i + n];
    q.b[i + 3 * n] = q.b[i];
  }
  run(&q, 1, 0.0, 200, thr, 1, &r1);
  e = error(&q, q.b, r1.x, 0, 4);
  /* (columns are left out afterwards only in the last iteration, when the
   * Krylov subspace of this small matrix is exhausted) */
  check("repeated columns: converged, width 2 of 4", r1.st[1] == 0 && r1.info[1] == 2 &&
        r1.info[0] + r1.info[2] == 2 && (r1.info[2] == 0 || r1.info[5] == r1.iters) &&
        r1.info[3] == 0 && r1.same, (double)r1.info[1]);
  check("repeated columns: solutions of the four original columns", e < 1e-9, e);
  big = 0.0;
  for (c = 0; c < 4; ++c)
    if (r1.drop[c] > big) big = r1.drop[c];
  check("repeated columns: nothing but rounding is dropped", big < 1e-13, big);
  check("repeated columns: columns beyond the width are zero", r1.tail_zero, 0.0);
  cost("rank 2 of 4, with deflation", &r1);

  /* the same numbers as the block of the two independent columns */
  q2 = q;
  q2.s = 2;
  run(&q2, 0, 0.0, 200, thr, 1, &r2);
  ok = r2.st[1] == 0 && abs(r2.iters - r1.iters) <= 1;
  e2 = 0.0;
  for (k = 0; k < q.nz; ++k)
    for (c = 0; c < 2; ++c)
      for (i = 0; i < q.nl; ++i) {
        double d = cabs(r1.x[i + q.nl * (c + 4 * k)] - r2.x[i + q.nl * (c + 2 * k)]);
        if (d > e2) e2 = d;
      }
  check("repeated columns: iterations of the two independent columns", ok, (double)r2.iters);
  check("repeated columns: the first two solutions are those of that block", e2 < 1e-10, e2);
  cost("the two independent columns, no deflation", &r2);
  separate(&q, 0, 4, thr, &sep, &e2);
  cost("four separate solves", &sep);
  separate(&q, 0, 2, thr, &sep, &e2);
  cost("two separate solves", &sep);

  /* without deflation: as before */
  run(&q, 0, 0.0, 200, thr, 1, &r2);
  check("repeated columns: komega_bbicg_init still returns 6", r2.st[0] == -1 && r2.st[1] == 6 &&
        r2.same, (double)r2.st[1]);

  /* a caller which ignores the width gets the same numbers */
  run(&q, 1, 0.0, 200, thr, 0, &r2);
  check("repeated columns: the same when all the columns are multiplied",
        r2.st[1] == 0 && r2.iters == r1.iters &&
        memcmp(r1.x, r2.x, sizeof(cplx) * (size_t)(q.nl * 4 * q.nz)) == 0, 0.0);

  /* a zero column */
  q.s = 3;
  for (i = 0; i < n; ++i) {
    q.b[i] = crnd();
    q.b[i + n] = 0.0;
    q.b[i + 2 * n] = crnd();
  }
  run(&q, 1, 0.0, 200, thr, 1, &r1);
  e = error(&q, q.b, r1.x, 0, 3);
  big = 0.0;
  for (k = 0; k < q.nz; ++k) {
    for (i = 0; i < q.nl; ++i)
      if (cabs(r1.x[i + q.nl * (1 + 3 * k)]) > big) big = cabs(r1.x[i + q.nl * (1 + 3 * k)]);
    if (r1.rescol[1 + 3 * k] > big) big = r1.rescol[1 + 3 * k];
  }
  check("zero column: converged, width 2 of 3", r1.st[1] == 0 && r1.info[1] == 2 &&
        r1.info[0] + r1.info[2] == 2 && (r1.info[2] == 0 || r1.info[5] == r1.iters) &&
        r1.same, (double)r1.info[1]);
  check("zero column: solutions", e < 1e-9, e);
  check("zero column: its solution and its residual are exactly zero",
        big == 0.0 && r1.drop[1] == 0.0, big);

  /* rank 1 of 4, columns of very different size */
  q.s = 4;
  for (i = 0; i < n; ++i) {
    q.b[i] = crnd();
    q.b[i + n] = 2.0 * I * q.b[i];
    q.b[i + 2 * n] = -1e-3 * q.b[i];
    q.b[i + 3 * n] = 1e+3 * q.b[i];
  }
  run(&q, 1, 0.0, 200, thr, 1, &r1);
  e = error(&q, q.b, r1.x, 0, 4);
  q2 = q;
  q2.s = 1;
  run(&q2, 0, 0.0, 200, thr, 1, &r2);
  check("rank 1 of 4: converged, width 1", r1.st[1] == 0 && r1.info[0] == 1 && r1.info[1] == 1 &&
        r1.same, (double)r1.info[1]);
  check("rank 1 of 4: solutions", e < 1e-9, e);
  check("rank 1 of 4: iterations of a single vector", abs(r1.iters - r2.iters) <= 1 && r2.st[1] == 0,
        (double)(r1.iters - r2.iters));
  cost("rank 1 of 4, with deflation", &r1);
  cost("one column, no deflation", &r2);

  /* B = 0 */
  q.s = 2;
  for (i = 0; i < 2 * n; ++i) q.b[i] = 0.0;
  run(&q, 1, 0.0, 200, thr, 1, &r1);
  big = 0.0;
  for (i = 0; i < q.nl * 2 * q.nz; ++i)
    if (cabs(r1.x[i]) > big) big = cabs(r1.x[i]);
  check("B = 0: width 0, ends at once as converged, x = 0",
        r1.st[0] == -1 && r1.st[1] == 0 && r1.info[0] == 0 && r1.iters == 1 && r1.nprod == 0 &&
        big == 0.0 && r1.res[0] == 0.0 && r1.same, big);
}

/* ------------------------------------------------------------------ */
/* 2. Nearly dependent columns and the tolerance                       */
/* ------------------------------------------------------------------ */
static void test_tolerance(void) {
  static cplx u[NMAX * NMAX], bc[NMAX * SMAX];
  const double eps[4] = {1e-14, 1e-10, 1e-6, 1e-3};
  const double tol[4] = {0.0, 1e-12, 1e-8, 1e-4};
  int n = 40, i, ie, it;
  double thr = 1e-9, tolmin = 100.0 * 2.0 * 2.220446049250313e-16;
  char name[160];

  set_h(&q, n, 0);
  set_z4(&q);
  set_proj(&q, n);
  q.s = 2;
  q.has_shadow = 0;
  unitary(n, u);

  for (ie = 0; ie < 4; ++ie)
    for (it = 0; it < 4; ++it) {
      /* b_2 = b_1 + eps e, with e orthogonal to b_1 and of the same norm */
      double rel = eps[ie] / sqrt(1.0 + eps[ie] * eps[ie]);
      int keep = rel > (tol[it] > tolmin ? tol[it] : tolmin);
      int expect = keep ? 0 : (rel / sqrt(2.0) > thr ? 6 : 0);
      double e, ex, dd;
      for (i = 0; i < n; ++i) {
        q.b[i] = u[i];
        q.b[i + n] = u[i] + eps[ie] * u[i + n];
      }
      run(&q, 1, tol[it], 400, thr, 1, &r1);
      /* the right-hand sides which are solved: without what was dropped */
      memcpy(bc, q.b, sizeof(cplx) * (size_t)(2 * n));
      if (!keep)
        for (i = 0; i < n; ++i) bc[i + n] = u[i];
      e = error(&q, bc, r1.x, 0, 2);
      ex = res_excess(&q, &r1);
      dd = keep ? r1.drop[1] : fabs(r1.drop[1] / rel - 1.0);
      snprintf(name, sizeof(name), "eps %.0e deftol %.0e: width %d, status %d", eps[ie], tol[it],
               keep ? 2 : 1, expect);
      check(name, r1.info[1] == (keep ? 2 : 1) && r1.st[1] == expect && r1.same,
            (double)r1.info[1]);
      /* what is dropped is eps e up to the rounding of b_2 itself */
      snprintf(name, sizeof(name), "eps %.0e deftol %.0e: norm of what was dropped", eps[ie],
               tol[it]);
      check(name, r1.drop[0] == 0.0 && (keep ? dd == 0.0 : (dd < 1e-6 || eps[ie] < 1e-12)), dd);
      snprintf(name, sizeof(name), "eps %.0e deftol %.0e: solutions (without the dropped part)",
               eps[ie], tol[it]);
      /* a block kept with the condition number 1/eps loses that much */
      check(name, e < (keep ? 1e-7 + 1e-15 / eps[ie] : 1e-7), e);
      snprintf(name, sizeof(name), "eps %.0e deftol %.0e: reported residual bounds the true one",
               eps[ie], tol[it]);
      check(name, ex < (keep ? 1e-8 + 1e-14 / eps[ie] : 1e-8), ex);
      if (myrank == 0)
        printf("sweep: eps %.0e deftol %.0e width %d status %d iterations %3d dropped %.2e "
               "error %.1e reported residual %.1e\n",
               eps[ie], tol[it], r1.info[1], r1.st[1], r1.iters, r1.drop[1], e, r1.res[0]);
    }

  /* deftol above the threshold, but what is dropped is below it: converged */
  for (i = 0; i < n; ++i) {
    q.b[i] = u[i];
    q.b[i + n] = u[i] + 1e-6 * u[i + n];
  }
  run(&q, 1, 1e-2, 400, 1e-5, 1, &r1);
  check("dropped part below the threshold: converged", r1.st[1] == 0 && r1.info[1] == 1 &&
        r1.res[0] <= 1e-5 && r1.res[0] >= 0.5e-6 / sqrt(2.0), r1.res[0]);
  /* the same block without deflation (condition number 1e6) */
  run(&q, 0, 0.0, 400, 1e-5, 1, &r2);
  cost("nearly dependent (1e-6), deftol 1e-2", &r1);
  cost("nearly dependent (1e-6), no deflation", &r2);

  /* a large dropped part: the residual norm is relative to the norm of the
   * original B, and it is what was dropped */
  for (i = 0; i < n; ++i) {
    q.b[i] = u[i];
    q.b[i + n] = u[i] + 0.3 * u[i + n];
  }
  run(&q, 1, 0.5, 400, thr, 1, &r1);
  check("dropped part 0.3: status 6, residual 0.3 / |B|", r1.st[1] == 6 && r1.info[1] == 1 &&
        fabs(r1.res[0] - 0.3 / sqrt(2.09)) < 1e-8 &&
        fabs(r1.rescol[1] - 0.3 / sqrt(1.09)) < 1e-8 && r1.rescol[0] < 1e-8,
        fabs(r1.res[0] - 0.3 / sqrt(2.09)));

  /* the test is relative to each column: a tiny independent column is kept */
  for (i = 0; i < n; ++i) {
    q.b[i] = u[i];
    q.b[i + n] = 1e-20 * u[i + n];
  }
  run(&q, 1, 1e-6, 400, thr, 1, &r1);
  check("a column of norm 1e-20 which is independent is kept", r1.info[1] == 2 &&
        r1.st[1] == 0, (double)r1.info[1]);
}

/* ------------------------------------------------------------------ */
/* 3. Rank lost during the iteration                                   */
/* ------------------------------------------------------------------ */
/* H = U T U^dagger. herm = 1: T is Hermitian and block diagonal, and the
 * first two columns of U span an invariant subspace. herm = 0: T is upper
 * triangular, so that the first column of U is a right eigenvector of H and
 * the last one a left eigenvector. herm = 2: T is block upper triangular
 * with a first block of 2 x 2, so that the first two columns of U span a
 * right-invariant subspace. Returns U. */
static void set_h_invariant(prob_t *pr, int n, int herm, cplx *u) {
  static cplx t[NMAX * NMAX];
  int i, j;
  pr->n = n;
  for (j = 0; j < n; ++j)
    for (i = 0; i < n; ++i) {
      int bi = i < 2 ? 0 : (i >= n - 2 ? 2 : 1), bj = j < 2 ? 0 : (j >= n - 2 ? 2 : 1);
      t[i + n * j] = 0.0;
      if (herm == 1 ? bi == bj : (herm == 2 ? bi <= bj : i <= j)) t[i + n * j] = crnd() * 0.3;
      if (i == j) t[i + n * j] += 0.1 * i;
    }
  if (herm == 1)
    for (i = 0; i < n; ++i) {
      for (j = 0; j < i; ++j) t[i + n * j] = conj(t[j + n * i]);
      t[i + n * i] = creal(t[i + n * i]);
    }
  unitary(n, u);
  rotate(n, u, t, pr->h);
  if (herm == 1)
    for (i = 0; i < n; ++i) {
      for (j = 0; j < i; ++j) pr->h[i + n * j] = conj(pr->h[j + n * i]);
      pr->h[i + n * i] = creal(pr->h[i + n * i]);
    }
}

static void test_iteration(void) {
  static cplx u[NMAX * NMAX], u2[NMAX * NMAX];
  int n = 40, i, k;
  double e, ex, thr = 1e-10, e2;
  res_t sep;

  /* Hermitian: the second column is in an invariant subspace of dimension
   * 2, the shadow block is B -> both blocks lose a column together */
  set_h_invariant(&q, n, 1, u);
  set_z4(&q);
  set_proj(&q, n);
  q.s = 2;
  q.has_shadow = 0;
  for (i = 0; i < n; ++i) {
    q.b[i] = crnd();
    q.b[i + n] = 0.8 * u[i] - 0.6 * I * u[i + n];
  }
  run(&q, 1, 0.0, 400, thr, 1, &r1);
  e = error(&q, q.b, r1.x, 0, 2);
  ex = res_excess(&q, &r1);
  check("Hermitian, invariant subspace: narrower blocks, no restart",
        r1.st[1] == 0 && r1.info[0] == 1 && r1.info[1] == 2 && r1.info[2] == 1 &&
        r1.info[3] == 0 && r1.info[5] == 2 && r1.same, (double)r1.info[2]);
  check("Hermitian, invariant subspace: solutions", e < 1e-8, e);
  check("Hermitian, invariant subspace: reported residual bounds the true one", ex < 1e-9, ex);
  check("Hermitian, invariant subspace: columns beyond the width are zero", r1.tail_zero, 0.0);
  cost("Hermitian, rank lost at iteration 2, deflation", &r1);
  separate(&q, 0, 2, thr, &sep, &e2);
  cost("Hermitian, two separate solves", &sep);
  run(&q, 1, 0.0, 400, thr, 0, &r2);
  check("Hermitian, invariant subspace: the same when all the columns are multiplied",
        r2.st[1] == 0 && r2.iters == r1.iters &&
        memcmp(r1.x, r2.x, sizeof(cplx) * (size_t)(n * 2 * q.nz)) == 0, 0.0);
  run(&q, 0, 0.0, 400, thr, 1, &r2);
  check("Hermitian, invariant subspace: without deflation 6 as before", r2.st[1] == 6,
        (double)r2.st[1]);
  cost("Hermitian, rank lost at iteration 2, no deflation", &r2);

  /* H and the shifts times 1e+-30: the same decisions, x divided */
  for (k = 0; k < 2; ++k) {
    double f = k ? 1e-30 : 1e30, d = 0.0, big = 0.0;
    q2 = q;
    for (i = 0; i < n * n; ++i) q2.h[i] *= f;
    for (i = 0; i < q.nz; ++i) q2.z[i] *= f;
    run(&q2, 1, 0.0, 400, thr, 1, &r2);
    for (i = 0; i < n * 2 * q.nz; ++i) {
      if (cabs(r2.x[i] * f - r1.x[i]) > d) d = cabs(r2.x[i] * f - r1.x[i]);
      if (cabs(r1.x[i]) > big) big = cabs(r1.x[i]);
    }
    check(k ? "Hermitian, H and z times 1e-30: same decisions and solutions"
            : "Hermitian, H and z times 1e+30: same decisions and solutions",
          r2.st[1] == 0 && r2.iters == r1.iters && memcmp(r1.info, r2.info, sizeof(r1.info)) == 0 &&
          d < 1e-9 * big, d / big);
  }

  /* non-Hermitian: the first column is a right eigenvector -> only the
   * right block loses a column -> restart */
  set_h_invariant(&q, n, 0, u);
  for (i = 0; i < n; ++i) {
    q.b[i] = (0.8 - 0.6 * I) * u[i];
    q.b[i + n] = crnd();
  }
  run(&q, 1, 0.0, 400, thr, 1, &r1);
  e = error(&q, q.b, r1.x, 0, 2);
  ex = res_excess(&q, &r1);
  check("right eigenvector: one column left out, one restart",
        r1.st[1] == 0 && r1.info[0] == 1 && r1.info[2] == 1 && r1.info[3] == 1 &&
        r1.info[5] == 1 && r1.same, (double)r1.info[3]);
  check("right eigenvector: solutions", e < 1e-8, e);
  check("right eigenvector: reported residual bounds the true one", ex < 1e-9, ex);
  cost("non-Hermitian, right block loses rank, restart", &r1);
  separate(&q, 0, 2, thr, &sep, &e2);
  cost("non-Hermitian, two separate solves", &sep);
  run(&q, 0, 0.0, 400, thr, 1, &r2);
  check("right eigenvector: without deflation 6 as before", r2.st[1] == 6,
        (double)r2.st[1]);
  for (k = 0; k < 2; ++k) {
    double f = k ? 1e-30 : 1e30, d = 0.0, big = 0.0;
    q2 = q;
    for (i = 0; i < 2 * n; ++i) q2.b[i] *= f;
    run(&q2, 1, 0.0, 400, thr, 1, &r2);
    for (i = 0; i < n * 2 * q.nz; ++i) {
      if (cabs(r2.x[i] / f - r1.x[i]) > d) d = cabs(r2.x[i] / f - r1.x[i]);
      if (cabs(r1.x[i]) > big) big = cabs(r1.x[i]);
    }
    check(k ? "right eigenvector, B times 1e-30: same decisions and solutions"
            : "right eigenvector, B times 1e+30: same decisions and solutions",
          r2.st[1] == 0 && r2.iters == r1.iters && memcmp(r1.info, r2.info, sizeof(r1.info)) == 0 &&
          d < 1e-9 * big, d / big);
  }

  /* the second column is in a right-invariant subspace of dimension 2: the
   * right block loses it at the second iteration, the left block does not */
  set_h_invariant(&q2, n, 2, u2);
  q2.s = 2;
  q2.has_shadow = 0;
  q2.nz = q.nz;
  memcpy(q2.z, q.z, sizeof(q.z));
  set_proj(&q2, n);
  for (i = 0; i < n; ++i) {
    q2.b[i] = crnd();
    q2.b[i + n] = 0.8 * u2[i] - 0.6 * I * u2[i + n];
  }
  run(&q2, 1, 0.0, 400, thr, 1, &r1);
  e = error(&q2, q2.b, r1.x, 0, 2);
  ex = res_excess(&q2, &r1);
  check("right-invariant subspace of dimension 2: left out at iteration 2, restart",
        r1.st[1] == 0 && r1.info[0] == 1 && r1.info[2] == 1 && r1.info[3] == 1 &&
        r1.info[5] == 2 && r1.same, (double)r1.info[5]);
  check("right-invariant subspace of dimension 2: solutions", e < 1e-8, e);
  check("right-invariant subspace of dimension 2: reported residual bounds the true one",
        ex < 1e-9, ex);
  cost("non-Hermitian, rank lost at iteration 2, restart", &r1);

  /* an eigenvector of the eigenvalue 0 as the first column: H v is nothing
   * but rounding errors, which must not be taken for a new direction */
  {
    static cplx t0[NMAX * NMAX];
    int j;
    unitary(n, u2);
    for (j = 0; j < n; ++j)
      for (i = 0; i < n; ++i) t0[i + n * j] = (i < j) ? 0.3 * crnd() : (i == j ? 0.1 * i : 0.0);
    rotate(n, u2, t0, q2.h);
    for (i = 0; i < n; ++i) {
      q2.b[i] = (0.8 - 0.6 * I) * u2[i];
      q2.b[i + n] = crnd();
    }
    run(&q2, 1, 0.0, 400, thr, 1, &r1);
    e = error(&q2, q2.b, r1.x, 0, 2);
    /* (the left block keeps its two columns: restart) */
    check("eigenvector of the eigenvalue 0: left out",
          r1.st[1] == 0 && r1.info[0] == 1 && r1.info[1] == 2 && r1.info[2] == 1 &&
          r1.info[3] >= 1 && r1.same, (double)r1.info[2]);
    run(&q2, 1, 0.0, 1, thr, 1, &r2);
    check("eigenvector of the eigenvalue 0: left out at iteration 1",
          r2.st[1] == 1 && r2.info[0] == 1 && r2.info[2] == 1 && r2.info[5] == 1,
          (double)r2.info[5]);
    check("eigenvector of the eigenvalue 0: solutions", e < 1e-8, e);
  }

  /* a shadow block which is nearly orthogonal to B. W^dagger V of the
   * order 1e-6: it is replaced by V_1 at the start. Of the order 1e-3
   * (below the limit of the replacement): it is used, the terms V_k A_k are
   * 1e3 times larger than H V_k, and so are the rounding errors of the new
   * block; the column of the eigenvector must still be found dependent in
   * the first iteration. */
  for (k = 0; k < 2; ++k) {
  q2 = q;
  q2.has_shadow = 1;
  {
    int c, pass;
    for (c = 0; c < 2; ++c) {
      cplx *sh = q2.shadow + n * c;
      for (i = 0; i < n; ++i) sh[i] = crnd();
      for (pass = 0; pass < 2; ++pass) {
        /* orthogonal to b_1 (unit vector) and to b_2 */
        cplx t1 = 0.0, t2 = 0.0;
        double n2 = 0.0;
        for (i = 0; i < n; ++i) t1 += conj(q.b[i]) * sh[i];
        for (i = 0; i < n; ++i) sh[i] -= t1 * q.b[i];
        /* b_2 made orthogonal to b_1 */
        {
          static cplx b2[NMAX];
          cplx t3 = 0.0;
          for (i = 0; i < n; ++i) t3 += conj(q.b[i]) * q.b[i + n];
          for (i = 0; i < n; ++i) b2[i] = q.b[i + n] - t3 * q.b[i];
          for (i = 0; i < n; ++i) n2 += creal(conj(b2[i]) * b2[i]);
          for (i = 0; i < n; ++i) t2 += conj(b2[i]) * sh[i];
          for (i = 0; i < n; ++i) sh[i] -= t2 / n2 * b2[i];
        }
      }
      for (i = 0; i < n; ++i) sh[i] += (k == 0 ? 1e-6 : 1e-3) * q.b[i + n * c];
    }
  }
  run(&q2, 1, 0.0, 400, thr, 1, &r1);
  e = error(&q2, q2.b, r1.x, 0, 2);
  ex = res_excess(&q2, &r1);
  run(&q2, 1, 0.0, 1, thr, 1, &r2);
  if (k == 0) {
    check("shadow block nearly orthogonal to B (1e-6): replaced, converged",
          r1.st[1] == 0 && r1.info[4] == 1 && r1.info[2] == 1 && r1.same, (double)r1.info[4]);
    check("shadow block nearly orthogonal to B (1e-6): solutions", e < 1e-8, e);
    check("shadow block nearly orthogonal to B (1e-6): reported residual bounds the true one",
          ex < 1e-9, ex);
  } else {
    check("shadow block nearly orthogonal to B (1e-3): used, converged",
          r1.st[1] == 0 && r1.info[4] == 0 && r1.info[2] == 1 && r1.same, (double)r1.info[4]);
    check("shadow block nearly orthogonal to B (1e-3): the eigenvector is left out at iteration 1",
          r2.st[1] == 1 && r2.info[4] == 0 && r2.info[0] == 1 && r2.info[2] == 1 &&
          r2.info[5] == 1, (double)r2.info[0]);
    check("shadow block nearly orthogonal to B (1e-3): solutions", e < 1e-6, e);
    check("shadow block nearly orthogonal to B (1e-3): reported residual bounds the true one",
          ex < 1e-8, ex);
  }
  }

  /* the first column of the shadow block is a left eigenvector -> only
   * the left block loses a column -> restart, and the width stays */
  for (i = 0; i < 2 * n; ++i) q.b[i] = crnd();
  q.has_shadow = 1;
  for (i = 0; i < n; ++i) {
    q.shadow[i] = (0.8 - 0.6 * I) * u[i + n * (n - 1)];
    q.shadow[i + n] = q.b[i + n];
  }
  run(&q, 1, 0.0, 400, thr, 1, &r1);
  e = error(&q, q.b, r1.x, 0, 2);
  ex = res_excess(&q, &r1);
  check("left eigenvector in the shadow block: restart, width kept",
        r1.st[1] == 0 && r1.info[0] == 2 && r1.info[2] == 0 && r1.info[3] >= 1 && r1.same,
        (double)r1.info[3]);
  run(&q, 1, 0.0, 1, thr, 1, &r2);
  check("left eigenvector in the shadow block: restart at iteration 1",
        r2.st[1] == 1 && r2.info[0] == 2 && r2.info[3] == 1 && r2.info[5] == 1,
        (double)r2.info[5]);
  check("left eigenvector in the shadow block: solutions", e < 1e-8, e);
  check("left eigenvector in the shadow block: reported residual bounds the true one",
        ex < 1e-9, ex);
  q.has_shadow = 0;

  /* Hermitian, a subspace which is invariant only up to 1e-9: the column
   * is left out although what is left of it is far above the rounding
   * level, because its part in the residuals is far below the threshold.
   * That part must be in the reported residuals, with the coefficients
   * which the later iterations give it (they change as long as the
   * solutions do). At the first shift, which is farther from the spectrum
   * than the second one, nothing else is left of the residuals when the
   * second shift has converged: there the reported residuals are the true
   * ones for all the right-hand sides. */
  {
    int nn = 40, c, j;
    double worst = 0.0, least = 1e300, tiny = 1e-9, first = 0.0;
    set_h_invariant(&q2, nn, 1, u2);
    for (j = 0; j < nn; ++j)
      for (i = 0; i < nn; ++i)
        q2.h[i + nn * j] += tiny * (u2[i + nn * 2] * conj(u2[j]) + u2[i] * conj(u2[j + nn * 2]));
    q2.nz = 2;
    q2.z[0] = 2.0 + 3.0 * I;
    q2.z[1] = 2.0 + 0.2 * I;
    set_proj(&q2, nn);
    q2.s = 3;
    q2.has_shadow = 0;
    for (i = 0; i < nn; ++i) {
      q2.b[i] = (0.6 + 0.8 * I) * u2[i];
      q2.b[i + nn] = crnd();
      q2.b[i + 2 * nn] = crnd();
    }
    run(&q2, 1, 0.0, 400, 1e-5, 1, &r1);
    for (c = 0; c < 3; ++c) {
      double t = true_res(&q2, r1.x, c, 0), rep = r1.rescol[c];
      if (fabs(rep / t - 1.0) > first) first = fabs(rep / t - 1.0);
      if (t < least) least = t;
    }
    worst = res_excess(&q2, &r1);
    check("nearly invariant subspace: one column left out in the second iteration, no restart",
          r1.st[1] == 0 && r1.info[0] == 2 && r1.info[1] == 3 && r1.info[2] == 1 &&
          r1.info[3] == 0 && r1.info[5] == 2 && r1.same &&
          r1.drop[0] == 0.0 && r1.drop[1] == 0.0 && r1.drop[2] == 0.0, (double)r1.info[5]);
    check("nearly invariant subspace: what was left out is far above the rounding level",
          least > 1e-14, least);
    check("nearly invariant subspace: reported residuals = true ones at the far shift",
          first < 1e-3, first);
    check("nearly invariant subspace: reported residuals bound the true ones", worst < 1e-9,
          worst);
  }

  /* Krylov subspace exhausted: ndim = 5 and 6 with two right-hand sides */
  for (k = 5; k <= 6; ++k) {
    set_h(&q, k, 0);
    set_proj(&q, k);
    for (i = 0; i < 2 * k; ++i) q.b[i] = crnd();
    run(&q, 1, 0.0, 50, 1e-13, 1, &r1);
    e = error(&q, q.b, r1.x, 0, 2);
    check(k == 5 ? "ndim 5, 2 right-hand sides: ends within 3 iterations"
                 : "ndim 6, 2 right-hand sides: ends within 3 iterations",
          r1.st[1] == 0 && r1.iters <= 3 && r1.same, (double)r1.iters);
    check(k == 5 ? "ndim 5, 2 right-hand sides: solutions" : "ndim 6, 2 right-hand sides: solutions",
          e < 1e-9, e);
    if (k == 5)
      check("ndim 5, 2 right-hand sides: the last block has one column",
            r1.width_min <= 1 && r1.info[2] >= 1, (double)r1.width_min);
  }
}

/* ------------------------------------------------------------------ */
/* 4. Many shifts, near eigenvalues; projection                        */
/* ------------------------------------------------------------------ */
static void test_shifts(void) {
  int n = 40, i, j, k;
  double e, thr = 1e-11;
  res_t sep;
  double e2;

  /* upper triangular: the eigenvalues are the diagonal elements */
  q.n = n;
  for (j = 0; j < n; ++j)
    for (i = 0; i < n; ++i) {
      q.h[i + n * j] = 0.0;
      if (i < j) q.h[i + n * j] = 0.05 * crnd();
      if (i == j) q.h[i + n * j] = 0.1 * i - 0.02 * I * (i % 3);
    }
  set_proj(&q, 4);
  q.s = 4;
  q.has_shadow = 0;
  for (i = 0; i < 2 * n; ++i) q.b[i] = crnd();
  for (i = 0; i < n; ++i) {
    q.b[i + 2 * n] = q.b[i] + q.b[i + n];
    q.b[i + 3 * n] = 0.0;
  }
  q.nz = 40;
  for (k = 0; k < 32; ++k) q.z[k] = -0.5 + 5.0 * k / 31.0 + 0.05 * I;
  for (k = 32; k < 40; ++k) {
    j = 5 * (k - 32) + 1;
    q.z[k] = 0.1 * j - 0.02 * I * (j % 3) + 1e-3 * cexp(I * (double)k);
  }
  run(&q, 1, 0.0, 400, thr, 1, &r1);
  e = error(&q, q.b, r1.x, 0, 4);
  check("40 shifts, 8 of them 1e-3 from an eigenvalue, rank 2 of 4: converged",
        r1.st[1] == 0 && r1.info[1] == 2 && r1.same, (double)r1.iters);
  check("40 shifts, near eigenvalues: projected solutions (nl = 4 < ndim)", e < 1e-6, e);
  cost("40 shifts near eigenvalues, rank 2 of 4", &r1);
  separate(&q, 0, 4, thr, &sep, &e2);
  cost("40 shifts near eigenvalues, separate solves", &sep);
}

/* ------------------------------------------------------------------ */
/* 5. Scale of the right-hand sides                                    */
/* ------------------------------------------------------------------ */
static void test_scale(void) {
  int n = 40, i, k, c;
  double thr = 1e-11, e;

  set_h(&q, n, 0);
  set_z4(&q);
  set_proj(&q, 3);
  q.s = 3;
  q.has_shadow = 0;
  for (i = 0; i < 2 * n; ++i) q.b[i] = crnd();
  for (i = 0; i < n; ++i) q.b[i + 2 * n] = q.b[i] - 0.5 * q.b[i + n];
  run(&q, 1, 0.0, 400, thr, 1, &r1);

  for (k = 0; k < 2; ++k) {
    double f = k ? 1e-30 : 1e30, d = 0.0, big = 0.0;
    q2 = q;
    for (i = 0; i < 3 * n; ++i) q2.b[i] *= f;
    run(&q2, 1, 0.0, 400, thr, 1, &r2);
    for (i = 0; i < q.nl * 3 * q.nz; ++i) {
      if (cabs(r2.x[i] / f - r1.x[i]) > d) d = cabs(r2.x[i] / f - r1.x[i]);
      if (cabs(r1.x[i]) > big) big = cabs(r1.x[i]);
    }
    check(k ? "B times 1e-30: same decisions and solutions" : "B times 1e+30: same decisions and solutions",
          r2.st[1] == 0 && r2.iters == r1.iters && memcmp(r1.info, r2.info, sizeof(r1.info)) == 0 &&
          d < 1e-9 * big, d / big);
  }

  /* columns of very different size: the dependent one is still found, and
   * it is the third even when it is the largest */
  for (c = 0; c < 3; ++c) {
    double f[3] = {1.0, 1.0, 1.0};
    f[c] = 1e30;
    f[(c + 1) % 3] = 1e-30;
    q2 = q;
    for (k = 0; k < 3; ++k)
      for (i = 0; i < n; ++i) q2.b[i + n * k] *= f[k];
    run(&q2, 1, 0.0, 400, thr, 1, &r2);
    /* the largest column decides the convergence: its solution is checked */
    e = error(&q2, q2.b, r2.x, c, c + 1);
    check("columns times 1e+30, 1e-30 and 1: width 2, converged",
          r2.st[1] == 0 && r2.info[1] == 2 && r2.same, (double)r2.info[1]);
    check("columns times 1e+30, 1e-30 and 1: solution of the largest column", e < 1e-8, e);
  }
}

/* ------------------------------------------------------------------ */
/* 6. Shadow block, arguments, bad data, full rank                     */
/* ------------------------------------------------------------------ */
static void test_misc(void) {
  int n = 40, i, k, st[3], info[6], nloc, s, nl, nz, itermax = 10;
  double thr = 1e-11, e, deftol, drop[SMAX], bad[3];
  static cplx l2[NMAX * SMAX], l4[NMAX * SMAX], x[NMAX * SMAX * 4];

  set_h(&q, n, 0);
  set_z4(&q);
  set_proj(&q, n);
  q.s = 3;
  for (i = 0; i < 2 * n; ++i) q.b[i] = crnd();
  for (i = 0; i < n; ++i) q.b[i + 2 * n] = q.b[i] - 0.5 * q.b[i + n];

  /* a shadow block of full rank can not be paired with V_1 of rank 2 */
  q.has_shadow = 1;
  for (i = 0; i < 3 * n; ++i) q.shadow[i] = crnd();
  run(&q, 1, 0.0, 400, thr, 1, &r1);
  e = error(&q, q.b, r1.x, 0, 3);
  check("shadow block of another rank: replaced by V_1", r1.st[1] == 0 && r1.info[4] == 1 &&
        r1.info[1] == 2 && e < 1e-9, e);
  /* of the same rank: used */
  for (i = 0; i < n; ++i) q.shadow[i + 2 * n] = 2.0 * q.shadow[i + n];
  run(&q, 1, 0.0, 400, thr, 1, &r2);
  e = error(&q, q.b, r2.x, 0, 3);
  check("shadow block of the same rank: used", r2.st[1] == 0 && r2.info[4] == 0 &&
        r2.info[1] == 2 && e < 1e-9 &&
        memcmp(r1.x, r2.x, sizeof(cplx) * (size_t)(n * 3 * q.nz)) != 0, e);
  q.has_shadow = 0;

  /* full rank: the numbers of komega_bbicg_init, to the bit, as long as
   * nothing is left out ... */
  for (i = 0; i < 3 * n; ++i) q.b[i] = crnd();
  run(&q, 0, 0.0, 8, thr, 1, &r1);
  run(&q, 1, 0.0, 8, thr, 1, &r2);
  check("full rank, 8 iterations: x and residuals of komega_bbicg_init to the bit",
        r1.st[1] == 1 && r2.st[1] == 1 && r1.iters == 8 && r2.iters == 8 && r2.info[0] == 3 &&
        r2.info[2] == 0 && r2.info[3] == 0 &&
        memcmp(r1.x, r2.x, sizeof(cplx) * (size_t)(n * 3 * q.nz)) == 0 &&
        memcmp(r1.res, r2.res, sizeof(double) * (size_t)q.nz) == 0, (double)r2.info[2]);
  /* ... and to the end the same iterations and solutions: the Krylov
   * subspace of this small matrix is exhausted in the last iterations,
   * where komega_bbicg_init goes on with columns of rounding errors and
   * komega_bbicg_init_defl leaves them out */
  run(&q, 0, 0.0, 400, thr, 1, &r1);
  run(&q, 1, 0.0, 400, thr, 1, &r2);
  {
    double dx = 0.0, bx = 0.0;
    for (i = 0; i < n * 3 * q.nz; ++i) {
      if (cabs(r1.x[i] - r2.x[i]) > dx) dx = cabs(r1.x[i] - r2.x[i]);
      if (cabs(r1.x[i]) > bx) bx = cabs(r1.x[i]);
    }
    check("full rank: same iterations and solutions as without deflation",
          r1.st[1] == 0 && r2.st[1] == 0 && r1.iters == r2.iters && r2.info[1] == 3 &&
          r2.info[3] == 0 && dx < 1e-9 * bx, dx / bx);
  }
  /* A matrix with elements of very different sizes, H = diag(1e15, 0, 1):
   * the largest norm of a column of H V says nothing about the size of a
   * valid direction in the other eigenspaces. No such direction may be
   * left out as if it were a rounding error of the large one and the
   * result reported as converged. (With 1e15 the rounding errors of the
   * products, 1e15 epsilon, are themselves far above the threshold: the
   * solver can only report that; with 1e6 it has to converge.) */
  for (s = 0; s < 2; ++s) {
    int c;
    double worst = 0.0;
    q2.n = 3;
    for (i = 0; i < 9; ++i) q2.h[i] = 0.0;
    q2.h[0] = s == 0 ? 1e15 : 1e6;
    q2.h[8] = 1.0;
    q2.nz = 2;
    q2.z[0] = 0.5 + 0.5 * I;
    q2.z[1] = -1.0 + 0.1 * I;
    set_proj(&q2, 3);
    q2.s = 2;
    q2.has_shadow = 0;
    q2.b[0] = 1.0; q2.b[1] = 1.0; q2.b[2] = 1.0;
    q2.b[3] = 1.0; q2.b[4] = -1.0; q2.b[5] = 2.0;
    run(&q2, 1, 0.0, 50, 1e-10, 1, &r2);
    e = error(&q2, q2.b, r2.x, 0, 2);
    for (c = 0; c < 2; ++c)
      for (k = 0; k < 2; ++k)
        if (true_res(&q2, r2.x, c, k) > worst) worst = true_res(&q2, r2.x, c, k);
    if (s == 0)
      check("H = diag(1e15, 0, 1): reported as converged only with the true solutions",
            r2.st[1] == 0 ? (e < 1e-8 && worst < 1e-8) : (r2.st[1] == 1 || r2.st[1] == 6), e);
    else
      check("H = diag(1e6, 0, 1): converged, true solutions",
            r2.st[1] == 0 && e < 1e-8 && worst < 1e-8, e);
  }

  /* a shadow block which is exactly orthogonal to B (W^dagger V = 0, the
   * status 4 of komega_bbicg_init): replaced by V_1 */
  set_h(&q2, n, 0);
  set_z4(&q2);
  set_proj(&q2, n);
  q2.s = 2;
  for (i = 0; i < 2 * n; ++i) q2.b[i] = q2.shadow[i] = 0.0;
  for (i = 0; i < n / 2; ++i) {
    q2.b[i] = crnd();
    q2.b[i + n] = crnd();
    q2.shadow[i + n / 2] = crnd();
    q2.shadow[i + n / 2 + n] = crnd();
  }
  q2.has_shadow = 1;
  run(&q2, 0, 0.0, 400, thr, 1, &r1);
  run(&q2, 1, 0.0, 400, thr, 1, &r2);
  e = error(&q2, q2.b, r2.x, 0, 2);
  check("shadow block orthogonal to B: status 4 without deflation, replaced with it",
        r1.st[1] == 4 && r2.st[1] == 0 && r2.info[4] == 1 && e < 1e-8, e);
  q2.has_shadow = 0;

  run(&q, 0, 0.0, 400, thr, 1, &r1);
  e = res_excess(&q, &r1);
  check("without deflation: komega_bbicg_getdefl gives the width nrhs, nothing dropped",
        r1.info[0] == 3 && r1.info[1] == 3 && r1.info[2] == 0 && r1.info[3] == 0 &&
        r1.drop[0] == 0.0 && r1.drop[1] == 0.0 && r1.drop[2] == 0.0, 0.0);
  check("without deflation: residuals of the columns bound the true ones", e < 1e-9, e);
  /* the residuals of the columns are not all the same thing: after a few
   * iterations they must follow the true ones */
  run(&q, 1, 0.0, 4, thr, 1, &r2);
  e = 0.0;
  for (k = 0; k < q.nz; ++k)
    for (i = 0; i < 3; ++i) {
      double t = true_res(&q, r2.x, i, k), d = fabs(t - r2.rescol[i + 3 * k]) / t;
      if (d > e) e = d;
    }
  check("itermax: status 1, residuals of the columns are the true ones", r2.st[1] == 1 &&
        r2.iters == 4 && e < 1e-6, e);

  /* NaN in B (in a row of the last process which owns one) */
  q2 = q;
  q2.b[n - 1 + n] = NAN;
  run(&q2, 1, 0.0, 400, thr, 1, &r2);
  check("NaN in B: 5 on all the processes", r2.st[0] == -1 && r2.st[1] == 5 && r2.same,
        (double)r2.st[1]);

  /* columns which are the same on the rows of the first process only */
  set_dist(n);
  q2 = q;
  q2.s = 2;
  k = nprocs > 1 ? cnt[0] : n / 2;
  for (i = 0; i < k; ++i) q2.b[i + n] = q2.b[i];
  run(&q2, 1, 0.0, 400, thr, 1, &r2);
  e = error(&q2, q2.b, r2.x, 0, 2);
  check("columns equal on a part of the rows only: width 2", r2.st[1] == 0 && r2.info[1] == 2 &&
        r2.same && e < 1e-9, e);

  /* the last process owns nothing */
  empty_last = 1;
  q2 = q;
  for (i = 0; i < n; ++i) q2.b[i + 2 * n] = q2.b[i];
  run(&q2, 1, 0.0, 400, thr, 1, &r2);
  e = error(&q2, q2.b, r2.x, 0, 3);
  check("the last process owns no row: width 2 of 3, solutions", r2.st[1] == 0 &&
        r2.info[1] == 2 && r2.same && e < 1e-9, e);
  empty_last = 0;

#ifdef KOMEGA_TEST_MPI
  /* one process calls komega_bbicg_init and the others
   * komega_bbicg_init_defl, for a block with a zero column before another
   * one (the two routines would not make the same reductions): 7 on all */
  if (nprocs > 1) {
    set_dist(n);
    nloc = cnt[myrank];
    s = 3;
    nl = 2;
    nz = 2;
    to_local(n, 3, q.b, l2);
    for (i = 0; i < nloc; ++i) l2[i] = 0.0;
    memcpy(l4, l2, sizeof(cplx) * (size_t)(nloc * 3));
    x[0] = 777.0;
    deftol = 0.0;
    if (myrank == 0)
      komega_bbicg_init(&nloc, &s, &nl, &nz, x, q.z, &itermax, &thr, l2, l4, st, comm_ptr);
    else
      komega_bbicg_init_defl(&nloc, &s, &nl, &nz, x, q.z, &itermax, &thr, &deftol, l2, l4, st,
                             comm_ptr);
    check("komega_bbicg_init on one process, _init_defl on the others: 7 on all",
          st[0] == -1 && st[1] == 7 && agree(3, st) && x[0] == 777.0, (double)st[1]);
    if (st[1] == 0) komega_bbicg_finalize();
  }
#endif

  /* invalid deftol: 7, nothing allocated, nothing touched */
  set_dist(n);
  nloc = cnt[myrank];
  s = 2;
  nl = 2;
  nz = 2;
  bad[0] = -1e-3;
  bad[1] = 1.0;
  bad[2] = NAN;
  for (k = 0; k < 3; ++k) {
    for (i = 0; i < nloc * s; ++i) l2[i] = l4[i] = 1.0 + i;
    x[0] = 777.0;
    deftol = bad[k];
    komega_bbicg_init_defl(&nloc, &s, &nl, &nz, x, q.z, &itermax, &thr, &deftol, l2, l4, st,
                           comm_ptr);
    check("deftol negative, 1 or NaN: 7, x and v2 untouched",
          st[0] == -1 && st[1] == 7 && x[0] == 777.0 && (nloc == 0 || l2[0] == 1.0), (double)st[1]);
  }
  /* ... and the solver is free for the next solve; not initialized: the
   * two routines do nothing */
  info[0] = -5;
  drop[0] = -5.0;
  komega_bbicg_getdefl(info, drop);
  bad[0] = -5.0;
  komega_bbicg_getresidual_col(bad);
  check("not initialized: komega_bbicg_getdefl and _getresidual_col do nothing",
        info[0] == -5 && drop[0] == -5.0 && bad[0] == -5.0, 0.0);
  q2 = q;
  run(&q2, 1, 0.0, 400, thr, 1, &r2);
  check("a solve after the refused ones", r2.st[1] == 0, (double)r2.st[1]);
}

int main(int argc, char **argv) {
#ifdef KOMEGA_TEST_MPI
  int comm;
  MPI_Init(&argc, &argv);
  comm = (int)MPI_Comm_c2f(MPI_COMM_WORLD);
  comm_ptr = &comm;
  MPI_Comm_rank(MPI_COMM_WORLD, &myrank);
  MPI_Comm_size(MPI_COMM_WORLD, &nprocs);
  if (nprocs > 64) {
    /* (the tables of the distribution have 64 entries; the same on all
     * the processes, before any collective call of the tests) */
    if (myrank == 0) printf("test_block_defl: not more than 64 processes\n");
    MPI_Finalize();
    return 1;
  }
#else
  (void)argc;
  (void)argv;
#endif
  test_initial();
  test_tolerance();
  test_iteration();
  test_shifts();
  test_scale();
  test_misc();
#ifdef KOMEGA_TEST_MPI
  {
    int tot = 0;
    MPI_Allreduce(&nfail, &tot, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    nfail = tot;
    MPI_Finalize();
  }
#endif
  if (myrank == 0) {
    if (nfail == 0) printf("test_block_defl: all checks passed\n");
    else printf("test_block_defl: %d checks FAILED\n", nfail);
  }
  return nfail != 0;
}
