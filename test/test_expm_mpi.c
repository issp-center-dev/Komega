/*
 * ISSP Math Library - A library for solving linear systems in materials science
 * Copyright (C) 2016 Mitsuaki Kawamura
 *
 * Test of the Krylov-subspace time evolution (libkomega_expm) on several
 * processes (MPI build only; run by "make check", see run_tests.sh).
 *
 * H = D + g |u><u| with a diagonal D is distributed, with a different number
 * of elements on each process (none on the first one in one of the cases).
 * The term with u couples the processes (its product needs a reduction).
 *
 *  1. The result against exp(coef d_i) psi_i for g = 0, and for g /= 0
 *     against the same evolution of the whole vector on one process without
 *     a communicator (that path is compared with exact results in
 *     test_expm.c); the same status and the same number of products on all
 *     the processes.
 *  2. Vectors too large or too small for the plain inner product, of a
 *     different size on each process.
 *  3. A failure on one process only must stop all of them with the same
 *     code: NaN from the product on the last process, and an invalid local
 *     dimension on the last process. A process left waiting in a reduction
 *     shows up as a timeout of the test.
 *  4. Arguments which are valid on each process but not the same on all of
 *     them (coef, mmax, itermax, tol), a NULL vector on one process (allowed
 *     without elements, an error with elements), and work arrays on one
 *     process with values which cannot belong to a running evolution or
 *     which differ from those of the others: the same code on all the
 *     processes, and no hang.
 */
#include <mpi.h>
#include <complex.h>
#include <math.h>
#include <stdio.h>
#include "komega_expm_wrap.h"

#define NLOC 7
#define MAXPROC 32           /* the comparison with one process is skipped above this */

static int rank, size, nfail = 0;

typedef struct {
  int n;                     /* local size */
  double d[NLOC];            /* local part of the diagonal of H */
  double complex u[NLOC];    /* local part of u */
  double g;                  /* strength of the coupling */
  int ncall;
  int poison;                /* this process returns NaN from the n-th product on */
} local_t;

static void matvec(const double complex *v, double complex *out, void *ctx) {
  local_t *c = (local_t *)ctx;
  int i;
  double complex uv = 0.0, all = 0.0;
  if (c->g != 0.0) {
    for (i = 0; i < c->n; i++) uv += conj(c->u[i]) * v[i];
    MPI_Allreduce(&uv, &all, 1, MPI_C_DOUBLE_COMPLEX, MPI_SUM, MPI_COMM_WORLD);
  }
  for (i = 0; i < c->n; i++) out[i] = c->d[i] * v[i] + c->g * all * c->u[i];
  c->ncall++;
  if (c->poison > 0 && c->ncall >= c->poison && c->n > 0) out[0] = NAN;
}

/* The same value on all the processes? */
static void check_same(const char *what, int value, int expected) {
  int lo, hi;
  MPI_Allreduce(&value, &lo, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
  MPI_Allreduce(&value, &hi, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
  if (lo != hi || (expected >= 0 && lo != expected)) {
    nfail++;
    if (rank == 0) printf("  FAILED %s: %d..%d over the processes, expected %d\n", what, lo, hi, expected);
  } else if (rank == 0) {
    printf("  ok     %s (%d)\n", what, lo);
  }
}

static void check_small(const char *what, double err, double bound) {
  double all;
  MPI_Allreduce(&err, &all, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
  if (!(all < bound)) {
    nfail++;
    if (rank == 0) printf("  FAILED %s: %.2e\n", what, all);
  } else if (rank == 0) {
    printf("  ok     %s (%.1e)\n", what, all);
  }
}

/* The part of process r: the same numbers wherever this is called. */
static int part_size(int r, int empty_first) {
  return (empty_first && r == 0) ? 0 : NLOC - (r % 3);
}
static void part(int r, int n, double *d, double complex *u, double complex *psi) {
  int i, g;
  for (i = 0; i < n; i++) {
    g = r * NLOC + i;
    d[i] = 2.0 * sin(0.9 * g + 0.3) + 0.1 * r;
    u[i] = (cos(2.3 * g) + I * sin(1.1 * g)) / sqrt((double)size * NLOC);
    psi[i] = cos(1.7 * g) + I * sin(0.4 * g + 1.0);
  }
}

static void setup(local_t *loc, double complex *psi, int empty_first) {
  loc->n = part_size(rank, empty_first);
  loc->ncall = 0;
  loc->poison = 0;
  loc->g = 0.0;
  part(rank, loc->n, loc->d, loc->u, psi);
}

/* The whole problem on this process, for the reference without communicator */
typedef struct {
  int n;
  double d[MAXPROC * NLOC];
  double complex u[MAXPROC * NLOC];
  double g;
} whole_t;

static void matvec_whole(const double complex *v, double complex *out, void *ctx) {
  whole_t *c = (whole_t *)ctx;
  double complex uv = 0.0;
  int i;
  for (i = 0; i < c->n; i++) uv += conj(c->u[i]) * v[i];
  for (i = 0; i < c->n; i++) out[i] = c->d[i] * v[i] + c->g * uv * c->u[i];
}

/* max_i |psi_i / scale_r - ref_i| w_r over the local part, where ref is
 * exp(coef H) psi_0 computed on this process alone, the initial vector of
 * process r is multiplied by scale_r = scale * fac^r, and w_r = fac^r. */
static double diff_from_one_process(const komega_expm_problem *p0, double g, double complex coef,
                                    const double complex *psi, int empty_first, double scale,
                                    double fac) {
  static whole_t w;
  static double complex ref[MAXPROC * NLOC];
  komega_expm_problem p = *p0;
  double err = 0.0;
  int r, i, off = 0, n, code;
  w.n = 0;
  w.g = g;
  for (r = 0; r < size; r++) {
    n = part_size(r, empty_first);
    part(r, n, w.d + w.n, w.u + w.n, ref + w.n);
    for (i = 0; i < n; i++) ref[w.n + i] *= pow(fac, r);
    if (r < rank) off += n;
    w.n += n;
  }
  p.ndim = w.n;
  p.matvec = matvec_whole;
  p.ctx = &w;
  p.has_comm = 0;
  code = komega_expm_apply(&p, coef, ref, NULL);
  if (code != KOMEGA_EXPM_FINISHED) return 1e300;
  n = part_size(rank, empty_first);
  for (i = 0; i < n; i++) err = fmax(err, cabs(psi[i] / scale - ref[off + i]));
  return err;
}

int main(int argc, char **argv) {
  local_t loc;
  komega_expm_problem p = {0};
  komega_expm_result res;
  double complex psi0[NLOC], psi[NLOC];
  double complex coef;
  double err;
  int i, code, empty;

  MPI_Init(&argc, &argv);
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  MPI_Comm_size(MPI_COMM_WORLD, &size);

  p.mmax = 10;
  p.itermax = 10000;
  p.tol = 1e-11;
  p.matvec = matvec;
  p.ctx = &loc;
  komega_expm_set_comm(&p, MPI_COMM_WORLD);

  for (empty = 0; empty < 2; empty++) {
    static const double complex coefs[] = {-6.0 * I, -1.5, 0.4 - 3.0 * I};
    size_t ic;
    for (ic = 0; ic < 3; ic++) {
      coef = coefs[ic];
      setup(&loc, psi0, empty);
      p.ndim = loc.n;
      for (i = 0; i < loc.n; i++) psi[i] = psi0[i];
      code = komega_expm_apply(&p, coef, psi, &res);
      check_same("status of a regular run", code, KOMEGA_EXPM_FINISHED);
      check_same("number of products", res.nprod, -1);
      check_same("number of sub-steps", res.nstep, -1);
      check_same("products counted by the callback", loc.ncall - res.nprod, 0);
      err = 0.0;
      for (i = 0; i < loc.n; i++)
        err = fmax(err, cabs(psi[i] - cexp(coef * loc.d[i]) * psi0[i]));
      check_small("result against exp(coef d) psi", err, 1e-9);

      /* with the coupling between the processes */
      if (size <= MAXPROC) {
        setup(&loc, psi0, empty);
        loc.g = 0.8;
        for (i = 0; i < loc.n; i++) psi[i] = psi0[i];
        code = komega_expm_apply(&p, coef, psi, &res);
        check_same("status with a coupling between the processes", code, KOMEGA_EXPM_FINISHED);
        check_same("  number of products", res.nprod, -1);
        err = diff_from_one_process(&p, loc.g, coef, psi, empty, 1.0, 1.0);
        check_small("  result against the evolution on one process", err, 1e-9);
      }
    }
  }

  /* Vectors whose squared norm overflows or underflows, with elements of a
   * different size on each process: the scale used for the normalization
   * must be that of all the processes (with a local one the direction of
   * the vector changes, which the coupling makes visible). */
  for (i = 0; i < 2 && size <= MAXPROC; i++) {
    double scale = (i == 0 ? 1e200 : 1e-200);
    int k;
    coef = -6.0 * I;
    setup(&loc, psi0, 0);
    loc.g = 0.8;
    p.ndim = loc.n;
    for (k = 0; k < loc.n; k++) psi[k] = psi0[k] * (scale * pow(1e-3, rank));
    code = komega_expm_apply(&p, coef, psi, &res);
    check_same(i == 0 ? "status with a huge vector" : "status with a tiny vector", code,
               KOMEGA_EXPM_FINISHED);
    err = diff_from_one_process(&p, loc.g, coef, psi, 0, scale, 1e-3);
    check_small("  result against the evolution on one process", err, 1e-9);
  }

  /* NaN on the last process only, from the first product and later */
  for (i = 1; i <= 13; i += 12) {
    if (i > 1 && size == 1) continue; /* (one process: finished before that) */
    setup(&loc, psi0, 0);
    p.ndim = loc.n;
    if (rank == size - 1) loc.poison = i;
    coef = -40.0 * I;
    code = komega_expm_apply(&p, coef, psi0, &res);
    check_same("NaN on one process", code, KOMEGA_EXPM_NONFINITE);
    check_same("  products until then", res.nprod, i);
  }

  /* invalid local dimension on the last process only: wrapper and library */
  setup(&loc, psi0, 0);
  p.ndim = (rank == size - 1) ? -1 : loc.n;
  code = komega_expm_apply(&p, coef, psi0, &res);
  check_same("ndim < 0 on one process (wrapper)", code, KOMEGA_EXPM_ERR_ARG);
  {
    int ndim = (rank == size - 1) ? -1 : loc.n, mmax = 4, itermax = 10, status[3], iwork[16];
    int comm = (int)MPI_Comm_c2f(MPI_COMM_WORLD);
    double tol = 1e-8, est[2], rwork[2 * 4 + 16];
    double complex v[NLOC], basis[4 * NLOC];
    komega_expm_init(&ndim, &mmax, &itermax, &coef, &tol, psi0, v, basis, rwork, iwork,
                     status, est, &comm);
    check_same("ndim < 0 on one process (library)", status[1], 2);
    check_same("  nothing to do", status[0], 0);
  }

  /* Arguments which differ between the processes. Each value is valid by
   * itself; without a common decision the processes would take different
   * branches (the one with coef = 0 returns at once) and the others would
   * wait in a reduction for ever. */
  if (size > 1) {
    int last = (rank == size - 1), which;
    for (which = 0; which < 5; which++) {
      static const char *what[] = {"coef = 0 on one process", "coef differs", "mmax differs",
                                   "itermax differs", "tol differs"};
      komega_expm_problem q = p;
      setup(&loc, psi0, 0);
      q.ndim = loc.n;
      coef = -I;
      if (which == 0 && last) coef = 0.0;
      if (which == 1 && last) coef = -I + 1e-9;
      if (which == 2 && last) q.mmax = p.mmax + 1;
      if (which == 3 && last) q.itermax = p.itermax + 1;
      if (which == 4 && last) q.tol = p.tol * 2.0;
      for (i = 0; i < loc.n; i++) psi[i] = psi0[i];
      code = komega_expm_apply(&q, coef, psi, &res);
      check_same(what[which], code, KOMEGA_EXPM_ERR_ARG);
      check_same("  no product", loc.ncall, 0);
    }
  }

  /* A NULL vector: allowed on a process without elements ... */
  setup(&loc, psi0, 1);
  p.ndim = loc.n;
  coef = -6.0 * I;
  for (i = 0; i < loc.n; i++) psi[i] = psi0[i];
  code = komega_expm_apply(&p, coef, loc.n == 0 ? NULL : psi, &res);
  check_same("NULL vector on the process without elements", code, KOMEGA_EXPM_FINISHED);
  err = 0.0;
  for (i = 0; i < loc.n; i++) err = fmax(err, cabs(psi[i] - cexp(coef * loc.d[i]) * psi0[i]));
  check_small("  result against exp(coef d) psi", err, 1e-9);
  /* ... and an error of all the processes with elements */
  setup(&loc, psi0, 0);
  p.ndim = loc.n;
  code = komega_expm_apply(&p, coef, rank == size - 1 ? NULL : psi0, &res);
  check_same("NULL vector on one process with elements", code, KOMEGA_EXPM_ERR_ARG);
  check_same("  no product", loc.ncall, 0);

  /* Work arrays damaged on the last process only, after three products
   * (the entries needed for the common decision are intact): all the
   * processes get the code 2. The first three values cannot belong to a
   * running evolution; the last three are admissible by themselves and are
   * found because they differ from those of the other processes (without
   * that comparison the processes would do different numbers of reductions
   * and wait for each other). */
  if (size > 1) {
    int ndim, mmax = 4, itermax = 50, status[3], iwork[16], k, n;
    int comm = (int)MPI_Comm_c2f(MPI_COMM_WORLD);
    double tol = 1e-8, est[2], rwork[2 * 4 + 16];
    double complex v[NLOC], hv[NLOC], basis[4 * NLOC];
    for (k = 0; k < 6; k++) {
      static const char *what[] = {"dimension = 0 in the work array of one process",
                                   "NaN in the real work array of one process",
                                   "mmax changed in the work array of one process",
                                   "dimension 4 -> 1 in the work array of one process",
                                   "product counter 3 -> 5 in the work array of one process",
                                   "another positive tol in the work array of one process"};
      setup(&loc, psi0, 0);
      loc.g = 0.8;
      ndim = loc.n;
      coef = -6.0 * I;
      komega_expm_init(&ndim, &mmax, &itermax, &coef, &tol, psi0, v, basis, rwork, iwork,
                       status, est, &comm);
      for (n = 0; n < 3; n++) {
        matvec(v, hv, &loc);
        komega_expm_update(hv, v, psi0, basis, rwork, iwork, status, est);
      }
      check_same("  (running after three products)", status[0], 4);
      check_same("  (dimension 4)", iwork[4], 4);
      matvec(v, hv, &loc);
      if (rank == size - 1) {
        if (k == 0) iwork[4] = 0;
        if (k == 1) rwork[5] = NAN;
        if (k == 2) iwork[2] = 5;
        if (k == 3) iwork[4] = 1;
        if (k == 4) iwork[5] = 5;
        if (k == 5) rwork[4] = 1e-6;
      }
      komega_expm_update(hv, v, psi0, basis, rwork, iwork, status, est);
      check_same(what[k], status[1], 2);
      check_same("  stopped", status[0], 0);
    }
  }

  if (rank == 0) {
    if (nfail == 0)
      printf("test_expm_mpi: all checks passed\n");
    else
      printf("test_expm_mpi: %d checks FAILED\n", nfail);
  }
  MPI_Finalize();
  return nfail == 0 ? 0 : 1;
}
