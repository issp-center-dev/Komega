/*
 * ISSP Math Library - A library for solving linear systems in materials science
 * Copyright (C) 2016 Mitsuaki Kawamura
 *
 * Multi-process test of komega_wrap.h and of the collective decisions of the
 * shifted BiCG solver (run by "make check" with mpirun when the library is
 * built with MPI, see run_tests.sh).
 *
 * H is diagonal and non-Hermitian; every process owns NLOC components.  The
 * things tested here cannot be seen with one process:
 *   - a failure that exists on one process only (NaN in its part of a vector,
 *     an invalid local dimension) must stop all processes with the same code.
 *     If it does not, the other processes wait in a reduction and the test is
 *     killed by the timeout of run_tests.sh.
 */
#include <mpi.h>
#include <complex.h>
#include <math.h>
#include <stdio.h>
#include "komega_wrap.h"

#define NLOC 6
#define NZ 4

static int rank, size, nfail = 0;

typedef struct {
  double complex d[NLOC];   /* local part of the diagonal of H */
  int ncall;
  int poison;               /* this process returns NaN from the n-th product on */
  int nproj;
  int poison_proj;          /* this process alone spoils r_l from the n-th projection on */
} local_t;

static void matvec(const double complex *v, double complex *out, void *ctx) {
  local_t *c = (local_t *)ctx;
  int i;
  for (i = 0; i < NLOC; i++) out[i] = c->d[i] * v[i];
  c->ncall++;
  if (c->poison > 0 && c->ncall >= c->poison) out[0] = NAN;
}

static void matvec_dagger(const double complex *v, double complex *out, void *ctx) {
  local_t *c = (local_t *)ctx;
  int i;
  for (i = 0; i < NLOC; i++) out[i] = conj(c->d[i]) * v[i];
}

/* r_l[0] = sum over all processes of v (left vector = (1, ..., 1)) */
static void project(const double complex *v, double complex *r_l, void *ctx) {
  local_t *c = (local_t *)ctx;
  double complex s = 0.0;
  int i;
  for (i = 0; i < NLOC; i++) s += v[i];
  MPI_Allreduce(&s, r_l, 1, MPI_C_DOUBLE_COMPLEX, MPI_SUM, MPI_COMM_WORLD);
  /* a faulty projection: the value differs between the processes */
  c->nproj++;
  if (c->poison_proj > 0 && c->nproj >= c->poison_proj) r_l[0] = NAN;
}

/* All processes must hold the same code. */
static void check_code(const char *what, int code, int expected) {
  int lo, hi;
  MPI_Allreduce(&code, &lo, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
  MPI_Allreduce(&code, &hi, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
  if (lo != expected || hi != expected) {
    nfail++;
    if (rank == 0)
      printf("  FAILED %s: codes %d..%d over the processes, expected %d\n", what, lo,
             hi, expected);
  }
}

int main(int argc, char **argv) {
  local_t loc;
  komega_bicg_problem p = {0};
  komega_bicg_state state = {0};
  double complex z[NZ], rhs[NLOC], x[NZ], ref[NZ];
  double err;
  int i, k, code, iter, total;

  MPI_Init(&argc, &argv);
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  MPI_Comm_size(MPI_COMM_WORLD, &size);

  loc.ncall = 0;
  loc.poison = 0;
  loc.nproj = 0;
  loc.poison_proj = 0;
  for (i = 0; i < NLOC; i++) {
    int g = rank * NLOC + i;                 /* global index */
    loc.d[i] = 0.3 * (g + 1) + 0.1 * I * (g % 3);
    rhs[i] = 1.0;
  }
  for (k = 0; k < NZ; k++) {
    double complex s = 0.0;
    z[k] = -1.0 + 0.7 * k + 0.5 * I;
    for (i = 0; i < NLOC; i++) s += 1.0 / (z[k] - loc.d[i]);
    MPI_Allreduce(&s, &ref[k], 1, MPI_C_DOUBLE_COMPLEX, MPI_SUM, MPI_COMM_WORLD);
  }

  p.ndim = NLOC;
  p.nl = 1;
  p.nz = NZ;
  p.z = z;
  p.threshold = 1e-12;
  p.matvec = matvec;
  p.matvec_dagger = matvec_dagger;
  p.project = project;
  p.ctx = &loc;
  komega_bicg_set_comm(&p, MPI_COMM_WORLD);

  /* 1. itermax, resume, compare with the exact result */
  p.itermax = 3;
  code = komega_bicg_solve(&p, rhs, x, &state, NULL, &iter);
  check_code("first run", code, KOMEGA_ITERMAX);
  p.itermax = 500;
  code = komega_bicg_solve(&p, NULL, x, &state, NULL, &iter);
  check_code("resumed run", code, KOMEGA_CONVERGED);
  err = 0.0;
  for (k = 0; k < NZ; k++) {
    double d = cabs(x[k] - ref[k]);
    err = isfinite(d) ? fmax(err, d) : INFINITY;
  }
  if (!(err < 1e-8)) nfail++;
  if (rank == 0)
    printf("%d processes, %d iterations, max error %.3e\n", size, iter, err);

  /* 2. recalc from the saved state */
  code = komega_bicg_recalc(&p, &state, x, NULL);
  check_code("recalc", code, KOMEGA_CONVERGED);

  /* 3. NaN on the last process only: all processes must stop with code 5 */
  loc.ncall = 0;
  loc.poison = (rank == size - 1) ? 2 : 0;
  code = komega_bicg_solve(&p, rhs, x, NULL, NULL, &iter);
  loc.poison = 0;
  check_code("NaN on one process", code, KOMEGA_NONFINITE);

  /* 3b. r_l is NaN on the last process only (the other processes hold a
   *     finite value): the decision to stop must still be common */
  loc.nproj = 0;
  loc.poison_proj = (rank == size - 1) ? 2 : 0;
  code = komega_bicg_solve(&p, rhs, x, NULL, NULL, &iter);
  loc.poison_proj = 0;
  check_code("NaN in r_l on one process", code, KOMEGA_NONFINITE);

  /* 3c. missing output array on the last process only */
  code = komega_bicg_solve(&p, rhs, rank == size - 1 ? NULL : x, NULL, NULL, &iter);
  check_code("x == NULL on one process", code, KOMEGA_ERR_ARG);
  code = komega_bicg_recalc(&p, &state, rank == size - 1 ? NULL : x, NULL);
  check_code("recalc, x == NULL on one process", code, KOMEGA_ERR_ARG);

  /* 4. invalid local dimension on the last process only: nobody may enter
   *    the solver */
  if (rank == size - 1) p.ndim = -1;
  code = komega_bicg_solve(&p, rhs, x, NULL, NULL, &iter);
  check_code("invalid dimension on one process", code, KOMEGA_ERR_ARG);
  code = komega_bicg_recalc(&p, &state, x, NULL);
  check_code("recalc, invalid dimension on one process", code, KOMEGA_ERR_ARG);
  p.ndim = NLOC;

  /* 5. still usable */
  p.itermax = 500;
  code = komega_bicg_solve(&p, rhs, x, NULL, NULL, &iter);
  check_code("final run", code, KOMEGA_CONVERGED);

  komega_bicg_state_free(&state);
  MPI_Allreduce(&nfail, &total, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
  if (rank == 0)
    printf(total ? "test_wrap_mpi: FAILED\n" : "test_wrap_mpi: all checks passed\n");
  MPI_Finalize();
  return total ? 1 : 0;
}
