/*
 * The solver objects of the shifted BiCG method (komega_bicg_solver_*) and
 * komega_bicg_green on several processes (library built with -D__MPI).
 *
 * The matrix is H = D + u w^dagger (diagonal plus rank one, complex, not
 * Hermitian) with the vectors distributed unevenly over the processes; the
 * reference is the closed form of (z - H)^{-1} b (Sherman-Morrison).
 *
 *  A. Two objects on the same communicator, one iteration each in turn:
 *     the same results as the solves alone with komega_bicg_init (with
 *     the communicator) and as the reference.
 *  B. The communicator split in two halves: each half solves its own
 *     problem with its own object at the same time.
 *  C. NaN on one process only: all the processes stop with the code 5; the
 *     other object goes on to convergence.
 *  D. komega_bicg_green: result; an error returned by a product on one
 *     process only stops all of them with the code 8; the call is repeated.
 *  E. An invalid local dimension on one process only: create returns -1 on
 *     all of them and nothing is created.
 *  F. komega_bicg_solver_agree, and create without a communicator.
 *
 * A process which leaves alone makes the others wait in a reduction: run
 * under "timeout".
 */
#include <mpi.h>
#include <complex.h>
#include <limits.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "komega.h"

#define NLOC_MAX 64
#define NZ 3
#define NL 2

static int nfail = 0, ncheck = 0, world_rank = 0;

#define CHECK(cond, ...) \
  do { \
    ncheck++; \
    if (!(cond)) { \
      nfail++; \
      printf("FAILED (rank %d, line %d): ", world_rank, __LINE__); \
      printf(__VA_ARGS__); \
      printf("\n"); \
    } \
  } while (0)

typedef struct {
  MPI_Comm comm;
  int fcomm;
  int rank, size;
  int n;     /* local dimension */
  int seed;  /* which problem */
  double complex d[NLOC_MAX], u[NLOC_MAX], w[NLOC_MAX], b[NLOC_MAX], l[NL][NLOC_MAX];
  double complex z[NZ];
  double complex v2[NLOC_MAX], v12[NLOC_MAX], v4[NLOC_MAX], v14[NLOC_MAX], r_l[NL];
  double complex x[NL * NZ];
  int status[3];
  komega_bicg_solver *s;
  /* for the products given to komega_bicg_green */
  int count, fail_at, fail_rank, fail_code;
} prob;

static void prob_make(prob *p, MPI_Comm comm, int seed) {
  int i, k, r, off = 0;
  memset(p, 0, sizeof(*p));
  p->comm = comm;
  p->fcomm = (int)MPI_Comm_c2f(comm);
  MPI_Comm_rank(comm, &p->rank);
  MPI_Comm_size(comm, &p->size);
  p->seed = seed;
  p->n = 5 + 2 * p->rank;
  for (r = 0; r < p->rank; r++) off += 5 + 2 * r;
  for (i = 0; i < p->n; i++) {
    double g = (double)(off + i) + 0.37 * seed;
    p->d[i] = cos(1.3 * g) + 0.2 * I * sin(0.7 * g);
    p->u[i] = 0.3 * (sin(2.1 * g + 0.3) + I * cos(1.7 * g));
    p->w[i] = 0.3 * (cos(0.9 * g) + I * sin(1.1 * g + 0.5));
    p->b[i] = sin(0.37 * g + 1.0) + I * cos(0.53 * g);
    for (k = 0; k < NL; k++) p->l[k][i] = cos((k + 1) * 0.41 * g) + I * sin((k + 2) * 0.29 * g);
  }
  for (k = 0; k < NZ; k++) p->z[k] = -0.8 + 0.8 * k + (0.7 + 0.1 * seed) * I;
}

/* <a|b> over the communicator of p */
static double complex gdot(const prob *p, const double complex *a, const double complex *b) {
  double loc[2], all[2];
  double complex acc = 0;
  int i;
  for (i = 0; i < p->n; i++) acc += conj(a[i]) * b[i];
  loc[0] = creal(acc); loc[1] = cimag(acc);
  MPI_Allreduce(loc, all, 2, MPI_DOUBLE, MPI_SUM, p->comm);
  return all[0] + I * all[1];
}

static void matvec(const prob *p, const double complex *v, double complex *hv, int adj) {
  int i;
  double complex c = adj ? gdot(p, p->u, v) : gdot(p, p->w, v);
  for (i = 0; i < p->n; i++)
    hv[i] = (adj ? conj(p->d[i]) : p->d[i]) * v[i] + (adj ? p->w[i] : p->u[i]) * c;
}

static void project(const prob *p, const double complex *v, double complex *r_l) {
  int k;
  for (k = 0; k < NL; k++) r_l[k] = gdot(p, p->l[k], v);
}

/* Closed form of the projected solutions */
static void reference(const prob *p, double complex *xref) {
  double complex ab[NLOC_MAX], au[NLOC_MAX], wab, wau, f;
  int i, k, iz;
  for (iz = 0; iz < NZ; iz++) {
    for (i = 0; i < p->n; i++) {
      ab[i] = p->b[i] / (p->z[iz] - p->d[i]);
      au[i] = p->u[i] / (p->z[iz] - p->d[i]);
    }
    wab = gdot(p, p->w, ab);
    wau = gdot(p, p->w, au);
    f = wab / (1.0 - wau);
    for (i = 0; i < p->n; i++) ab[i] += f * au[i];
    for (k = 0; k < NL; k++) xref[k + NL * iz] = gdot(p, p->l[k], ab);
  }
}

static double ref_error(const prob *p) {
  double complex xref[NL * NZ];
  double err = 0.0;
  int i;
  reference(p, xref);
  for (i = 0; i < NL * NZ; i++) {
    double e = cabs(p->x[i] - xref[i]);
    if (!(e <= err)) err = e;
  }
  return err;
}

static void prob_start(prob *p) {
  memcpy(p->v2, p->b, sizeof(p->b));
  memcpy(p->v4, p->b, sizeof(p->b));
  p->status[0] = p->status[1] = p->status[2] = 0;
}

static void prob_products(prob *p) {
  project(p, p->v2, p->r_l);
  matvec(p, p->v2, p->v12, 0);
  matvec(p, p->v4, p->v14, 1);
}

static void solve_old(prob *p) {
  int nl = NL, nz = NZ, itermax = 300;
  double threshold = 1e-12;
  prob_start(p);
  komega_bicg_init(&p->n, &nl, &nz, p->x, p->z, &itermax, &threshold, &p->fcomm);
  while (p->status[0] >= 0) {
    prob_products(p);
    komega_bicg_update(p->v12, p->v2, p->v14, p->v4, p->x, p->r_l, p->status);
  }
  komega_bicg_finalize();
}

static int h_create(prob *p) {
  prob_start(p);
  return komega_bicg_solver_create(&p->s, p->n, NL, NZ, p->x, p->z, 300, 1e-12, &p->fcomm);
}

static void h_step(prob *p) {
  prob_products(p);
  komega_bicg_solver_step(p->s, p->v12, p->v2, p->v14, p->v4, p->x, p->r_l, p->status);
}

/* The results of two runs are compared within a tolerance, not bit by bit:
 * MPI does not promise that MPI_Allreduce adds in the same order in every
 * call (MPICH 5.0.3 on 4 processes changes the order after the first calls
 * on a communicator, which moves the sums by one unit in the last place). */
static int same_x(const prob *a, const prob *b) {
  int i;
  for (i = 0; i < NL * NZ; i++)
    if (!(cabs(a->x[i] - b->x[i]) < 1e-9)) return 0;
  return 1;
}

/* The three numbers of status are the same on all the processes */
static int same_status(const prob *p) {
  int lo[3], hi[3];
  MPI_Allreduce((void *)p->status, lo, 3, MPI_INT, MPI_MIN, p->comm);
  MPI_Allreduce((void *)p->status, hi, 3, MPI_INT, MPI_MAX, p->comm);
  return lo[0] == hi[0] && lo[1] == hi[1] && lo[2] == hi[2];
}

/* Products for komega_bicg_green */
static int g_matvec(void *ctx, int64_t ndim, const double complex *v, double complex *hv) {
  prob *p = (prob *)ctx;
  if (ndim != p->n) return 90;
  p->count++;
  matvec(p, v, hv, 0);
  if (p->fail_at > 0 && p->count == p->fail_at && p->rank == p->fail_rank) return p->fail_code;
  return 0;
}
static int g_matvec_adj(void *ctx, int64_t ndim, const double complex *v, double complex *hv) {
  prob *p = (prob *)ctx;
  if (ndim != p->n) return 90;
  matvec(p, v, hv, 1);
  return 0;
}
static int g_project(void *ctx, int64_t ndim, int nl, const double complex *v,
                     double complex *r_l) {
  prob *p = (prob *)ctx;
  if (ndim != p->n || nl != NL) return 91;
  project(p, v, r_l);
  return 0;
}

static void run(MPI_Comm comm, const char *name) {
  static prob a, b, ra, rb, keep;
  int more, k, code, st[3], cb, iter, last;

  prob_make(&a, comm, 1);
  prob_make(&b, comm, 2);
  last = a.size - 1;
  ra = a; rb = b;
  solve_old(&ra); solve_old(&rb);
  CHECK(ra.status[1] == 0 && rb.status[1] == 0, "%s: reference solves (%d,%d)", name,
        ra.status[1], rb.status[1]);
  CHECK(ref_error(&ra) < 1e-9 && ref_error(&rb) < 1e-9, "%s: closed form (%g, %g)", name,
        ref_error(&ra), ref_error(&rb));

  /* A. two objects on one communicator */
  CHECK(h_create(&a) == 0 && h_create(&b) == 0, "%s: create", name);
  do {
    more = 0;
    if (a.status[0] >= 0) { h_step(&a); more = 1; }
    if (b.status[0] >= 0) { h_step(&b); more = 1; }
  } while (more);
  CHECK(a.status[1] == 0 && same_x(&a, &ra) && ref_error(&a) < 1e-9,
        "%s: object a in turn differs (status %d, %g)", name, a.status[1], ref_error(&a));
  CHECK(b.status[1] == 0 && same_x(&b, &rb) && ref_error(&b) < 1e-9,
        "%s: object b in turn differs (status %d, %g)", name, b.status[1], ref_error(&b));
  komega_bicg_solver_destroy(&a.s);
  komega_bicg_solver_destroy(&b.s);

  /* C. NaN on the last process only, in the third iteration of a */
  CHECK(h_create(&a) == 0 && h_create(&b) == 0, "%s: create", name);
  for (k = 0; k < 2; k++) { h_step(&a); h_step(&b); }
  keep = a;
  prob_products(&a);
  if (a.rank == last) a.v12[1] = NAN;
  komega_bicg_solver_step(a.s, a.v12, a.v2, a.v14, a.v4, a.x, a.r_l, a.status);
  CHECK(a.status[0] < 0 && a.status[1] == 5, "%s: NaN on one process: status (%d,%d)", name,
        a.status[0], a.status[1]);
  CHECK(komega_bicg_solver_getstate(a.s, &iter, st) == KOMEGA_SOLVER_FAILED, "%s: FAILED", name);
  CHECK(memcmp(a.x, keep.x, sizeof(a.x)) == 0, "%s: x changed by the failed iteration", name);
  while (b.status[0] >= 0) h_step(&b);
  CHECK(b.status[1] == 0 && same_x(&b, &rb), "%s: the other object after the failure", name);
  komega_bicg_solver_destroy(&a.s);
  komega_bicg_solver_destroy(&b.s);
  CHECK(h_create(&a) == 0, "%s: create after the failure", name);
  while (a.status[0] >= 0) h_step(&a);
  CHECK(a.status[1] == 0 && same_x(&a, &ra), "%s: solve after the failure", name);
  komega_bicg_solver_destroy(&a.s);

  /* D. komega_bicg_green */
  memset(a.x, 0, sizeof(a.x));
  a.count = 0; a.fail_at = 0;
  cb = -1;
  code = komega_bicg_green(a.n, NL, NZ, a.z, a.b, a.x, 300, 1e-12, g_matvec, g_matvec_adj,
                           g_project, &a, NULL, st, &cb, &a.fcomm);
  CHECK(code == 0 && st[0] < 0 && cb == 0 && same_x(&a, &ra) && ref_error(&a) < 1e-9,
        "%s: green: code %d, status (%d,%d)", name, code, st[0], st[1]);
  a.count = 0; a.fail_at = 3; a.fail_rank = last; a.fail_code = 17;
  code = komega_bicg_green(a.n, NL, NZ, a.z, a.b, a.x, 300, 1e-12, g_matvec, g_matvec_adj,
                           g_project, &a, NULL, st, &cb, &a.fcomm);
  CHECK(code == KOMEGA_SOLVER_CALLBACK_FAILED && st[0] == -2 && st[1] == 8 && cb == 17,
        "%s: green, error on one process: code %d, status (%d,%d), cb %d", name, code, st[0],
        st[1], cb);
  a.count = 0; a.fail_at = 0;
  code = komega_bicg_green(a.n, NL, NZ, a.z, a.b, a.x, 300, 1e-12, g_matvec, g_matvec_adj,
                           g_project, &a, NULL, st, &cb, &a.fcomm);
  CHECK(code == 0 && same_x(&a, &ra), "%s: green after the error", name);
  code = komega_bicg_green(a.n, NL, NZ, a.z, a.b, a.x, 300, 1e-12, g_matvec, g_matvec_adj,
                           NULL, &a, NULL, st, &cb, &a.fcomm);
  CHECK(code == KOMEGA_SOLVER_ERR_ARG, "%s: green without projection", name);

  /* E. invalid local dimension on the last process only */
  a.s = NULL;
  code = komega_bicg_solver_create(&a.s, a.rank == last ? -1 : a.n, NL, NZ, a.x, a.z, 300,
                                   1e-12, &a.fcomm);
  CHECK(code == KOMEGA_SOLVER_ERR_ARG && a.s == NULL, "%s: invalid ndim on one process: %d",
        name, code);
  code = komega_bicg_green(a.rank == last ? -1 : a.n, NL, NZ, a.z, a.b, a.x, 300, 1e-12,
                           g_matvec, g_matvec_adj, g_project, &a, NULL, st, &cb, &a.fcomm);
  CHECK(code == KOMEGA_SOLVER_ERR_ARG, "%s: green, invalid ndim on one process: %d", name, code);

  /* F. agreement on a code of the caller; create without communicator */
  CHECK(h_create(&a) == 0, "%s: create", name);
  CHECK(komega_bicg_solver_agree(a.s, a.rank == last ? -6 : 0) == 6, "%s: agree", name);
  CHECK(komega_bicg_solver_agree(a.s, 0) == 0, "%s: agree (no error)", name);
  komega_bicg_solver_destroy(&a.s);
  code = komega_bicg_solver_create(&a.s, a.n, NL, NZ, a.x, a.z, 300, 1e-12, NULL);
  CHECK(code == KOMEGA_SOLVER_ERR_ARG && a.s == NULL, "%s: create without communicator", name);

  /* G. Calls which the last process alone must refuse, or which fail on it
   *    alone: every process obtains the error, and none waits for another
   *    (the test runs under "timeout"). */
  {
    komega_bicg_solver *extra;
    double complex alpha[8], beta[8], zs, rl[NL * 8], v12s[NLOC_MAX], v14s[NLOC_MAX];
    int n1 = 2, itermax = 300, nl = NL, nz = NZ, j;
    double threshold = 1e-12;
    double complex alpha_good;

    /* a missing product */
    code = komega_bicg_green(a.n, NL, NZ, a.z, a.b, a.x, 300, 1e-12,
                             a.rank == last ? NULL : g_matvec, g_matvec_adj, g_project, &a, NULL,
                             st, &cb, &a.fcomm);
    CHECK(code == KOMEGA_SOLVER_ERR_ARG && st[0] == -1 && st[1] == KOMEGA_SOLVER_ERR_ARG,
          "%s: green, matvec NULL on one process: %d", name, code);
    /* no projection on one process */
    code = komega_bicg_green(a.n, NL, NZ, a.z, a.b, a.x, 300, 1e-12, g_matvec, g_matvec_adj,
                             a.rank == last ? NULL : g_project, &a, NULL, st, &cb, &a.fcomm);
    CHECK(code == KOMEGA_SOLVER_ERR_ARG, "%s: green, project NULL on one process: %d", name, code);
    /* a product returning the smallest integer on one process */
    a.count = 0; a.fail_at = 2; a.fail_rank = last; a.fail_code = INT_MIN;
    code = komega_bicg_green(a.n, NL, NZ, a.z, a.b, a.x, 300, 1e-12, g_matvec, g_matvec_adj,
                             g_project, &a, NULL, st, &cb, &a.fcomm);
    CHECK(code == KOMEGA_SOLVER_CALLBACK_FAILED && cb == INT_MAX,
          "%s: green, INT_MIN on one process: code %d, cb %d", name, code, cb);
    a.fail_at = 0;

    /* arguments which must be the same on all the processes, and differ on
     * the last one: refused everywhere (nothing to compare on one process) */
    if (a.size > 1) {
      double complex zz[NZ];
      memcpy(zz, a.z, sizeof(zz));
      extra = NULL;
      code = komega_bicg_solver_create(&extra, a.n, NL, NZ, a.x, a.z, a.rank == last ? 299 : 300,
                                       1e-12, &a.fcomm);
      CHECK(code == KOMEGA_SOLVER_ERR_ARG && extra == NULL, "%s: itermax differs: %d", name, code);
      code = komega_bicg_solver_create(&extra, a.n, NL, NZ, a.x, a.z, 300,
                                       a.rank == last ? 1e-11 : 1e-12, &a.fcomm);
      CHECK(code == KOMEGA_SOLVER_ERR_ARG && extra == NULL, "%s: threshold differs: %d", name, code);
      if (a.rank == last) zz[1] += 1e-9;
      code = komega_bicg_solver_create(&extra, a.n, NL, NZ, a.x, zz, 300, 1e-12, &a.fcomm);
      CHECK(code == KOMEGA_SOLVER_ERR_ARG && extra == NULL, "%s: a shift differs: %d", name, code);
      /* a change which keeps the sum and the index-weighted sum of the shifts */
      memcpy(zz, a.z, sizeof(zz));
      if (a.rank == last) { zz[0] += 0.25; zz[1] -= 0.5; zz[2] += 0.25; }
      code = komega_bicg_solver_create(&extra, a.n, NL, NZ, a.x, zz, 300, 1e-12, &a.fcomm);
      CHECK(code == KOMEGA_SOLVER_ERR_ARG && extra == NULL, "%s: three shifts differ: %d", name,
            code);
      memcpy(zz, a.z, sizeof(zz));
      if (a.rank == last) { zz[1] = a.z[0]; zz[0] = a.z[1]; }
      code = komega_bicg_green(a.n, NL, NZ, zz, a.b, a.x, 300, 1e-12, g_matvec, g_matvec_adj,
                               g_project, &a, NULL, st, &cb, &a.fcomm);
      CHECK(code == KOMEGA_SOLVER_ERR_ARG && st[1] == KOMEGA_SOLVER_ERR_ARG,
            "%s: green, shifts in another order on one process: %d", name, code);
      code = komega_bicg_solver_create(&extra, a.n, a.rank == last ? NL - 1 : NL, NZ, a.x, a.z,
                                       300, 1e-12, &a.fcomm);
      CHECK(code == KOMEGA_SOLVER_ERR_ARG && extra == NULL, "%s: nl differs: %d", name, code);
    }
    /* a shift which is not a number on one process */
    {
      double complex zz[NZ];
      memcpy(zz, a.z, sizeof(zz));
      if (a.rank == last) zz[NZ - 1] = NAN;
      extra = NULL;
      code = komega_bicg_solver_create(&extra, a.n, NL, NZ, a.x, zz, 300, 1e-12, &a.fcomm);
      CHECK(code == KOMEGA_SOLVER_ERR_ARG && extra == NULL, "%s: NaN shift on one process: %d",
            name, code);
    }

    /* create on a handle which is in use on one process */
    CHECK(h_create(&a) == 0, "%s: create", name);
    extra = a.rank == last ? a.s : NULL;
    code = komega_bicg_solver_create(&extra, a.n, NL, NZ, a.x, a.z, 300, 1e-12, &a.fcomm);
    CHECK(code == KOMEGA_SOLVER_ERR_ARG && extra == (a.rank == last ? a.s : NULL),
          "%s: create on a handle in use on one process: %d", name, code);

    /* restart data damaged on one process: two iterations (the smallest
     * problem of this test converges in five), their data, NaN in alpha on
     * the last process. komega_bicg_restart compares nothing: all the
     * processes must stop with code 5 and the same status. */
    for (j = 0; j < n1; j++) h_step(&a);
    CHECK(a.status[0] == n1, "%s: two iterations (%d)", name, a.status[0]);
    CHECK(komega_bicg_solver_getcoef(a.s, alpha, beta, &zs, rl) == 0 &&
          komega_bicg_solver_getvec(a.s, v12s, v14s) == 0, "%s: restart data", name);
    komega_bicg_solver_destroy(&a.s);
    alpha_good = alpha[1];
    if (a.rank == last) alpha[1] = NAN;

    /* An object: the scalars of the restart data are compared between the
     * processes, so that the restart is refused (with one process there is
     * nothing to compare: the replay finds the NaN, code 5) */
    b = a; b.s = NULL;
    memcpy(b.v12, v12s, sizeof(v12s)); memcpy(b.v14, v14s, sizeof(v14s));
    code = komega_bicg_solver_restart(&b.s, b.n, NL, NZ, b.x, b.z, 300, 1e-12, b.status, n1, b.v2,
                                      b.v12, b.v4, b.v14, alpha, beta, &zs, rl, &b.fcomm);
    if (a.size > 1) {
      CHECK(code == KOMEGA_SOLVER_ERR_ARG && b.s == NULL && b.status[0] == -1 &&
            b.status[1] == KOMEGA_SOLVER_ERR_ARG,
            "%s: restart of an object, NaN in alpha on one process: %d (%d,%d)", name, code,
            b.status[0], b.status[1]);
    } else {
      CHECK(code == 0 && b.s != NULL && b.status[0] < 0 && b.status[1] == 5,
            "%s: restart of an object, NaN in alpha: %d (%d,%d)", name, code, b.status[0],
            b.status[1]);
      CHECK(komega_bicg_solver_getstate(b.s, &iter, st) == KOMEGA_SOLVER_FAILED,
            "%s: FAILED after the restart", name);
    }
    CHECK(same_status(&b), "%s: the status of the refused restart differs between the processes",
          name);
    komega_bicg_solver_destroy(&b.s);

    b = a; b.s = NULL;
    memcpy(b.v12, v12s, sizeof(v12s)); memcpy(b.v14, v14s, sizeof(v14s));
    komega_bicg_restart(&b.n, &nl, &nz, b.x, b.z, &itermax, &threshold, b.status, &n1, b.v2,
                        b.v12, b.v4, b.v14, alpha, beta, &zs, rl, &b.fcomm);
    CHECK(b.status[0] < 0 && b.status[1] == 5,
          "%s: komega_bicg_restart, NaN in alpha on one process: (%d,%d)", name, b.status[0],
          b.status[1]);
    CHECK(same_status(&b), "%s: the status of komega_bicg_restart differs between the processes",
          name);
    komega_bicg_finalize();

    /* restart scalars which differ (finite) on one process: refused */
    if (a.size > 1) {
      alpha[1] = alpha_good * (a.rank == last ? 1.0 + 1e-9 : 1.0);
      b = a; b.s = NULL;
      memcpy(b.v12, v12s, sizeof(v12s)); memcpy(b.v14, v14s, sizeof(v14s));
      b.x[0] = 7.25 - 1.5 * I;
      code = komega_bicg_solver_restart(&b.s, b.n, NL, NZ, b.x, b.z, 300, 1e-12, b.status, n1,
                                        b.v2, b.v12, b.v4, b.v14, alpha, beta, &zs, rl, &b.fcomm);
      CHECK(code == KOMEGA_SOLVER_ERR_ARG && b.s == NULL && b.status[0] == -1 &&
            b.status[1] == KOMEGA_SOLVER_ERR_ARG, "%s: restart, alpha differs: %d (%d,%d)", name,
            code, b.status[0], b.status[1]);
      CHECK(creal(b.x[0]) == 7.25 && cimag(b.x[0]) == -1.5,
            "%s: a refused restart does not touch x", name);
      /* itermax below iter_old (n1 = 2) is regarded as iter_old, but must be the same */
      alpha[1] = alpha_good;
      code = komega_bicg_solver_restart(&b.s, b.n, NL, NZ, b.x, b.z, a.rank == last ? 1 : 2, 1e-12,
                                        b.status, n1, b.v2, b.v12, b.v4, b.v14, alpha, beta, &zs,
                                        rl, &b.fcomm);
      CHECK(code == KOMEGA_SOLVER_ERR_ARG && b.s == NULL && creal(b.x[0]) == 7.25,
            "%s: restart, itermax differs below iter_old: %d", name, code);
      alpha[1] = alpha_good * (a.rank == last ? 1.0 + 1e-9 : 1.0);
      code = komega_bicg_solver_restart(&b.s, b.n, NL, NZ, b.x, b.z, 300, 1e-12, b.status,
                                        a.rank == last ? n1 - 1 : n1, b.v2, b.v12, b.v4, b.v14,
                                        alpha, beta, &zs, rl, &b.fcomm);
      CHECK(code == KOMEGA_SOLVER_ERR_ARG && b.s == NULL, "%s: restart, iter_old differs: %d",
            name, code);
      alpha[1] = alpha_good;
      if (a.rank == last) beta[0] += 1e-9;
      code = komega_bicg_solver_restart(&b.s, b.n, NL, NZ, b.x, b.z, 300, 1e-12, b.status, n1,
                                        b.v2, b.v12, b.v4, b.v14, alpha, beta, &zs, rl, &b.fcomm);
      CHECK(code == KOMEGA_SOLVER_ERR_ARG && b.s == NULL, "%s: restart, beta differs: %d", name,
            code);
      if (a.rank == last) beta[0] -= 1e-9;
    }

    /* the undamaged data restart an object, and the solve ends as the reference */
    alpha[1] = alpha_good;
    b = a; b.s = NULL;
    memcpy(b.v12, v12s, sizeof(v12s)); memcpy(b.v14, v14s, sizeof(v14s));
    code = komega_bicg_solver_restart(&b.s, b.n, NL, NZ, b.x, b.z, 300, 1e-12, b.status, n1, b.v2,
                                      b.v12, b.v4, b.v14, alpha, beta, &zs, rl, &b.fcomm);
    CHECK(code == 0 && b.status[0] == n1, "%s: restart of an object: %d (%d,%d)", name, code,
          b.status[0], b.status[1]);
    while (b.status[0] >= 0) h_step(&b);
    CHECK(b.status[1] == 0 && same_x(&b, &ra) && ref_error(&b) < 1e-9,
          "%s: restarted object (status %d, %g)", name, b.status[1], ref_error(&b));
    komega_bicg_solver_destroy(&b.s);
  }
}

int main(int argc, char **argv) {
  int size, fail_all = 0, ncheck_all = 0;
  MPI_Comm half, self_dup;

  MPI_Init(&argc, &argv);
  MPI_Comm_rank(MPI_COMM_WORLD, &world_rank);
  MPI_Comm_size(MPI_COMM_WORLD, &size);

  run(MPI_COMM_WORLD, "world");

  /* B. two halves, each with its own problems and objects at the same time */
  MPI_Comm_split(MPI_COMM_WORLD, world_rank % 2, world_rank, &half);
  run(half, "half");
  MPI_Comm_free(&half);

  /* a solve local to each process */
  MPI_Comm_dup(MPI_COMM_SELF, &self_dup);
  run(self_dup, "self");
  MPI_Comm_free(&self_dup);

  MPI_Allreduce(&nfail, &fail_all, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
  MPI_Allreduce(&ncheck, &ncheck_all, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
  if (world_rank == 0) {
    if (fail_all > 0)
      printf("test_solver_object_mpi: %d of %d checks FAILED\n", fail_all, ncheck_all);
    else
      printf("test_solver_object_mpi: all %d checks passed on %d processes\n", ncheck_all, size);
  }
  MPI_Finalize();
  return fail_all > 0 ? 1 : 0;
}
