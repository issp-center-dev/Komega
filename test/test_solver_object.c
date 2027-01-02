/*
 * Tests of the solver objects of the shifted BiCG method
 * (komega_bicg_solver_*) and of komega_bicg_green:
 *
 *  1. Two different problems (complex, non-Hermitian) solved in turn, one
 *     iteration each, through two handles, while a third solve is in
 *     progress in komega_bicg_init / _update: every result is bit-identical
 *     to the same problem solved alone with komega_bicg_init / _update, and
 *     agrees with a direct solution.
 *  2. NaN given to one object: it stops with the code 5, the other one is
 *     not affected, and the failed object is destroyed and created again.
 *  3. Life cycle: invalid arguments, calls which are not allowed in a
 *     state, destroy in every state and twice; nothing ends the program.
 *  4. Restart: data taken from a handle restart another handle and
 *     komega_bicg_restart with bit-identical results, and data taken from
 *     komega_bicg_getcoef restart a handle.
 *  5. Diagnostics (getdiag) belong to the object.
 *  6. komega_bicg_green: bit-identical to the loop over a handle; an error
 *     returned by a product; a solve inside a product; projection function.
 *  7. Create and destroy many times (run under valgrind for leaks).
 *
 * Build as an MPI program (single process) with -DKOMEGA_TEST_MPI when the
 * library was built with -D__MPI. If that is not possible (no MPI C
 * compiler), build with -DKOMEGA_LIB_MPI: MPI is then not initialized and
 * the solves are local.
 */
#ifdef KOMEGA_TEST_MPI
#include <mpi.h>
#endif
#include <complex.h>
#include <limits.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "komega.h"

#define NMAX 40
#define NZMAX 6

static int *comm_ptr = NULL;
static int nfail = 0, ncheck = 0;

#define CHECK(cond, ...) \
  do { \
    ncheck++; \
    if (!(cond)) { \
      nfail++; \
      printf("FAILED (line %d): ", __LINE__); \
      printf(__VA_ARGS__); \
      printf("\n"); \
    } \
  } while (0)

/* Deterministic pseudo-random numbers in [-0.5, 0.5) */
static unsigned long long rng_state = 88172645463325252ULL;
static double rnd(void) {
  rng_state ^= rng_state << 13;
  rng_state ^= rng_state >> 7;
  rng_state ^= rng_state << 17;
  return (double)(rng_state >> 11) / 9007199254740992.0 - 0.5;
}

typedef struct {
  int n, nl, nz, itermax;
  double threshold;
  double complex h[NMAX * NMAX]; /* h[i + n * j] */
  double complex b[NMAX], z[NZMAX];
  /* work */
  double complex v2[NMAX], v12[NMAX], v4[NMAX], v14[NMAX], r_l[NMAX];
  double complex x[NMAX * NZMAX];
  int status[3];
  komega_bicg_solver *s;
  int nmatvec;
} prob;

static void prob_make(prob *p, int n, int nl, int nz, int itermax) {
  int i, j;
  memset(p, 0, sizeof(*p));
  p->n = n; p->nl = nl; p->nz = nz; p->itermax = itermax;
  p->threshold = 1e-12;
  for (j = 0; j < n; j++)
    for (i = 0; i < n; i++)
      p->h[i + n * j] = (i == j ? 2.0 * rnd() : 0.0) + 0.3 * (rnd() + I * rnd());
  for (i = 0; i < n; i++) p->b[i] = rnd() + I * rnd();
  for (i = 0; i < nz; i++) p->z[i] = -1.0 + 2.0 * i / (nz > 1 ? nz - 1 : 1) + 0.8 * I;
}

static void matvec(const prob *p, const double complex *v, double complex *hv, int adj) {
  int i, j, n = p->n;
  for (i = 0; i < n; i++) {
    double complex acc = 0;
    for (j = 0; j < n; j++)
      acc += (adj ? conj(p->h[j + n * i]) : p->h[i + n * j]) * v[j];
    hv[i] = acc;
  }
}

static void prob_start(prob *p) {
  memcpy(p->v2, p->b, sizeof(p->b));
  memcpy(p->v4, p->b, sizeof(p->b));
  memset(p->v12, 0, sizeof(p->v12));
  memset(p->v14, 0, sizeof(p->v14));
  p->status[0] = p->status[1] = p->status[2] = 0;
}

static void prob_products(prob *p) {
  memcpy(p->r_l, p->v2, (size_t)p->nl * sizeof(double complex));
  matvec(p, p->v2, p->v12, 0);
  matvec(p, p->v4, p->v14, 1);
  p->nmatvec++;
}

/* The problem solved alone with the routines of 3.0.0 */
static void solve_old(prob *p) {
  prob_start(p);
  komega_bicg_init(&p->n, &p->nl, &p->nz, p->x, p->z, &p->itermax, &p->threshold, comm_ptr);
  while (p->status[0] >= 0) {
    prob_products(p);
    komega_bicg_update(p->v12, p->v2, p->v14, p->v4, p->x, p->r_l, p->status);
  }
  komega_bicg_finalize();
}

static int h_create(prob *p) {
  prob_start(p);
  return komega_bicg_solver_create(&p->s, p->n, p->nl, p->nz, p->x, p->z, p->itermax,
                                   p->threshold, comm_ptr);
}

static void h_step(prob *p) {
  prob_products(p);
  komega_bicg_solver_step(p->s, p->v12, p->v2, p->v14, p->v4, p->x, p->r_l, p->status);
}

/* Largest |x - x_direct| over the projected components, by Gaussian
 * elimination with partial pivoting of (z - H) x = b */
static double direct_error(const prob *p) {
  static double complex a[NMAX * NMAX], y[NMAX];
  int n = p->n, iz, i, j, k, piv;
  double err = 0.0;
  for (iz = 0; iz < p->nz; iz++) {
    for (j = 0; j < n; j++)
      for (i = 0; i < n; i++) a[i + n * j] = (i == j ? p->z[iz] : 0.0) - p->h[i + n * j];
    for (i = 0; i < n; i++) y[i] = p->b[i];
    for (k = 0; k < n; k++) {
      piv = k;
      for (i = k + 1; i < n; i++)
        if (cabs(a[i + n * k]) > cabs(a[piv + n * k])) piv = i;
      if (piv != k) {
        double complex t;
        for (j = 0; j < n; j++) { t = a[k + n * j]; a[k + n * j] = a[piv + n * j]; a[piv + n * j] = t; }
        t = y[k]; y[k] = y[piv]; y[piv] = t;
      }
      for (i = k + 1; i < n; i++) {
        double complex f = a[i + n * k] / a[k + n * k];
        for (j = k; j < n; j++) a[i + n * j] -= f * a[k + n * j];
        y[i] -= f * y[k];
      }
    }
    for (k = n - 1; k >= 0; k--) {
      for (j = k + 1; j < n; j++) y[k] -= a[k + n * j] * y[j];
      y[k] /= a[k + n * k];
    }
    for (i = 0; i < p->nl; i++) {
      double d = cabs(p->x[i + p->nl * iz] - y[i]);
      if (!(d <= err)) err = d;
    }
  }
  return err;
}

static int same_x(const prob *a, const prob *b) {
  return memcmp(a->x, b->x, (size_t)(a->nl * a->nz) * sizeof(double complex)) == 0;
}

/* ---- 1. interleaved solves ------------------------------------------- */
static void test_interleaved(void) {
  static prob a, b, c, ra, rb, rc;
  int more;

  prob_make(&a, 24, 24, 5, 200);
  prob_make(&b, 31, 3, 4, 200);
  prob_make(&c, 17, 17, 3, 200);
  ra = a; rb = b; rc = c;
  solve_old(&ra); solve_old(&rb); solve_old(&rc);
  CHECK(ra.status[1] == 0 && rb.status[1] == 0 && rc.status[1] == 0,
        "reference solves did not converge (%d %d %d)", ra.status[1], rb.status[1], rc.status[1]);
  CHECK(direct_error(&ra) < 1e-9 && direct_error(&rb) < 1e-9 && direct_error(&rc) < 1e-9,
        "reference solves differ from the direct solution (%g %g %g)",
        direct_error(&ra), direct_error(&rb), direct_error(&rc));

  /* a and b through handles, c through komega_bicg_init, one iteration each */
  CHECK(h_create(&a) == 0 && a.s != NULL, "create a");
  CHECK(h_create(&b) == 0 && b.s != NULL, "create b");
  prob_start(&c);
  komega_bicg_init(&c.n, &c.nl, &c.nz, c.x, c.z, &c.itermax, &c.threshold, comm_ptr);
  do {
    more = 0;
    if (a.status[0] >= 0) { h_step(&a); more = 1; }
    if (c.status[0] >= 0) {
      prob_products(&c);
      komega_bicg_update(c.v12, c.v2, c.v14, c.v4, c.x, c.r_l, c.status);
      more = 1;
    }
    if (b.status[0] >= 0) { h_step(&b); more = 1; }
  } while (more);
  komega_bicg_finalize();

  CHECK(a.status[0] == ra.status[0] && a.status[1] == 0 && a.status[2] == ra.status[2],
        "interleaved a: status (%d,%d,%d), alone (%d,%d,%d)", a.status[0], a.status[1],
        a.status[2], ra.status[0], ra.status[1], ra.status[2]);
  CHECK(b.status[0] == rb.status[0] && b.status[1] == 0 && b.status[2] == rb.status[2],
        "interleaved b: status differs");
  CHECK(c.status[0] == rc.status[0] && c.status[1] == 0, "interleaved c: status differs");
  CHECK(same_x(&a, &ra), "interleaved a is not bit-identical to the solve alone");
  CHECK(same_x(&b, &rb), "interleaved b is not bit-identical to the solve alone");
  CHECK(same_x(&c, &rc), "komega_bicg_update between handles is not bit-identical");
  CHECK(direct_error(&a) < 1e-9 && direct_error(&b) < 1e-9, "interleaved: direct solution");

  {
    double res[NZMAX], res_old[NZMAX];
    int iter = -1, st[3] = {9, 9, 9}, i, ok = 1;
    CHECK(komega_bicg_solver_getstate(a.s, &iter, st) == KOMEGA_SOLVER_STOPPED,
          "state after convergence");
    CHECK(iter == -a.status[0] && st[0] == a.status[0] && st[1] == 0, "getstate: iter, status");
    CHECK(komega_bicg_solver_getresidual(a.s, res) == 0, "getresidual");
    /* the same numbers as komega_bicg_getresidual of the solve alone */
    prob_start(&ra);
    komega_bicg_init(&ra.n, &ra.nl, &ra.nz, ra.x, ra.z, &ra.itermax, &ra.threshold, comm_ptr);
    while (ra.status[0] >= 0) {
      prob_products(&ra);
      komega_bicg_update(ra.v12, ra.v2, ra.v14, ra.v4, ra.x, ra.r_l, ra.status);
    }
    komega_bicg_getresidual(res_old);
    komega_bicg_finalize();
    for (i = 0; i < a.nz; i++) if (res[i] != res_old[i] || !(res[i] < 1e-9)) ok = 0;
    CHECK(ok, "residual norms of the handle differ from komega_bicg_getresidual");
  }
  komega_bicg_solver_destroy(&a.s);
  komega_bicg_solver_destroy(&b.s);
  CHECK(a.s == NULL && b.s == NULL, "destroy sets the handle to NULL");
}

/* ---- 2. failure of one object ---------------------------------------- */
static void test_failure(void) {
  static prob a, b, ra, rb, keep;
  int st[3], iter, k, stage, diter, seed;
  double complex values[14];

  prob_make(&a, 20, 20, 3, 200);
  prob_make(&b, 22, 4, 3, 200);
  ra = a; rb = b;
  solve_old(&ra); solve_old(&rb);

  CHECK(h_create(&a) == 0 && h_create(&b) == 0, "create");
  for (k = 0; k < 3; k++) { h_step(&a); h_step(&b); }
  CHECK(komega_bicg_solver_getstate(a.s, &iter, st) == KOMEGA_SOLVER_RUNNING && iter == 3,
        "state RUNNING after three iterations");
  keep = a;
  /* NaN in the product of a */
  prob_products(&a);
  a.v12[5] = NAN;
  komega_bicg_solver_step(a.s, a.v12, a.v2, a.v14, a.v4, a.x, a.r_l, a.status);
  CHECK(a.status[0] < 0 && a.status[1] == 5, "NaN: status (%d,%d)", a.status[0], a.status[1]);
  CHECK(komega_bicg_solver_getstate(a.s, &iter, st) == KOMEGA_SOLVER_FAILED && st[1] == 5,
        "state FAILED");
  CHECK(memcmp(a.x, keep.x, sizeof(a.x)) == 0, "x changed by the iteration which failed");
  /* the diagnostics of a tell the failure, those of b do not */
  CHECK(komega_bicg_solver_getdiag(a.s, &stage, &diter, &seed, values) == 0 && stage != 15 &&
        diter == 4, "getdiag of the failed object (stage %d, iter %d)", stage, diter);
  CHECK(komega_bicg_solver_getdiag(b.s, &stage, &diter, &seed, values) == 0 && stage == 15 &&
        diter == 3, "getdiag of the other object (stage %d, iter %d)", stage, diter);
  /* a further step returns the same status and changes nothing */
  {
    int st2[3] = {0, 0, 0};
    keep = a;
    komega_bicg_solver_step(a.s, a.v12, a.v2, a.v14, a.v4, a.x, a.r_l, st2);
    CHECK(st2[0] == a.status[0] && st2[1] == 5 && st2[2] == a.status[2],
          "step after a failure returns the same status");
    CHECK(memcmp(a.x, keep.x, sizeof(a.x)) == 0 && memcmp(a.v2, keep.v2, sizeof(a.v2)) == 0,
          "step after a failure changed something");
  }
  /* b goes on and is not affected */
  while (b.status[0] >= 0) h_step(&b);
  CHECK(b.status[1] == 0 && same_x(&b, &rb), "the other object was affected by the failure");
  /* a: destroy, create again, solve */
  komega_bicg_solver_destroy(&a.s);
  CHECK(h_create(&a) == 0, "create after a failure");
  while (a.status[0] >= 0) h_step(&a);
  CHECK(a.status[1] == 0 && same_x(&a, &ra), "solve after a failure differs");
  komega_bicg_solver_destroy(&a.s);
  komega_bicg_solver_destroy(&b.s);

  /* The routines of 3.0.0 after a handle failed, and a handle after they
   * failed: no state is shared */
  prob_start(&a);
  komega_bicg_init(&a.n, &a.nl, &a.nz, a.x, a.z, &a.itermax, &a.threshold, comm_ptr);
  prob_products(&a);
  a.v12[0] = NAN;
  komega_bicg_update(a.v12, a.v2, a.v14, a.v4, a.x, a.r_l, a.status);
  CHECK(a.status[1] == 5, "komega_bicg_update with NaN");
  CHECK(h_create(&b) == 0, "create while a failed solve of komega_bicg_init is not finalized");
  while (b.status[0] >= 0) h_step(&b);
  CHECK(b.status[1] == 0 && same_x(&b, &rb), "handle after a failure of komega_bicg_update");
  komega_bicg_solver_destroy(&b.s);
  komega_bicg_finalize();
}

/* ---- 3. life cycle ---------------------------------------------------- */
static void test_lifecycle(void) {
  static prob a;
  komega_bicg_solver *s = NULL, *old;
  int st[3] = {7, 7, 7}, iter = 7, k, info;
  double complex zs, coef[8];
  double res[NZMAX];
  double complex xsave[4];

  prob_make(&a, 10, 2, 2, 50);
  prob_start(&a);

  /* NULL handle */
  komega_bicg_solver_step(NULL, a.v12, a.v2, a.v14, a.v4, a.x, a.r_l, st);
  CHECK(st[0] == -1 && st[1] == KOMEGA_SOLVER_ERR_ARG && st[2] == 0, "step(NULL)");
  CHECK(komega_bicg_solver_getstate(NULL, &iter, st) == KOMEGA_SOLVER_NONE && iter == 0,
        "getstate(NULL)");
  CHECK(komega_bicg_solver_getresidual(NULL, res) == KOMEGA_SOLVER_ERR_ARG, "getresidual(NULL)");
  CHECK(komega_bicg_solver_getvec(NULL, a.v12, a.v14) == KOMEGA_SOLVER_ERR_ARG, "getvec(NULL)");
  CHECK(komega_bicg_solver_getcoef(NULL, coef, coef, &zs, coef) == KOMEGA_SOLVER_ERR_ARG,
        "getcoef(NULL)");
  CHECK(komega_bicg_solver_getdiag(NULL, &k, &k, &k, coef) == KOMEGA_SOLVER_ERR_ARG,
        "getdiag(NULL)");
  CHECK(komega_bicg_solver_agree(NULL, -3) == 3, "agree(NULL)");
  CHECK(komega_bicg_solver_agree(NULL, INT_MIN) == INT_MAX, "agree(NULL, INT_MIN)");
  komega_bicg_solver_destroy(&s);
  komega_bicg_solver_destroy(&s);
  CHECK(s == NULL, "destroy(NULL) twice");

  /* invalid arguments: nothing is created, x is not touched */
  for (k = 0; k < 4; k++) a.x[k] = xsave[k] = 3.0 + k;
  info = komega_bicg_solver_create(&s, -1, 2, 2, a.x, a.z, 50, 1e-10, comm_ptr);
  CHECK(info == KOMEGA_SOLVER_ERR_ARG && s == NULL, "ndim < 0");
  info = komega_bicg_solver_create(&s, (int64_t)INT_MAX + 1, 2, 2, a.x, a.z, 50, 1e-10, comm_ptr);
  CHECK(info == KOMEGA_SOLVER_ERR_ARG && s == NULL, "ndim > INT_MAX");
  info = komega_bicg_solver_create(&s, 10, -1, 2, a.x, a.z, 50, 1e-10, comm_ptr);
  CHECK(info == KOMEGA_SOLVER_ERR_ARG && s == NULL, "nl < 0");
  info = komega_bicg_solver_create(&s, 10, 2, 0, a.x, a.z, 50, 1e-10, comm_ptr);
  CHECK(info == KOMEGA_SOLVER_ERR_ARG && s == NULL, "nz < 1");
  info = komega_bicg_solver_create(&s, 10, 2, 2, a.x, a.z, -1, 1e-10, comm_ptr);
  CHECK(info == KOMEGA_SOLVER_ERR_ARG && s == NULL, "itermax < 0");
  {
    double complex zbad[2];
    zbad[0] = a.z[0]; zbad[1] = NAN;
    info = komega_bicg_solver_create(&s, 10, 2, 2, a.x, zbad, 50, 1e-10, comm_ptr);
    CHECK(info == KOMEGA_SOLVER_ERR_ARG && s == NULL, "a shift which is not a number");
    info = komega_bicg_solver_create(&s, 10, 2, 2, a.x, a.z, 50, NAN, comm_ptr);
    CHECK(info == KOMEGA_SOLVER_ERR_ARG && s == NULL, "threshold which is not a number");
  }
  CHECK(memcmp(a.x, xsave, sizeof(xsave)) == 0, "x touched by a create which failed");
#ifdef KOMEGA_TEST_MPI
  /* MPI library, MPI initialized: a communicator is required */
  info = komega_bicg_solver_create(&s, 10, 2, 2, a.x, a.z, 50, 1e-10, NULL);
  CHECK(info == KOMEGA_SOLVER_ERR_ARG && s == NULL, "MPI library without communicator");
#elif !defined(KOMEGA_LIB_MPI)
  /* serial library: a communicator is refused (not run against an MPI
   * library for which no MPI C compiler was found: see run_tests.sh) */
  {
    int fake = 0;
    info = komega_bicg_solver_create(&s, 10, 2, 2, a.x, a.z, 50, 1e-10, &fake);
    CHECK(info == KOMEGA_SOLVER_ERR_ARG && s == NULL, "serial library with communicator");
  }
#endif
  info = komega_bicg_solver_restart(&s, 10, 2, 2, a.x, a.z, 50, 1e-10, st, -1, a.v2, a.v12,
                                    a.v4, a.v14, coef, coef, &zs, coef, comm_ptr);
  CHECK(info == KOMEGA_SOLVER_ERR_ARG && s == NULL && st[0] == -1 && st[1] == -1,
        "restart with iter_old < 0");
  /* nl * iter_old above INT_MAX, with itermax = 0 (nothing is read or allocated) */
  info = komega_bicg_solver_restart(&s, 10, 1 << 30, 1, a.x, a.z, 0, 1e-10, st, 2, a.v2, a.v12,
                                    a.v4, a.v14, coef, coef, &zs, coef, comm_ptr);
  CHECK(info == KOMEGA_SOLVER_ERR_ARG && s == NULL && st[0] == -1 && st[1] == -1,
        "restart with nl * iter_old above INT_MAX: %d", info);
  /* no iteration to replay: a stop would be status[0] = -0 */
  info = komega_bicg_solver_restart(&s, 10, 2, 2, a.x, a.z, 50, 1e-10, st, 0, a.v2, a.v12,
                                    a.v4, a.v14, coef, coef, &zs, coef, comm_ptr);
  CHECK(info == KOMEGA_SOLVER_ERR_ARG && s == NULL && st[0] == -1 && st[1] == -1,
        "restart with iter_old = 0");

  /* create on a handle in use: refused, the object is left as it is */
  CHECK(komega_bicg_solver_create(&s, 10, 2, 2, a.x, a.z, 50, 1e-10, comm_ptr) == 0 && s != NULL,
        "create");
  CHECK(komega_bicg_solver_getstate(s, &iter, st) == KOMEGA_SOLVER_READY && iter == 0,
        "state READY");
  old = s;
  for (k = 0; k < 4; k++) a.x[k] = xsave[k];
  info = komega_bicg_solver_create(&s, 10, 2, 2, a.x, a.z, 50, 1e-10, comm_ptr);
  CHECK(info == KOMEGA_SOLVER_ERR_ARG && s == old, "create on a handle in use");
  info = komega_bicg_solver_restart(&s, 10, 2, 2, a.x, a.z, 50, 1e-10, st, 0, a.v2, a.v12,
                                    a.v4, a.v14, coef, coef, &zs, coef, comm_ptr);
  CHECK(info == KOMEGA_SOLVER_ERR_ARG && s == old, "restart on a handle in use");
  CHECK(memcmp(a.x, xsave, sizeof(xsave)) == 0, "x touched by a refused create");
  CHECK(komega_bicg_solver_getstate(s, &iter, st) == KOMEGA_SOLVER_READY, "still READY");
  /* residual before the first iteration: HUGE, as komega_bicg_getresidual */
  CHECK(komega_bicg_solver_getresidual(s, res) == 0 && res[0] > 1e300, "residual before a step");
  komega_bicg_solver_destroy(&s);
  komega_bicg_solver_destroy(&s);
  CHECK(s == NULL, "destroy twice");

  /* itermax = 0: no restart data */
  prob_start(&a);
  CHECK(komega_bicg_solver_create(&s, 10, 2, 2, a.x, a.z, 0, 1e-10, comm_ptr) == 0, "itermax 0");
  a.s = s;
  h_step(&a);
  CHECK(a.status[0] == 1, "step with itermax = 0");
  CHECK(komega_bicg_solver_getcoef(s, coef, coef, &zs, coef) == KOMEGA_SOLVER_ERR_ARG,
        "getcoef with itermax = 0");
  CHECK(komega_bicg_solver_getvec(s, a.v12, a.v14) == 0, "getvec");
  komega_bicg_solver_destroy(&s);

  /* a solve of another shifted solver (komega_cg_r) in progress: objects
   * do not use the state those solvers share */
  {
    static prob q, rq;
    double xr[2 * 2], zr[2] = {-3.0, -4.0}, thr = 1e-10;
    int n = 6, nl = 2, nz = 2, itermax = 20;
    prob_make(&q, 12, 12, 2, 100);
    rq = q;
    solve_old(&rq);
    komega_cg_r_init(&n, &nl, &nz, xr, zr, &itermax, &thr, comm_ptr);
    CHECK(h_create(&q) == 0, "create while komega_cg_r is in use");
    while (q.status[0] >= 0) h_step(&q);
    CHECK(q.status[1] == 0 && same_x(&q, &rq), "object while komega_cg_r is in use");
    komega_bicg_solver_destroy(&q.s);
    komega_cg_r_finalize();
  }

  /* itermax reached: STOPPED, step returns the same status */
  prob_make(&a, 30, 2, 2, 2);
  CHECK(h_create(&a) == 0, "create");
  while (a.status[0] >= 0) h_step(&a);
  CHECK(a.status[0] == -2 && a.status[1] == 1, "itermax reached (%d,%d)", a.status[0], a.status[1]);
  CHECK(komega_bicg_solver_getstate(a.s, &iter, st) == KOMEGA_SOLVER_STOPPED && iter == 2,
        "STOPPED after itermax");
  st[0] = st[1] = st[2] = 0;
  komega_bicg_solver_step(a.s, a.v12, a.v2, a.v14, a.v4, a.x, a.r_l, st);
  CHECK(st[0] == -2 && st[1] == 1, "step after a stop");
  CHECK(komega_bicg_solver_getstate(a.s, &iter, st) == KOMEGA_SOLVER_STOPPED && iter == 2,
        "iteration count after a refused step");
  komega_bicg_solver_destroy(&a.s);
}

/* ---- 4. restart -------------------------------------------------------- */
static void test_restart(void) {
  static prob a, r1, r2, r3, ref;
  double complex alpha[64], beta[64], zs, rl[64 * 6];
  int iter = 0, st[3], n1 = 6, info, k;

  prob_make(&a, 28, 6, 4, 6);
  ref = a; ref.itermax = 200;
  solve_old(&ref);
  CHECK(ref.status[1] == 0 && -ref.status[0] > n1 + 2, "reference for the restart");

  /* six iterations through a handle, then the restart data */
  CHECK(h_create(&a) == 0, "create");
  while (a.status[0] >= 0) h_step(&a);
  CHECK(a.status[0] == -n1 && a.status[1] == 1, "first part (%d,%d)", a.status[0], a.status[1]);
  CHECK(komega_bicg_solver_getstate(a.s, &iter, st) == KOMEGA_SOLVER_STOPPED && iter == n1,
        "iterations stored");
  CHECK(komega_bicg_solver_getcoef(a.s, alpha, beta, &zs, rl) == 0, "getcoef");
  CHECK(komega_bicg_solver_getvec(a.s, a.v12, a.v14) == 0, "getvec");
  komega_bicg_solver_destroy(&a.s);

  /* (a) handle -> handle */
  r1 = a; r1.itermax = 200; r1.s = NULL;
  info = komega_bicg_solver_restart(&r1.s, r1.n, r1.nl, r1.nz, r1.x, r1.z, r1.itermax,
                                    r1.threshold, r1.status, n1, r1.v2, r1.v12, r1.v4, r1.v14,
                                    alpha, beta, &zs, rl, comm_ptr);
  CHECK(info == 0 && r1.s != NULL && r1.status[0] == n1, "restart of a handle (%d, %d)", info,
        r1.status[0]);
  CHECK(komega_bicg_solver_getstate(r1.s, &iter, st) == KOMEGA_SOLVER_READY && iter == n1,
        "READY after restart");
  while (r1.status[0] >= 0) h_step(&r1);
  CHECK(r1.status[1] == 0 && direct_error(&r1) < 1e-9, "restarted handle: %g", direct_error(&r1));
  CHECK(r1.status[0] == ref.status[0], "restarted handle: iterations %d, uninterrupted %d",
        r1.status[0], ref.status[0]);
  komega_bicg_solver_destroy(&r1.s);

  /* (b) handle -> komega_bicg_restart: bit-identical to (a) */
  r2 = a; r2.itermax = 200; r2.s = NULL;
  komega_bicg_restart(&r2.n, &r2.nl, &r2.nz, r2.x, r2.z, &r2.itermax, &r2.threshold, r2.status,
                      &n1, r2.v2, r2.v12, r2.v4, r2.v14, alpha, beta, &zs, rl, comm_ptr);
  while (r2.status[0] >= 0) {
    prob_products(&r2);
    komega_bicg_update(r2.v12, r2.v2, r2.v14, r2.v4, r2.x, r2.r_l, r2.status);
  }
  komega_bicg_finalize();
  CHECK(r2.status[0] == r1.status[0] && same_x(&r1, &r2),
        "restart data of a handle in komega_bicg_restart: not bit-identical");

  /* (c) komega_bicg_getcoef -> handle: bit-identical to (a) */
  prob_make(&r3, 28, 6, 4, 6);
  memcpy(r3.h, a.h, sizeof(a.h)); memcpy(r3.b, a.b, sizeof(a.b));
  prob_start(&r3);
  komega_bicg_init(&r3.n, &r3.nl, &r3.nz, r3.x, r3.z, &r3.itermax, &r3.threshold, comm_ptr);
  while (r3.status[0] >= 0) {
    prob_products(&r3);
    komega_bicg_update(r3.v12, r3.v2, r3.v14, r3.v4, r3.x, r3.r_l, r3.status);
  }
  for (k = 0; k < 64; k++) alpha[k] = beta[k] = 0;
  komega_bicg_getcoef(alpha, beta, &zs, rl);
  komega_bicg_getvec(r3.v12, r3.v14);
  komega_bicg_finalize();
  r3.itermax = 200;
  info = komega_bicg_solver_restart(&r3.s, r3.n, r3.nl, r3.nz, r3.x, r3.z, r3.itermax,
                                    r3.threshold, r3.status, n1, r3.v2, r3.v12, r3.v4, r3.v14,
                                    alpha, beta, &zs, rl, comm_ptr);
  CHECK(info == 0, "restart of a handle from komega_bicg_getcoef");
  while (r3.status[0] >= 0) h_step(&r3);
  CHECK(r3.status[0] == r1.status[0] && same_x(&r1, &r3),
        "restart data of komega_bicg_getcoef in a handle: not bit-identical");
  komega_bicg_solver_destroy(&r3.s);

  /* restart data which make the replay fail (NaN): the object exists, FAILED */
  r1 = a; r1.s = NULL; r1.itermax = 200;
  alpha[2] = NAN;
  info = komega_bicg_solver_restart(&r1.s, r1.n, r1.nl, r1.nz, r1.x, r1.z, r1.itermax,
                                    r1.threshold, r1.status, n1, r1.v2, r1.v12, r1.v4, r1.v14,
                                    alpha, beta, &zs, rl, comm_ptr);
  CHECK(info == 0 && r1.s != NULL && r1.status[0] < 0 && r1.status[1] >= 2,
        "restart with NaN (%d; %d,%d)", info, r1.status[0], r1.status[1]);
  CHECK(komega_bicg_solver_getstate(r1.s, &iter, st) == KOMEGA_SOLVER_FAILED, "FAILED restart");
  komega_bicg_solver_destroy(&r1.s);
}

/* ---- 6. komega_bicg_green ---------------------------------------------- */
typedef struct {
  prob *p;
  int fail_at;   /* number of the product which returns an error (0: never) */
  int fail_code;
  int nested;    /* solve another problem inside the first product */
  int count;
  int nested_ok;
} gctx;

static int g_matvec(void *ctx, int64_t ndim, const double complex *v, double complex *hv);

static int g_matvec_adj(void *ctx, int64_t ndim, const double complex *v, double complex *hv) {
  gctx *g = (gctx *)ctx;
  if (ndim != g->p->n) return 77;
  matvec(g->p, v, hv, 1);
  return 0;
}

static int g_project(void *ctx, int64_t ndim, int nl, const double complex *v,
                     double complex *r_l) {
  gctx *g = (gctx *)ctx;
  int i;
  if (ndim != g->p->n || nl != g->p->nl) return 78;
  /* the last nl components, in reverse order */
  for (i = 0; i < nl; i++) r_l[i] = v[ndim - 1 - i];
  return 0;
}

static int g_matvec(void *ctx, int64_t ndim, const double complex *v, double complex *hv) {
  gctx *g = (gctx *)ctx;
  if (ndim != g->p->n) return 77;
  g->count++;
  if (g->nested && g->count == 2) {
    /* a whole solve, and one through komega_bicg_init, inside this product */
    static prob q, q2;
    gctx gq;
    int st[3];
    prob_make(&q, 12, 12, 2, 100);
    q2 = q;
    gq.p = &q; gq.fail_at = 0; gq.fail_code = 0; gq.nested = 0; gq.count = 0; gq.nested_ok = 0;
    g->nested_ok = komega_bicg_green(q.n, q.nl, q.nz, q.z, q.b, q.x, q.itermax, q.threshold,
                                     g_matvec, g_matvec_adj, NULL, &gq, NULL, st, NULL,
                                     NULL) == 0;
    solve_old(&q2);
    g->nested_ok = g->nested_ok && q2.status[1] == 0 && same_x(&q, &q2) &&
                   direct_error(&q) < 1e-9;
  }
  matvec(g->p, v, hv, 0);
  if (g->fail_at > 0 && g->count == g->fail_at) return g->fail_code;
  return 0;
}

#ifdef KOMEGA_TEST_MPI
static int g_project_first(void *ctx, int64_t ndim, int nl, const double complex *v,
                           double complex *r_l) {
  (void)ctx; (void)ndim;
  memcpy(r_l, v, (size_t)nl * sizeof(double complex));
  return 0;
}
#define PROJ_FIRST g_project_first
#else
#define PROJ_FIRST NULL
#endif

static void test_green(void) {
  static prob a, ra, c;
  gctx g;
  int st[3], cb = -1, code, i;
  double res[NZMAX];

  prob_make(&a, 26, 5, 4, 200);
  ra = a;
  solve_old(&ra);

  g.p = &a; g.fail_at = 0; g.fail_code = 0; g.nested = 0; g.count = 0; g.nested_ok = 0;
  code = komega_bicg_green(a.n, a.nl, a.nz, a.z, a.b, a.x, a.itermax, a.threshold, g_matvec,
                           g_matvec_adj, PROJ_FIRST, &g, res, st, &cb, comm_ptr);
  CHECK(code == 0 && st[1] == 0 && st[0] == ra.status[0] && cb == 0,
        "green: code %d, status (%d,%d)", code, st[0], st[1]);
  CHECK(same_x(&a, &ra), "green is not bit-identical to komega_bicg_update");
  CHECK(g.count == -st[0], "green: %d products for %d iterations", g.count, -st[0]);
  for (i = 0; i < a.nz; i++) CHECK(res[i] < 1e-9, "green: residual %g", res[i]);

  /* optional outputs absent */
  memset(a.x, 0, sizeof(a.x));
  code = komega_bicg_green(a.n, a.nl, a.nz, a.z, a.b, a.x, a.itermax, a.threshold, g_matvec,
                           g_matvec_adj, PROJ_FIRST, &g, NULL, NULL, NULL, comm_ptr);
  CHECK(code == 0 && same_x(&a, &ra), "green without optional outputs");

  /* projection function */
  code = komega_bicg_green(a.n, a.nl, a.nz, a.z, a.b, a.x, a.itermax, a.threshold, g_matvec,
                           g_matvec_adj, g_project, &g, NULL, st, NULL, comm_ptr);
  {
    /* compare with the full solution (nl = n) of the same problem */
    static prob full;
    int k, ok = 1;
    full = a; full.nl = full.n;
    solve_old(&full);
    for (k = 0; k < a.nz; k++)
      for (i = 0; i < a.nl; i++)
        if (cabs(a.x[i + a.nl * k] - full.x[(a.n - 1 - i) + full.nl * k]) > 1e-9) ok = 0;
    CHECK(code == 0 && ok, "green with a projection function");
  }

  /* an error returned by the third product */
  g.count = 0; g.fail_at = 3; g.fail_code = -42;
  cb = 0;
  code = komega_bicg_green(a.n, a.nl, a.nz, a.z, a.b, a.x, a.itermax, a.threshold, g_matvec,
                           g_matvec_adj, PROJ_FIRST, &g, res, st, &cb, comm_ptr);
  CHECK(code == KOMEGA_SOLVER_CALLBACK_FAILED && st[0] == -2 && st[1] == 8 && cb == 42,
        "green with a failing product: code %d, status (%d,%d), cb %d", code, st[0], st[1], cb);
  /* x is the result of the two completed iterations */
  c = a; c.itermax = 2; c.s = NULL;
  solve_old(&c);
  CHECK(same_x(&a, &c), "x after a failing product is not that of the last iteration");
  /* error in the first product */
  g.count = 0; g.fail_at = 1; g.fail_code = 7;
  code = komega_bicg_green(a.n, a.nl, a.nz, a.z, a.b, a.x, a.itermax, a.threshold, g_matvec,
                           g_matvec_adj, PROJ_FIRST, &g, NULL, st, &cb, comm_ptr);
  CHECK(code == 8 && st[0] == -1 && cb == 7, "green failing at once: %d (%d) cb %d", code, st[0], cb);
  /* the smallest integer has no absolute value: reported as the largest */
  g.count = 0; g.fail_at = 2; g.fail_code = INT_MIN;
  code = komega_bicg_green(a.n, a.nl, a.nz, a.z, a.b, a.x, a.itermax, a.threshold, g_matvec,
                           g_matvec_adj, PROJ_FIRST, &g, NULL, st, &cb, comm_ptr);
  CHECK(code == 8 && st[0] == -1 && cb == INT_MAX, "green, INT_MIN: %d (%d) cb %d", code, st[0], cb);
  /* and the same call again without the error: nothing was left behind */
  g.count = 0; g.fail_at = 0;
  code = komega_bicg_green(a.n, a.nl, a.nz, a.z, a.b, a.x, a.itermax, a.threshold, g_matvec,
                           g_matvec_adj, PROJ_FIRST, &g, NULL, st, &cb, comm_ptr);
  CHECK(code == 0 && same_x(&a, &ra) && cb == 0, "green after a failure");

#ifndef KOMEGA_TEST_MPI
  /* a solve inside a product (serial: the inner solve has no communicator) */
  g.count = 0; g.nested = 1; g.nested_ok = 0;
  code = komega_bicg_green(a.n, a.nl, a.nz, a.z, a.b, a.x, a.itermax, a.threshold, g_matvec,
                           g_matvec_adj, NULL, &g, NULL, st, NULL, comm_ptr);
  CHECK(code == 0 && g.nested_ok && same_x(&a, &ra), "solve inside a product (inner ok: %d)",
        g.nested_ok);
  g.nested = 0;
#endif

  /* invalid arguments */
  code = komega_bicg_green(a.n, a.nl, a.nz, a.z, a.b, a.x, 0, a.threshold, g_matvec,
                           g_matvec_adj, PROJ_FIRST, &g, NULL, st, NULL, comm_ptr);
  CHECK(code == KOMEGA_SOLVER_ERR_ARG && st[0] == -1 && st[1] == -1, "green: itermax = 0");
  code = komega_bicg_green(a.n, a.nl, a.nz, a.z, a.b, a.x, 10, a.threshold, NULL,
                           g_matvec_adj, PROJ_FIRST, &g, NULL, st, NULL, comm_ptr);
  CHECK(code == KOMEGA_SOLVER_ERR_ARG, "green: matvec NULL");
  code = komega_bicg_green(a.n, a.nl, a.nz, a.z, a.b, a.x, 10, a.threshold, g_matvec,
                           NULL, PROJ_FIRST, &g, NULL, NULL, NULL, comm_ptr);
  CHECK(code == KOMEGA_SOLVER_ERR_ARG, "green: matvec_adj NULL");
  code = komega_bicg_green(-1, a.nl, a.nz, a.z, a.b, a.x, 10, a.threshold, g_matvec,
                           g_matvec_adj, PROJ_FIRST, &g, NULL, st, NULL, comm_ptr);
  CHECK(code == KOMEGA_SOLVER_ERR_ARG, "green: ndim < 0");
#ifdef KOMEGA_TEST_MPI
  code = komega_bicg_green(a.n, a.nl, a.nz, a.z, a.b, a.x, 10, a.threshold, g_matvec,
                           g_matvec_adj, NULL, &g, NULL, st, NULL, comm_ptr);
  CHECK(code == KOMEGA_SOLVER_ERR_ARG, "green: no projection with a communicator");
#else
  code = komega_bicg_green(3, 5, a.nz, a.z, a.b, a.x, 10, a.threshold, g_matvec,
                           g_matvec_adj, NULL, &g, NULL, st, NULL, comm_ptr);
  CHECK(code == KOMEGA_SOLVER_ERR_ARG, "green: nl > ndim without projection");
#endif
}

/* ---- 7. many objects --------------------------------------------------- */
static void test_many(void) {
  enum { NOBJ = 16 };
  static prob a, ra;
  komega_bicg_solver *s[NOBJ];
  static double complex xs[NOBJ][NMAX * NZMAX];
  int i, cyc, ok = 1;

  prob_make(&a, 14, 14, 3, 100);
  ra = a;
  solve_old(&ra);
  for (cyc = 0; cyc < 20; cyc++) {
    for (i = 0; i < NOBJ; i++) {
      s[i] = NULL;
      if (komega_bicg_solver_create(&s[i], a.n, a.nl, a.nz, xs[i], a.z, a.itermax,
                                    a.threshold, comm_ptr) != 0) ok = 0;
    }
    /* released in another order than created; one of them after a solve */
    a.s = s[3];
    prob_start(&a);
    memcpy(a.x, xs[3], sizeof(a.x));
    while (a.status[0] >= 0) h_step(&a);
    if (a.status[1] != 0 || !same_x(&a, &ra)) ok = 0;
    for (i = NOBJ - 1; i >= 0; i -= 2) komega_bicg_solver_destroy(&s[i]);
    for (i = 0; i < NOBJ; i += 2) komega_bicg_solver_destroy(&s[i]);
    for (i = 0; i < NOBJ; i++) if (s[i] != NULL) ok = 0;
  }
  CHECK(ok, "many objects created, used and destroyed");
}

int main(int argc, char **argv) {
#ifdef KOMEGA_TEST_MPI
  int fcomm;
  MPI_Init(&argc, &argv);
  fcomm = (int)MPI_Comm_c2f(MPI_COMM_WORLD);
  comm_ptr = &fcomm;
#else
  (void)argc; (void)argv;
#endif
  test_interleaved();
  test_failure();
  test_lifecycle();
  test_restart();
  test_green();
  test_many();
#ifdef KOMEGA_TEST_MPI
  MPI_Finalize();
#endif
  if (nfail > 0) {
    printf("test_solver_object: %d of %d checks FAILED\n", nfail, ncheck);
    return 1;
  }
  printf("test_solver_object: all %d checks passed\n", ncheck);
  return 0;
}
