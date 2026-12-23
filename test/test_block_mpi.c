/*
 * ISSP Math Library - A library for solving linear systems in materials science
 * Copyright (C) 2016 Mitsuaki Kawamura
 *
 * Multi-process test of the shifted block BiCG solver (run by "make check"
 * with mpirun when the library is built with MPI, see run_tests.sh).
 *
 * H is block diagonal: every process owns a dense non-Hermitian block of its
 * own size (the last process owns nothing in one of the cases), so that the
 * data differ between the processes. The projected block r_l is the local
 * contribution only (the solution is linear in it), and the sum of x over the
 * processes is compared with dense solutions.
 *
 * A stop decision must be the same on all the processes; otherwise the others
 * wait in a reduction and the test is killed by the timeout of run_tests.sh:
 *   - NaN in the projected block of the last process only -> 5 everywhere;
 *   - right-hand sides which are dependent on one process but not on the
 *     whole -> no failure; dependent on the whole -> 6 everywhere;
 *   - an argument which is invalid on one process, or which differs between
 *     the processes -> 7 everywhere;
 *   - work space which cannot be allocated on one process (address-space
 *     limit, Linux only) -> 7 everywhere, and nothing is left allocated.
 * The process without a part of the vectors passes NULL for them.
 */
#include <mpi.h>
#include <complex.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "komega.h"

#define NLOCMAX 12
#define S 2
#define NL 2
#define NZ 3

static int rank, size, nfail = 0;

static unsigned long long seed;
static double rnd(void) {
  seed = seed * 6364136223846793005ULL + 1442695040888963407ULL;
  return (double)(seed >> 11) / 9007199254740992.0 * 2.0 - 1.0;
}
static double complex crnd(void) {
  double a = rnd(), b = rnd();
  return a + I * b;
}

static void matvec(int n, const double complex *h, const double complex *v,
                   double complex *out, int dagger) {
  int i, j, b;
  for (b = 0; b < S; ++b)
    for (i = 0; i < n; ++i) {
      double complex t = 0.0;
      for (j = 0; j < n; ++j)
        t += (dagger ? conj(h[j + n * i]) : h[i + n * j]) * v[j + n * b];
      out[i + n * b] = t;
    }
}

static void dense_solve(int n, const double complex *h, double complex z, double complex *b) {
  double complex a[NLOCMAX * NLOCMAX];
  int i, j, k, c;
  for (j = 0; j < n; ++j)
    for (i = 0; i < n; ++i) a[i + n * j] = (i == j ? z : 0.0) - h[i + n * j];
  for (k = 0; k < n; ++k) {
    int p = k;
    for (i = k + 1; i < n; ++i)
      if (cabs(a[i + n * k]) > cabs(a[p + n * k])) p = i;
    if (p != k) {
      for (j = 0; j < n; ++j) { double complex t = a[k + n * j]; a[k + n * j] = a[p + n * j]; a[p + n * j] = t; }
      for (c = 0; c < S; ++c) { double complex t = b[k + n * c]; b[k + n * c] = b[p + n * c]; b[p + n * c] = t; }
    }
    for (i = k + 1; i < n; ++i) {
      double complex f = a[i + n * k] / a[k + n * k];
      for (j = k; j < n; ++j) a[i + n * j] -= f * a[k + n * j];
      for (c = 0; c < S; ++c) b[i + n * c] -= f * b[k + n * c];
    }
  }
  for (c = 0; c < S; ++c)
    for (i = n - 1; i >= 0; --i) {
      double complex t = b[i + n * c];
      for (j = i + 1; j < n; ++j) t -= a[i + n * j] * b[j + n * c];
      b[i + n * c] = t / a[i + n * i];
    }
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

/* All processes must hold the same value. */
static void check_same(const char *what, int code, int expected) {
  int lo, hi;
  MPI_Allreduce(&code, &lo, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
  MPI_Allreduce(&code, &hi, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
  if (lo != expected || hi != expected) {
    nfail++;
    if (rank == 0)
      printf("  FAILED %s: %d..%d over the processes, expected %d\n", what, lo, hi, expected);
  } else if (rank == 0) {
    printf("  ok     %s\n", what);
  }
}

/* One solve. n: local dimension; poison: iteration from which the last
 * process spoils its r_l (0: never). Returns status[1]; x is the local
 * contribution. */
static int solve(int n, const double complex *h, const double complex *b,
                 const double complex *p, double complex *z, double complex *x,
                 int *status, int poison) {
  double complex v2[NLOCMAX * S], v4[NLOCMAX * S], v12[NLOCMAX * S], v14[NLOCMAX * S];
  double complex r_l[NL * S];
  int s = S, nl = NL, nz = NZ, itermax = 200, comm, a, c, i, it;
  double thr = 1e-12;
  comm = (int)MPI_Comm_c2f(MPI_COMM_WORLD);
  /* a process without a part of the vectors gives no arrays at all */
  double complex *pv2 = n > 0 ? v2 : NULL, *pv4 = n > 0 ? v4 : NULL;
  double complex *pv12 = n > 0 ? v12 : NULL, *pv14 = n > 0 ? v14 : NULL;
  memcpy(v2, b, sizeof(double complex) * (size_t)(n * S));
  memcpy(v4, b, sizeof(double complex) * (size_t)(n * S));
  komega_bbicg_init(&n, &s, &nl, &nz, x, z, &itermax, &thr, pv2, pv4, status, &comm);
  if (status[1] != 0) return status[1];
  for (it = 1; it <= 1000; ++it) {
    matvec(n, h, v2, v12, 0);
    matvec(n, h, v4, v14, 1);
    for (c = 0; c < S; ++c)
      for (a = 0; a < NL; ++a) {
        double complex t = 0.0;
        for (i = 0; i < n; ++i) t += conj(p[i + n * a]) * v2[i + n * c];
        r_l[a + NL * c] = t;
      }
    if (poison > 0 && it >= poison && rank == size - 1) r_l[0] = NAN;
    komega_bbicg_update(pv12, pv2, pv14, pv4, x, r_l, status);
    if (status[0] < 0) break;
  }
  return status[1];
}

int main(int argc, char **argv) {
  double complex h[NLOCMAX * NLOCMAX], b[NLOCMAX * S], p[NLOCMAX * NL], xx[NLOCMAX * S];
  double complex x[NL * S * NZ], xsum[NL * S * NZ], ref[NL * S * NZ], refsum[NL * S * NZ];
  double complex z[NZ] = {-3.0 + 1.0 * I, 1.0 + 3.0 * I, 5.0 - 1.0 * I};
  int status[3], n, i, j, k, a, c, icase, code, iter;
  double err;

  MPI_Init(&argc, &argv);
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  MPI_Comm_size(MPI_COMM_WORLD, &size);

  /* case 0: local sizes 6 + 2 rank; case 1: the last process owns nothing
   * (with more than one process) */
  for (icase = 0; icase < 2; ++icase) {
    n = 6 + 2 * (rank % 3);
    if (icase == 1 && size > 1 && rank == size - 1) n = 0;
    seed = 12345ULL + 1000ULL * (unsigned long long)rank;
    for (j = 0; j < n; ++j)
      for (i = 0; i < n; ++i) h[i + n * j] = 0.2 * crnd() + (i == j ? 2.0 * i / (n > 1 ? n : 1) + 0.1 * rank : 0.0);
    for (i = 0; i < n * S; ++i) b[i] = crnd();
    for (i = 0; i < n * NL; ++i) p[i] = crnd();

    for (k = 0; k < NZ; ++k) {
      memcpy(xx, b, sizeof(double complex) * (size_t)(n * S));
      dense_solve(n, h, z[k], xx);
      for (c = 0; c < S; ++c)
        for (a = 0; a < NL; ++a) {
          double complex t = 0.0;
          for (i = 0; i < n; ++i) t += conj(p[i + n * a]) * xx[i + n * c];
          ref[a + NL * (c + S * k)] = t;
        }
    }
    MPI_Allreduce(ref, refsum, NL * S * NZ, MPI_C_DOUBLE_COMPLEX, MPI_SUM, MPI_COMM_WORLD);

    code = solve(n, h, b, p, z, x, status, 0);
    iter = status[0];
    komega_bbicg_finalize();
    check_same(icase == 0 ? "solve: status" : "solve, empty last process: status", code, 0);
    {
      int lo, hi;
      MPI_Allreduce(&iter, &lo, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
      MPI_Allreduce(&iter, &hi, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
      check_same("same iteration count on all the processes", lo == hi && hi < 0, 1);
    }
    MPI_Allreduce(x, xsum, NL * S * NZ, MPI_C_DOUBLE_COMPLEX, MPI_SUM, MPI_COMM_WORLD);
    err = 0.0;
    for (i = 0; i < NL * S * NZ; ++i) err = fmax(err, cabs(xsum[i] - refsum[i]));
    if (rank == 0) printf("  (%d iterations, max error %.1e)\n", -iter, err);
    check_same("solution against the dense one", err < 1e-9, 1);

    /* NaN in r_l on the last process only, from the third iteration on */
    code = solve(n, h, b, p, z, x, status, 3);
    iter = status[0];
    komega_bbicg_finalize();
    check_same("NaN in r_l of one process: status 5 on all", code, 5);
    check_same("... in the same iteration", iter, -3);

    /* dependent on this process only (first process): fine on the whole,
     * when another process holds a part of the vectors */
    if (size > 1 && icase == 0) {
      double complex b2[NLOCMAX * S];
      memcpy(b2, b, sizeof(double complex) * (size_t)(n * S));
      if (rank == 0)
        for (i = 0; i < n; ++i) b2[i + n] = 2.0 * b2[i];
      code = solve(n, h, b2, p, z, x, status, 0);
      komega_bbicg_finalize();
      check_same("columns dependent on one process only: status 0", code, 0);
    }
    /* dependent on the whole */
    {
      double complex b2[NLOCMAX * S];
      memcpy(b2, b, sizeof(double complex) * (size_t)(n * S));
      for (i = 0; i < n; ++i) b2[i + n] = 2.0 * b2[i];
      code = solve(n, h, b2, p, z, x, status, 0);
      komega_bbicg_finalize();
      check_same("columns dependent on the whole: status 6 on all", code, 6);
    }
  }

  /* Arguments which must be the same on all the processes, and an invalid
   * argument on one of them: status 7 on all, and nobody waits. */
  {
    double complex v2[NLOCMAX * S], v4[NLOCMAX * S], zz[NZ];
    int last = (size > 1 && rank == size - 1), expect = size > 1 ? 7 : 0;
    int comm = (int)MPI_Comm_c2f(MPI_COMM_WORLD), which;
    const char *name[6] = {"threshold differs on one process: status 7 on all",
                           "a shift differs on one process: status 7 on all",
                           "itermax differs on one process: status 7 on all",
                           "nl differs on one process: status 7 on all",
                           "nrhs = 0 on one process: status 7 on all",
                           "ndim < 0 on one process: status 7 on all"};
    n = 6;
    for (which = 0; which < 6; ++which) {
      int s = S, nl = NL, nz = NZ, itermax = 200, nn = n;
      double thr = 1e-12;
      for (i = 0; i < NZ; ++i) zz[i] = z[i];
      seed = 777ULL + (unsigned long long)rank;
      for (i = 0; i < n * S; ++i) { v2[i] = crnd(); v4[i] = v2[i]; }
      if (last) {
        if (which == 0) thr = 2e-12;
        if (which == 1) zz[NZ - 1] += 1e-14;
        if (which == 2) itermax = 201;
        if (which == 3) nl = NL - 1;
        if (which == 4) s = 0;
        if (which == 5) nn = -1;
      }
      komega_bbicg_init(&nn, &s, &nl, &nz, x, zz, &itermax, &thr, v2, v4, status, &comm);
      check_same(name[which], status[1], expect);
      komega_bbicg_finalize();
    }
  }

  /* The work space cannot be allocated on the first process only (its
   * address space is limited to 48 MB more than the present one, and three
   * arrays of nl elements, 32 MB each, are needed): status 7 on all, nobody
   * waits, and the next solve works. */
  {
    enum { NLBIG = 2000000 };
    double complex v2[NLOCMAX * S], v4[NLOCMAX * S];
    double complex *xbig = (double complex *)calloc((size_t)NLBIG * S, sizeof(double complex));
    int comm = (int)MPI_Comm_c2f(MPI_COMM_WORLD);
    int s = S, nl = NLBIG, nz = 1, itermax = 200, limited = 0, any, ok = (xbig != NULL), allok;
    double thr = 1e-12;
    n = 6;
    seed = 777ULL + (unsigned long long)rank;
    for (i = 0; i < n * S; ++i) { v2[i] = crnd(); v4[i] = v2[i]; }
    MPI_Allreduce(&ok, &allok, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
    if (allok) {
      if (rank == 0) limited = limit_address_space((size_t)48 << 20);
      komega_bbicg_init(&n, &s, &nl, &nz, xbig, z, &itermax, &thr, v2, v4, status, &comm);
      if (limited) restore_address_space();
      MPI_Allreduce(&limited, &any, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
      code = status[1];
      MPI_Allreduce(&code, &i, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
      if (any && i != 0) {
        check_same("work space cannot be allocated on one process: status 7 on all", status[1], 7);
      } else if (rank == 0) {
        printf("  skip  work space which cannot be allocated (no address-space limit here)\n");
      }
      komega_bbicg_finalize();
    } else {
      check_same("no memory: buffer of the test", 0, 1);
    }
    free(xbig);
    /* h, b, p of this process are those of the last case above */
    n = 6 + 2 * (rank % 3);
    if (size > 1 && rank == size - 1) n = 0;
    code = solve(n, h, b, p, z, x, status, 0);
    komega_bbicg_finalize();
    check_same("... and the next solve: status 0", code, 0);
    MPI_Allreduce(x, xsum, NL * S * NZ, MPI_C_DOUBLE_COMPLEX, MPI_SUM, MPI_COMM_WORLD);
    err = 0.0;
    for (i = 0; i < NL * S * NZ; ++i) err = fmax(err, cabs(xsum[i] - refsum[i]));
    check_same("... with the right solution", err < 1e-9, 1);
  }

  {
    int total;
    MPI_Allreduce(&nfail, &total, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
    if (rank == 0) {
      if (total == 0) printf("test_block_mpi: all checks passed\n");
      else printf("test_block_mpi: %d checks FAILED\n", total);
    }
    MPI_Finalize();
    return total != 0;
  }
}
