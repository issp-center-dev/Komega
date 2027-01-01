/*
 * ISSP Math Library - A library for solving linear systems in materials science
 * Copyright (C) 2016 Mitsuaki Kawamura
 *
 * Example of a Hamiltonian-vector product computed on a GPU with OpenMP
 * target, used through the present interface of the Komega library
 * (komega_wrap.h, shifted BiCG): local Green's function at the origin of the
 * tight-binding model on the L x L square lattice with periodic boundaries,
 *
 *     G_00(z) = <0| (z - H)^{-1} |0>,   (H v)(x,y) = -v(x+1,y) - v(x-1,y)
 *                                                    -v(x,y+1) - v(x,y-1),
 *
 * for 41 frequencies z = omega + i eta at once, compared with the exact
 * result of the finite lattice.
 *
 *     green_square [cpu [L [file.csv]]]   product H v on the host (L = 64)
 *     green_square gpu [L [file.csv]]     product H v on the default device
 *
 * Only the product H v runs on the device: the vectors of the Krylov
 * iteration and the inner products stay on the host, and every product
 * transfers its input and its output.  "gpu" is refused when there is no
 * device or when the product runs on the host after all.
 * See the tutorial in the manual of the Komega library.
 *
 * Exit status: 0 all the checks passed, 1 a check failed, 2 wrong arguments,
 * 3 "gpu" was asked for but the product does not run on a device.
 */
#include <complex.h>
#include <limits.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#ifdef _OPENMP
#include <omp.h>
#endif
#include "komega_wrap.h"

/* [model] */
typedef struct {
  int L;                   /* linear size; the vectors have L * L elements */
  int use_gpu;             /* non-zero: the product runs in a target region */
  long nprod;              /* number of products done so far (H and H^dagger) */
  long nhost;              /* number of products that ran on the host */
  double seconds;          /* time spent in the products, transfers included */
} lattice_t;
/* [model-end] */

static double wall_time(void) {
#ifdef _OPENMP
  return omp_get_wtime();
#else
  return (double)clock() / CLOCKS_PER_SEC;
#endif
}

/* [matvec] */
/* out = H v.  H is real and symmetric, so this is H^dagger v as well.
 *
 * The complex vectors are accessed as arrays of 2 n doubles (real and
 * imaginary parts alternate; C guarantees this layout), so that the target
 * region contains nothing but double precision arithmetic.  The matrix is
 * not stored: the four neighbours are found from the site index. */
static void square_matvec(const double complex *v, double complex *out, void *ctx) {
  lattice_t *lat = (lattice_t *)ctx;
  const double *vr = (const double *)v;
  double *outr = (double *)out;
  const int L = lat->L;
  const int n = L * L;             /* main() has checked that 2 n fits */
  const int use_gpu = lat->use_gpu;
  int on_host = 0;
  double t0 = wall_time();
  int i;

  (void)use_gpu;                   /* used by the directive only */
#pragma omp target teams distribute parallel for if(target: use_gpu) \
    map(to: vr[0:2*n]) map(from: outr[0:2*n]) reduction(+: on_host)
  for (i = 0; i < n; i++) {
    const int x = i % L;
    const int y = i / L;
    const int left = y * L + (x + L - 1) % L;
    const int right = y * L + (x + 1) % L;
    const int down = ((y + L - 1) % L) * L + x;
    const int up = ((y + 1) % L) * L + x;

    outr[2*i] = -(vr[2*left] + vr[2*right] + vr[2*down] + vr[2*up]);
    outr[2*i+1] = -(vr[2*left+1] + vr[2*right+1] + vr[2*down+1] + vr[2*up+1]);
#ifdef _OPENMP
    /* where does this loop really run?  Asked once, inside the region. */
    if (i == 0) on_host += omp_is_initial_device();
#endif
  }
#ifndef _OPENMP
  on_host = 1;                     /* the directive above was ignored */
#endif

  lat->seconds += wall_time() - t0;
  lat->nprod++;
  if (on_host) lat->nhost++;
}
/* [matvec-end] */

/* [project] */
/* r_l[0] = <0|v>: only the component at the origin is wanted (nl = 1) */
static void square_project(const double complex *v, double complex *r_l, void *ctx) {
  (void)ctx;
  r_l[0] = v[0];
}
/* [project-end] */

/* The same product written independently, on the host, from the coordinates
 * and with explicit tests at the boundaries: reference of the unit test. */
static void reference_matvec(int L, const double complex *v, double complex *out) {
  int x, y;
  for (y = 0; y < L; y++) {
    for (x = 0; x < L; x++) {
      int xm = (x == 0) ? L - 1 : x - 1, xp = (x == L - 1) ? 0 : x + 1;
      int ym = (y == 0) ? L - 1 : y - 1, yp = (y == L - 1) ? 0 : y + 1;
      double complex s = 0.0;
      s -= v[(size_t)y * L + xm];
      s -= v[(size_t)y * L + xp];
      s -= v[(size_t)ym * L + x];
      s -= v[(size_t)yp * L + x];
      out[(size_t)y * L + x] = s;
    }
  }
}

/* Unit test of the product on the device selected in *lat*, for the linear
 * size L: a complex vector without any symmetry, and the unit vectors at the
 * four corners (their images lie across the periodic boundaries).
 * Returns the largest deviation from the reference, or -1 without memory. */
static double test_matvec(lattice_t *lat, int L) {
  const size_t n = (size_t)L * L;
  double complex *v = malloc(n * sizeof(*v));
  double complex *hv = malloc(n * sizeof(*hv));
  double complex *ref = malloc(n * sizeof(*ref));
  const int corner[4][2] = {{0, 0}, {L - 1, 0}, {0, L - 1}, {L - 1, L - 1}};
  const int L_save = lat->L;
  double err = 0.0;
  size_t i;
  int c;

  if (v == NULL || hv == NULL || ref == NULL) {
    free(v); free(hv); free(ref);
    return -1.0;
  }
  lat->L = L;
  for (c = -1; c < 4; c++) {
    for (i = 0; i < n; i++) {
      double a = (double)i;
      /* c = -1: no two elements are equal, real and imaginary parts differ */
      v[i] = (c < 0) ? sin(0.7 * a + 0.3) + 0.01 * a + I * (cos(1.3 * a) - 0.02 * a)
                     : 0.0;
    }
    if (c >= 0) v[(size_t)corner[c][1] * L + corner[c][0]] = 1.0 - 2.0 * I;
    for (i = 0; i < n; i++) hv[i] = NAN;   /* every element must be written */
    square_matvec(v, hv, lat);
    reference_matvec(L, v, ref);
    for (i = 0; i < n; i++) {
      double d = cabs(hv[i] - ref[i]);
      if (!(d <= err)) err = isfinite(d) ? d : INFINITY;
    }
  }
  lat->L = L_save;
  free(v); free(hv); free(ref);
  return err;
}

/* [exact] */
/* Exact G_00(z) of the finite lattice: H is diagonal in the plane waves, with
 * the eigenvalues eps(k) = -2 (cos kx + cos ky), k = 2 pi (nx, ny) / L */
static double complex exact_green(int L, double complex z) {
  const double two_pi = 8.0 * atan(1.0);
  double complex sum = 0.0;
  int nx, ny;
  for (ny = 0; ny < L; ny++) {
    for (nx = 0; nx < L; nx++) {
      double eps = -2.0 * (cos(two_pi * nx / L) + cos(two_pi * ny / L));
      sum += 1.0 / (z - eps);
    }
  }
  return sum / ((double)L * L);
}
/* [exact-end] */

/* [device] */
/* Is there a device, and does a target region really run on it?
 * Returns 1 when it does; otherwise 0, with the reason in *why. */
static int device_available(const char **why) {
#ifdef _OPENMP
  int on_host = 1;
  if (omp_get_num_devices() < 1) {
    *why = "omp_get_num_devices() = 0: no device, or a compiler/run time without offloading";
    return 0;
  }
#pragma omp target map(from: on_host)
  { on_host = omp_is_initial_device(); }
  if (on_host) {
    *why = "a target region ran on the host (omp_is_initial_device() is true)";
    return 0;
  }
  return 1;
#else
  *why = "compiled without OpenMP";
  return 0;
#endif
}
/* [device-end] */

#define NZ 41
#define OMEGA_MIN (-5.0)
#define OMEGA_MAX 5.0
#define ETA 0.25
#define THRESHOLD 1e-10
#define ITERMAX 5000
#define TOLERANCE 1e-8
/* Largest linear size: the product addresses the vectors as arrays of
 * 2 L^2 doubles with int indices (and the dimension L^2 is an int in the
 * library), so 2 L^2 must not exceed INT_MAX: 32767 for a 32-bit int. */
#define L_MAX ((long)sqrt((double)(INT_MAX / 2)))

static int usage(const char *prog) {
  fprintf(stderr, "usage: %s [cpu|gpu [L [file.csv]]]\n"
                  "  L: linear size of the lattice (default 64, 1 <= L <= %d)\n"
                  "  file.csv: the table is written there instead of the standard output\n",
          prog, (int)L_MAX);
  return 2;
}

int main(int argc, char **argv) {
  static const int test_size[] = {2, 3, 4, 5, 8, 9};
  lattice_t lat = {64, 0, 0, 0, 0.0};
  double complex z[NZ], g[NZ], *rhs;
  double residual[NZ], err[NZ], err_matvec = 0.0, err_green = 0.0, t_solve;
  long nprod_test;
  int k, code, iter, n, finite = 1, ok;
  size_t t;

  if (argc > 4) return usage(argv[0]);
  if (argc > 1) {
    if (strcmp(argv[1], "gpu") == 0) lat.use_gpu = 1;
    else if (strcmp(argv[1], "cpu") != 0) return usage(argv[0]);
  }
  if (argc > 2) {
    char *end;
    long l = strtol(argv[2], &end, 10);
    if (*end != '\0' || l < 1 || l > L_MAX) return usage(argv[0]);
    lat.L = (int)l;
  }
  n = lat.L * lat.L;

  /* [refuse] */
  if (lat.use_gpu) {
    const char *why = "";
    if (!device_available(&why)) {
      fprintf(stderr, "ERROR: gpu was requested, but %s\n", why);
      return 3;
    }
  }
  /* [refuse-end] */

  /* 1. the product alone, on the selected device, against the reference */
  for (t = 0; t < sizeof(test_size) / sizeof(test_size[0]); t++) {
    double e = test_matvec(&lat, test_size[t]);
    if (e < 0.0) {
      fprintf(stderr, "ERROR: not enough memory\n");
      return 1;
    }
    if (!(e <= err_matvec)) err_matvec = e;
  }
  nprod_test = lat.nprod;
  if (!(err_matvec <= 1e-13)) {
    printf("FAILED: the product differs from the reference (max deviation %.2e)\n",
           err_matvec);
    return 1;
  }
  if (lat.use_gpu && lat.nhost != 0) {
    fprintf(stderr, "ERROR: gpu was requested, but %ld of %ld products ran on the host\n",
            lat.nhost, lat.nprod);
    return 3;
  }

  /* 2. G_00 at all the frequencies by one shifted BiCG iteration */
  rhs = calloc((size_t)n, sizeof(*rhs));
  if (rhs == NULL) {
    fprintf(stderr, "ERROR: not enough memory\n");
    return 1;
  }
  /* [solve] */
  {
    komega_bicg_problem p = {0};

    for (k = 0; k < NZ; k++)
      z[k] = OMEGA_MIN + (OMEGA_MAX - OMEGA_MIN) * k / (NZ - 1) + I * ETA;
    rhs[0] = 1.0;                       /* |0>: the origin */

    p.ndim = n;
    p.nl = 1;                           /* one projected component: <0|x> */
    p.nz = NZ;
    p.z = z;
    p.itermax = ITERMAX;
    p.threshold = THRESHOLD;
    p.matvec = square_matvec;
    p.matvec_dagger = square_matvec;    /* H is Hermitian */
    p.project = square_project;
    p.ctx = &lat;

    lat.nprod = lat.nhost = 0;
    lat.seconds = 0.0;
    t_solve = wall_time();
    code = komega_bicg_solve(&p, rhs, g, NULL, residual, &iter);
    t_solve = wall_time() - t_solve;
  }
  /* [solve-end] */
  free(rhs);

  /* 3. comparison with the exact result at every frequency */
  for (k = 0; k < NZ; k++) {
    err[k] = (code == KOMEGA_CONVERGED) ? cabs(g[k] - exact_green(lat.L, z[k])) : 0.0;
    if (code != KOMEGA_CONVERGED) continue;
    if (!isfinite(creal(g[k])) || !isfinite(cimag(g[k])) || !isfinite(err[k])) finite = 0;
    if (!(err[k] <= err_green)) err_green = err[k];   /* keeps a NaN, unlike fmax() */
  }

  /* [record] */
  printf("# device               : %s\n", lat.use_gpu ? "gpu (OpenMP target)" : "cpu");
  printf("# lattice              : %d x %d, dimension %d\n", lat.L, lat.L, n);
  printf("# frequencies          : %d, omega = %g ... %g, eta = %g\n", NZ, OMEGA_MIN,
         OMEGA_MAX, ETA);
  printf("# product alone        : max |H v - reference| = %.2e (%ld products)\n",
         err_matvec, nprod_test);
  printf("# status               : %s\n", komega_status_message(code));
  printf("# iterations           : %d\n", iter);
  printf("# products H v, H^+ v  : %ld (%ld on the host)\n", lat.nprod, lat.nhost);
  printf("# time of the solver   : %.6f s (%.6f s in the products)\n", t_solve,
         lat.seconds);
  if (code == KOMEGA_CONVERGED)
    printf("# max |G - G_exact|    : %.2e\n", err_green);
  /* [record-end] */

  if (code == KOMEGA_CONVERGED) {
    FILE *csv = stdout;
    if (argc > 3) {
      csv = fopen(argv[3], "w");
      if (csv == NULL) {
        fprintf(stderr, "ERROR: can not open %s\n", argv[3]);
        return 1;
      }
    }
    fprintf(csv, "omega,re_g,im_g,ldos,abs_error\n");
    for (k = 0; k < NZ; k++)
      fprintf(csv, "%.2f,%.15e,%.15e,%.15e,%.3e\n", creal(z[k]), creal(g[k]),
              cimag(g[k]), -cimag(g[k]) / (4.0 * atan(1.0)), err[k]);
    if (fflush(csv) != 0 || ferror(csv) || (csv != stdout && fclose(csv) != 0)) {
      fprintf(stderr, "ERROR: can not write the table\n");
      return 1;
    }
  }

  if (lat.use_gpu && lat.nhost != 0) {
    printf("FAILED: gpu was requested, but %ld products ran on the host\n", lat.nhost);
    return 3;
  }
  ok = (code == KOMEGA_CONVERGED) && finite && (err_green <= TOLERANCE) &&
       (err_matvec <= 1e-13);
  if (!ok) {
    if (code != KOMEGA_CONVERGED)
      printf("FAILED: the solver stopped with \"%s\"\n", komega_status_message(code));
    else if (!finite)
      printf("FAILED: NaN or Inf in the result\n");
    else if (!(err_green <= TOLERANCE))
      printf("FAILED: the result differs from the exact one by more than %g\n", TOLERANCE);
    else
      printf("FAILED: the product differs from the reference\n");
    return 1;
  }
  printf("OK\n");
  /* the record and the verdict are part of the result: a run whose standard
   * output could not be written is not a success */
  if (fflush(stdout) != 0 || ferror(stdout)) {
    fprintf(stderr, "ERROR: can not write to the standard output\n");
    return 1;
  }
  return 0;
}
