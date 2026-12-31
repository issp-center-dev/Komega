/*
 * komega_host_checks.h - two checks of the HOST side of a Komega integration.
 * They do not call Komega and work with any release of it:
 *
 *   komega_host_probe()  : is matvec_dagger the adjoint of matvec? is the
 *                          operator Hermitian, or complex symmetric? (decides
 *                          which solver may be used)
 *   komega_host_direct() : dense direct solution of (z - H) x = rhs built
 *                          from the product itself, for small dimensions
 *                          (the independent reference of the validation)
 *
 * C99 (complex.h): include it from a C file; a C++ host writes the same
 * inner products with std::complex<double>.
 * Serial vectors only (with MPI: run the checks on one process, or write the
 * inner products with a reduction). Public domain (CC0).
 */
#ifndef KOMEGA_HOST_CHECKS_H
#define KOMEGA_HOST_CHECKS_H

#include <complex.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>

/* The same signatures as komega_matvec_fn / komega_project_fn of komega_wrap.h. */
typedef void (*komega_host_matvec_fn)(const double _Complex *v, double _Complex *out,
                                      void *ctx);
typedef void (*komega_host_project_fn)(const double _Complex *v, double _Complex *r_l,
                                       void *ctx);

/* Deterministic pseudo-random numbers in (-1, 1) for the probes. The state
 * needs 64 bits ("unsigned long" has 32 on some platforms, where all the
 * numbers would come out close to -1). */
static inline double komega_host_rand_(uint64_t *s) {
  *s = *s * UINT64_C(6364136223846793005) + UINT64_C(1442695040888963407);
  return (double)((*s >> 11) & UINT64_C(0x1fffffffffffff)) / 4503599627370496.0 - 1.0;
}

/*
 * Tests the operator with two random vectors u, v:
 *   adjoint_err   = |<u|H v> - <H^dagger u|v>|   must be ~1e-14 * scale,
 *                   otherwise matvec_dagger is not the adjoint of matvec;
 *   hermitian_err = |<u|H v> - <H u|v>|          ~0: H is Hermitian
 *                   (matvec may be used for both callbacks; a real z and a
 *                   Hermitian H also allow komega_cg_c);
 *   symmetric_err = |u^T H v - v^T H u|          ~0: H is complex symmetric
 *                   (komega_cocg needs no adjoint product).
 * Returns 0, or -1 if memory could not be allocated.
 */
static inline int komega_host_probe(long ndim, komega_host_matvec_fn matvec,
                                    komega_host_matvec_fn matvec_dagger, void *ctx,
                                    double *adjoint_err, double *hermitian_err,
                                    double *symmetric_err, double *scale) {
  size_t n = (size_t)(ndim > 0 ? ndim : 1);
  double _Complex *u = calloc(n, sizeof(*u)), *v = calloc(n, sizeof(*v));
  double _Complex *hu = calloc(n, sizeof(*hu)), *hv = calloc(n, sizeof(*hv));
  double _Complex *hdu = calloc(n, sizeof(*hdu));
  double _Complex uhv = 0.0, hduv = 0.0, huv = 0.0, ut_hv = 0.0, vt_hu = 0.0;
  uint64_t seed = UINT64_C(20240229);
  long i;
  if (!u || !v || !hu || !hv || !hdu) {
    free(u); free(v); free(hu); free(hv); free(hdu);
    return -1;
  }
  for (i = 0; i < ndim; i++) {
    u[i] = komega_host_rand_(&seed) + komega_host_rand_(&seed) * I;
    v[i] = komega_host_rand_(&seed) + komega_host_rand_(&seed) * I;
  }
  matvec(v, hv, ctx);
  matvec(u, hu, ctx);
  matvec_dagger(u, hdu, ctx);
  *scale = 0.0;
  for (i = 0; i < ndim; i++) {
    uhv += conj(u[i]) * hv[i];
    hduv += conj(hdu[i]) * v[i];
    huv += conj(hu[i]) * v[i];
    ut_hv += u[i] * hv[i];
    vt_hu += v[i] * hu[i];
    *scale += cabs(u[i]) * cabs(hv[i]);
  }
  *adjoint_err = cabs(uhv - hduv);
  *hermitian_err = cabs(uhv - huv);
  *symmetric_err = cabs(ut_hv - vt_hu);
  free(u); free(v); free(hu); free(hv); free(hdu);
  return 0;
}

/*
 * Independent reference for SMALL dimensions: builds the dense matrix
 * z - H column by column from the product itself and solves
 * (z - H) x = rhs by Gaussian elimination with partial pivoting.
 * g[i] = <l_i|x> through the same projection. Returns 0, -1 (memory) or
 * -2 (singular). Cost ndim^3 per shift: a check, not a method.
 */
static inline int komega_host_direct(long ndim, double _Complex z,
                                     komega_host_matvec_fn matvec,
                                     komega_host_project_fn project, void *ctx,
                                     const double _Complex *rhs, double _Complex *g) {
  size_t n = (size_t)ndim, i, j, k;
  double _Complex *a = calloc(n > 0 ? n * n : 1, sizeof(*a));
  double _Complex *e = calloc(n ? n : 1, sizeof(*e)), *he = calloc(n ? n : 1, sizeof(*he));
  double _Complex *x = calloc(n ? n : 1, sizeof(*x));
  int rc = 0;
  if (!a || !e || !he || !x) { rc = -1; goto done; }
  for (j = 0; j < n; j++) {
    for (i = 0; i < n; i++) e[i] = 0.0;
    e[j] = 1.0;
    matvec(e, he, ctx);
    for (i = 0; i < n; i++) a[i + n * j] = (i == j ? z : 0.0) - he[i];
  }
  for (i = 0; i < n; i++) x[i] = rhs[i];
  for (k = 0; k < n; k++) {
    size_t p = k;
    for (i = k + 1; i < n; i++)
      if (cabs(a[i + n * k]) > cabs(a[p + n * k])) p = i;
    if (cabs(a[p + n * k]) == 0.0) { rc = -2; goto done; }
    if (p != k) {
      double _Complex t;
      for (j = 0; j < n; j++) { t = a[k + n * j]; a[k + n * j] = a[p + n * j]; a[p + n * j] = t; }
      t = x[k]; x[k] = x[p]; x[p] = t;
    }
    for (i = k + 1; i < n; i++) {
      double _Complex f = a[i + n * k] / a[k + n * k];
      for (j = k; j < n; j++) a[i + n * j] -= f * a[k + n * j];
      x[i] -= f * x[k];
    }
  }
  for (k = n; k-- > 0;) {
    for (j = k + 1; j < n; j++) x[k] -= a[k + n * j] * x[j];
    x[k] /= a[k + n * k];
  }
  project(x, g, ctx);
done:
  free(a); free(e); free(he); free(x);
  return rc;
}

#endif /* KOMEGA_HOST_CHECKS_H */
