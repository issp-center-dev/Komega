/*
ISSP Math Library - A library for solving linear systems in materials science
Copyright (C) 2016 Mitsuaki Kawamura

This library is free software; you can redistribute it and/or
modify it under the terms of the GNU Lesser General Public
License as published by the Free Software Foundation; either
version 2.1 of the License, or (at your option) any later version.

This library is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU
Lesser General Public License for more details.
You should have received a copy of the GNU Lesser General Public
License along with this library; if not, write to the Free Software
Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA 02111-1307 USA

For more details, See 'COPYING.LESSER' in the root directory of this library.
*/
/*
 * state_exp.c - experiments on the solver state of Komega 3.0.0, for the design
 * note "State of the solvers" (doc/en/development/solver_state.rst).
 *
 * Each case runs in its own process: ./state_exp <case>. Several of them end
 * with a run-time error of the Fortran library on purpose (that is the
 * observation), so that this program is not part of "make check".
 * run_experiments.sh builds it and runs all the cases.
 */
#include <complex.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "komega_wrap.h"
#include "komega_expm_wrap.h"

#define N 6
typedef struct { double shift; int nested; int poison_at; int count; } model;

/* open chain, hopping -1, on-site "shift" */
static void matvec(const double _Complex *v, double _Complex *out, void *ctx) {
  model *m = (model *)ctx;
  for (int i = 0; i < N; i++) {
    out[i] = m->shift * v[i];
    if (i > 0) out[i] -= v[i - 1];
    if (i < N - 1) out[i] -= v[i + 1];
  }
  m->count++;
  if (m->poison_at > 0 && m->count == m->poison_at) out[0] = NAN;
}

static int solve_one(model *m, double _Complex *g) {
  double _Complex z[2] = {0.3 + 0.5 * I, -0.7 + 0.5 * I}, rhs[N] = {1.0};
  komega_bicg_problem p = {0};
  p.ndim = N; p.nl = 1; p.nz = 2; p.z = z; p.itermax = 50; p.threshold = 1e-12;
  p.matvec = matvec; p.matvec_dagger = matvec; p.ctx = m;
  return komega_bicg_solve(&p, rhs, g, NULL, NULL, NULL);
}

/* G_00(z) = [(z - H)^{-1}]_00 by Gaussian elimination (independent reference) */
static double _Complex direct_g00(double shift, double _Complex z) {
  double _Complex a[N][N + 1];
  for (int i = 0; i < N; i++) {
    for (int j = 0; j <= N; j++) a[i][j] = 0.0;
    a[i][i] = z - shift;
    if (i > 0) a[i][i - 1] = 1.0;
    if (i < N - 1) a[i][i + 1] = 1.0;
  }
  a[0][N] = 1.0;
  for (int k = 0; k < N; k++) {
    int piv = k;
    for (int i = k + 1; i < N; i++) if (cabs(a[i][k]) > cabs(a[piv][k])) piv = i;
    for (int j = 0; j <= N; j++) { double _Complex t = a[k][j]; a[k][j] = a[piv][j]; a[piv][j] = t; }
    for (int i = k + 1; i < N; i++) {
      double _Complex f = a[i][k] / a[k][k];
      for (int j = k; j <= N; j++) a[i][j] -= f * a[k][j];
    }
  }
  for (int k = N - 1; k >= 0; k--) {
    for (int j = k + 1; j < N; j++) a[k][N] -= a[k][j] * a[j][N];
    a[k][N] /= a[k][k];
  }
  return a[0][N];
}

/* matvec which starts a second solve of another problem inside the first */
static void matvec_nested(const double _Complex *v, double _Complex *out, void *ctx) {
  model *m = (model *)ctx;
  if (m->nested == 1) {
    model other = {2.0, 0, 0, 0};
    double _Complex g[2];
    m->nested = 2;
    fprintf(stderr, "starting the inner solve\n");
    solve_one(&other, g);
    fprintf(stderr, "inner solve returned\n");
  }
  matvec(v, out, ctx);
}

int main(int argc, char **argv) {
  const char *c = argc > 1 ? argv[1] : "";
  int ndim = N, nl = 1, nz = 2, itermax = 50, status[3];
  double thr = 1e-12;
  double _Complex z[2] = {0.3 + 0.5 * I, -0.7 + 0.5 * I}, x[2], x2[2];
  double zr[2] = {-3.0, -4.0}, xr[2];

  if (!strcmp(c, "twice")) {                 /* second init of the same solver */
    komega_bicg_init(&ndim, &nl, &nz, x, z, &itermax, &thr, NULL);
    fprintf(stderr, "first init done\n");
    komega_bicg_init(&ndim, &nl, &nz, x2, z, &itermax, &thr, NULL);
    fprintf(stderr, "second init done\n");
  } else if (!strcmp(c, "bicg_cocg")) {      /* two complex solvers share komega_vals_c */
    komega_bicg_init(&ndim, &nl, &nz, x, z, &itermax, &thr, NULL);
    fprintf(stderr, "bicg init done\n");
    komega_cocg_init(&ndim, &nl, &nz, x2, z, &itermax, &thr, NULL);
    fprintf(stderr, "cocg init done\n");
  } else if (!strcmp(c, "cgr_bicg")) {       /* real and complex share komega_parameter */
    komega_cg_r_init(&ndim, &nl, &nz, xr, zr, &itermax, &thr, NULL);
    fprintf(stderr, "cg_r init done\n");
    komega_bicg_init(&ndim, &nl, &nz, x, z, &itermax, &thr, NULL);
    fprintf(stderr, "bicg init done\n");
  } else if (!strcmp(c, "bicg_block")) {     /* block solver refuses with status 7 */
    int nrhs = 1;
    double _Complex v2[N] = {1.0}, v4[N] = {1.0};
    komega_bicg_init(&ndim, &nl, &nz, x, z, &itermax, &thr, NULL);
    komega_bbicg_init(&ndim, &nrhs, &nl, &nz, x2, z, &itermax, &thr, v2, v4, status, NULL);
    printf("bbicg_init while bicg is active: status = %d %d %d\n", status[0], status[1], status[2]);
    komega_bicg_finalize();
    komega_bbicg_init(&ndim, &nrhs, &nl, &nz, x2, z, &itermax, &thr, v2, v4, status, NULL);
    printf("bbicg_init after bicg_finalize:  status = %d %d %d\n", status[0], status[1], status[2]);
    fflush(stdout);
    komega_bicg_init(&ndim, &nl, &nz, x, z, &itermax, &thr, NULL);
    fprintf(stderr, "bicg init while block is active done\n");
  } else if (!strcmp(c, "finalize_only")) {  /* finalize without init */
    komega_bicg_finalize();
    fprintf(stderr, "finalize without init done\n");
  } else if (!strcmp(c, "nested")) {         /* a second solve inside the callback */
    model m = {0.0, 1, 0, 0};
    double _Complex rhs[N] = {1.0};
    komega_bicg_problem p = {0};
    p.ndim = N; p.nl = 1; p.nz = 2; p.z = z; p.itermax = 50; p.threshold = 1e-12;
    p.matvec = matvec_nested; p.matvec_dagger = matvec; p.ctx = &m;
    int code = komega_bicg_solve(&p, rhs, x, NULL, NULL, NULL);
    fprintf(stderr, "outer solve returned %d\n", code);
  } else if (!strcmp(c, "fail_then_solve")) { /* a failed solve, then another problem */
    model bad = {0.0, 0, 3, 0}, good = {2.0, 0, 0, 0};
    int c1 = solve_one(&bad, x);
    int c2 = solve_one(&good, x2);
    printf("failed solve: code %d (%s), x = %g %g\n", c1, komega_status_message(c1), creal(x[0]), cimag(x[0]));
    printf("next solve:   code %d (%s), G_00 = %.12f %+.12f i\n", c2, komega_status_message(c2), creal(x2[0]), cimag(x2[0]));
    printf("difference from the direct solution: %.3e\n",
           cabs(x2[0] - direct_g00(2.0, z[0])) + cabs(x2[1] - direct_g00(2.0, z[1])));
  } else if (!strcmp(c, "fail_lowlevel")) {  /* low level: failure without finalize, then init */
    double _Complex v2[N] = {1.0}, v4[N] = {1.0}, v12[N], v14[N], r_l[1];
    model m = {0.0, 0, 0, 0};
    komega_bicg_init(&ndim, &nl, &nz, x, z, &itermax, &thr, NULL);
    r_l[0] = v2[0]; matvec(v2, v12, &m); matvec(v4, v14, &m);
    v12[0] = NAN;
    komega_bicg_update(v12, v2, v14, v4, x, r_l, status);
    fprintf(stderr, "update with NaN: status = %d %d %d\n", status[0], status[1], status[2]);
    komega_bicg_init(&ndim, &nl, &nz, x2, z, &itermax, &thr, NULL);
    fprintf(stderr, "init after the failure (no finalize) done\n");
  } else if (!strcmp(c, "with_kpm_expm")) {  /* KPM and expm while BiCG is active */
    model m = {0.0, 0, 0, 0};
    double _Complex v2[N] = {1.0}, v4[N] = {1.0}, v12[N], v14[N], r_l[1];
    double _Complex ref[2];
    model m0 = {0.0, 0, 0, 0};
    solve_one(&m0, ref);
    komega_bicg_init(&ndim, &nl, &nz, x, z, &itermax, &thr, NULL);
    status[0] = 0;
    int it = 0;
    while (status[0] >= 0) {
      r_l[0] = v2[0]; matvec(v2, v12, &m); matvec(v4, v14, &m);
      komega_bicg_update(v12, v2, v14, v4, x, r_l, status);
      if (++it == 2) {
        /* in the middle of the BiCG run: one KPM run and one time evolution */
        int nmom = 8, idouble = 0, ks[3];
        double emin = -2.5, emax = 2.5, margin = 0.05;
        double _Complex kv2[N] = {1.0}, kv12[N], kvl[1], mu[8];
        model mk = {0.0, 0, 0, 0};
        komega_kpm_init(&ndim, &nl, &nmom, &emin, &emax, &margin, &idouble, kv2, ks, NULL);
        while (ks[0] >= 0) {
          kvl[0] = kv2[0]; matvec(kv2, kv12, &mk);
          komega_kpm_update(kv12, kv2, kvl, mu, ks);
        }
        komega_kpm_finalize();
        printf("KPM inside BiCG: status %d %d, mu_0 = %g, mu_2 = %g\n", ks[0], ks[1], creal(mu[0]), creal(mu[2]));
        double _Complex psi[N] = {1.0};
        model me = {0.0, 0, 0, 0};
        komega_expm_problem ep = {0};
        komega_expm_result er = {0};
        ep.ndim = N; ep.matvec = (komega_expm_matvec_fn)matvec; ep.ctx = &me;
        ep.mmax = N; ep.itermax = 200; ep.tol = 1e-12;
        int ec = komega_expm_apply(&ep, -0.5 * I, psi, &er);
        double nrm = 0; for (int i = 0; i < N; i++) nrm += creal(psi[i] * conj(psi[i]));
        printf("expm inside BiCG: code %d, |psi|^2 = %.14f\n", ec, nrm);
      }
    }
    komega_bicg_finalize();
    printf("BiCG interleaved: status %d %d, G_00 = %.12f %+.12f i\n", status[0], status[1], creal(x[0]), cimag(x[0]));
    printf("BiCG alone:                     G_00 = %.12f %+.12f i\n", creal(ref[0]), cimag(ref[0]));
    printf("difference = %.3e\n", cabs(x[0] - ref[0]) + cabs(x[1] - ref[1]));
    printf("difference from the direct solution: %.3e\n",
           cabs(x[0] - direct_g00(0.0, z[0])) + cabs(x[1] - direct_g00(0.0, z[1])));
  } else {
    fprintf(stderr, "unknown case\n");
    return 2;
  }
  return 0;
}
