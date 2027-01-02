/*
 * ISSP Math Library - A library for solving linear systems in materials science
 * Copyright (C) 2016 Mitsuaki Kawamura
 *
 * Example of komega_ss_diagnose (libkomega_ss): how many states of an
 * excitation do the chosen operators see?
 *
 * Antiferromagnetic Heisenberg ring of 8 sites (S = 1/2, J = 1, total
 * Sz = 0; dimension 70). The excitation at E - E0 = 1.1923549 is doubly
 * degenerate. With the vectors Sz_i |ground state> for the sites i of a
 * selection, komega_bicg gives the response matrix
 *   g(a,b)(z) = <v_a| (z - (H - E0))^{-1} |v_b>
 * at the quadrature points of a circle around it, komega_ss_eig its poles,
 * and komega_ss_diagnose the sum of the residues of the copies of the pole
 * with its singular values and rank:
 *
 *   sites {0}     rank 1  (one vector sees one combination only)
 *   sites {0, 1}  rank 2  (both states)
 *   sites {0, 4}  rank 1  (two independent vectors, which see the same
 *                          combination of the two states)
 *
 * Each result is compared with a dense diagonalization (Jacobi rotations,
 * written out below: no library is involved in the reference).
 */
#include <complex.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include "komega_wrap.h"

/* [model] */
#define NSITE 8
#define NDIM 70            /* states with four up spins among eight */
#define NSEL 2             /* at most two sites in a selection */

static double ham[NDIM][NDIM];   /* H - E0 once the ground state is known */
static int basis[NDIM];          /* bit patterns of the basis states */

static void build_hamiltonian(void) {
  int index[1 << NSITE], s, i, k, n = 0;
  for (s = 0; s < (1 << NSITE); s++) {
    int up = 0;
    for (k = 0; k < NSITE; k++) up += (s >> k) & 1;
    index[s] = -1;
    if (up == NSITE / 2) { index[s] = n; basis[n++] = s; }
  }
  for (i = 0; i < NDIM; i++) {
    s = basis[i];
    for (k = 0; k < NSITE; k++) {
      int m = (k + 1) % NSITE;
      if (((s >> k) & 1) == ((s >> m) & 1)) {
        ham[i][i] += 0.25;
      } else {
        ham[i][i] -= 0.25;
        ham[index[s ^ (1 << k) ^ (1 << m)]][i] += 0.5;
      }
    }
  }
}

/* out = (H - E0) v; real symmetric, so it serves as the adjoint as well */
static void matvec(const double complex *v, double complex *out, void *ctx) {
  int i, j;
  (void)ctx;
  for (i = 0; i < NDIM; i++) {
    out[i] = 0.0;
    for (j = 0; j < NDIM; j++) out[i] += ham[i][j] * v[j];
  }
}

/* the vectors v_a = Sz_{site a} |ground state> of the current selection */
typedef struct { int nsel; double vec[NSEL][NDIM]; } selection_t;

/* r_l[a] = <v_a|v> */
static void project(const double complex *v, double complex *r_l, void *ctx) {
  const selection_t *sel = (const selection_t *)ctx;
  int a, i;
  for (a = 0; a < sel->nsel; a++) {
    r_l[a] = 0.0;
    for (i = 0; i < NDIM; i++) r_l[a] += sel->vec[a][i] * v[i];
  }
}
/* [model-end] */

/* Reference: all the eigenvalues and eigenvectors of a real symmetric matrix
 * by cyclic Jacobi rotations. a is overwritten; the columns of v are the
 * eigenvectors of the eigenvalues e. */
static void jacobi(double a[NDIM][NDIM], double v[NDIM][NDIM], double *e) {
  int i, j, k, sweep;
  for (i = 0; i < NDIM; i++)
    for (j = 0; j < NDIM; j++) v[i][j] = (i == j);
  for (sweep = 0; sweep < 100; sweep++) {
    double off = 0.0;
    for (i = 0; i < NDIM; i++)
      for (j = i + 1; j < NDIM; j++) off += a[i][j] * a[i][j];
    if (off < 1e-30) break;
    for (i = 0; i < NDIM; i++)
      for (j = i + 1; j < NDIM; j++) {
        double theta, t, c, s;
        if (a[i][j] == 0.0) continue;
        theta = (a[j][j] - a[i][i]) / (2.0 * a[i][j]);
        t = (theta >= 0.0 ? 1.0 : -1.0) / (fabs(theta) + sqrt(theta * theta + 1.0));
        c = 1.0 / sqrt(t * t + 1.0);
        s = t * c;
        for (k = 0; k < NDIM; k++) {           /* columns i and j */
          double x = a[k][i], y = a[k][j];
          a[k][i] = c * x - s * y;
          a[k][j] = s * x + c * y;
        }
        for (k = 0; k < NDIM; k++) {           /* rows i and j */
          double x = a[i][k], y = a[j][k];
          a[i][k] = c * x - s * y;
          a[j][k] = s * x + c * y;
        }
        for (k = 0; k < NDIM; k++) {
          double x = v[k][i], y = v[k][j];
          v[k][i] = c * x - s * y;
          v[k][j] = s * x + c * y;
        }
      }
  }
  for (i = 0; i < NDIM; i++) e[i] = a[i][i];
}

#define CENTER 1.19        /* the circle |E - E0 - 1.19| < 0.1 */
#define RADIUS 0.1
#define NQMAX 64
#define NMOMMAX 16

/* [response] */
/* g[a + nl*(b + nl*j)] = <v_a|(z_j - H + E0)^{-1}|v_b> at the nq quadrature
 * points: one solve for each right-hand side v_b, all the points at once */
static int response(selection_t *sel, int nq, double complex *g) {
  komega_bicg_problem p = {0};
  double complex z[NQMAX], rhs[NDIM], x[NSEL * NQMAX], center = CENTER;
  double radius = RADIUS;
  int nl = sel->nsel, a, b, i, j, code;

  komega_ss_points(&nq, &center, &radius, z);
  p.ndim = NDIM;
  p.nl = nl;
  p.nz = nq;
  p.z = z;
  p.itermax = 1000;
  p.threshold = 1e-13;
  p.matvec = matvec;
  p.matvec_dagger = matvec;
  p.project = project;
  p.ctx = sel;
  for (b = 0; b < nl; b++) {
    for (i = 0; i < NDIM; i++) rhs[i] = sel->vec[b][i];
    code = komega_bicg_solve(&p, rhs, x, NULL, NULL, NULL);
    if (code != KOMEGA_CONVERGED) {
      printf("komega_bicg: %s\n", komega_status_message(code));
      return 1;
    }
    for (j = 0; j < nq; j++)
      for (a = 0; a < nl; a++) g[a + nl * (b + nl * j)] = x[a + nl * j];
  }
  return 0;
}
/* [response-end] */

/* singular values of a real symmetric positive semi-definite 2 x 2 matrix
 * (or of the 1 x 1 matrix m[0] when n = 1), largest first */
static void sv_sym(int n, const double *m, double *s) {
  double tr, det, d;
  if (n == 1) { s[0] = fabs(m[0]); return; }
  tr = m[0] + m[3];
  det = m[0] * m[3] - m[1] * m[2];
  d = sqrt(fabs(0.25 * tr * tr - det));
  s[0] = 0.5 * tr + d;
  s[1] = s[0] > 0.0 ? det / s[0] : 0.0;
}

int main(void) {
  static double a[NDIM][NDIM], phi[NDIM][NDIM], energy[NDIM], ground[NDIM];
  static const int sites[3][NSEL] = {{0, 0}, {0, 1}, {0, 4}};
  static const int nsites[3] = {1, 2, 2}, rank_expected[3] = {1, 2, 1};
  double complex g[NSEL * NSEL * NQMAX], eig[NSEL * NMOMMAX];
  double complex weight[NSEL * NSEL * NSEL * NMOMMAX];
  double e0, e_ref = 0.0;
  int inside[NDIM], nin = 0, i, j, k, c, failed = 0;

  build_hamiltonian();
  for (i = 0; i < NDIM; i++)
    for (j = 0; j < NDIM; j++) a[i][j] = ham[i][j];
  jacobi(a, phi, energy);
  k = 0;
  for (i = 1; i < NDIM; i++) if (energy[i] < energy[k]) k = i;
  e0 = energy[k];
  for (i = 0; i < NDIM; i++) {
    ground[i] = phi[i][k];
    ham[i][i] -= e0;
  }
  for (i = 0; i < NDIM; i++)
    if (fabs(energy[i] - e0 - CENTER) < RADIUS) {
      inside[nin++] = i;
      e_ref += energy[i] - e0;
    }
  e_ref /= nin > 0 ? nin : 1;
  printf("dimension %d, E0 = %.10f, %d eigenvalues inside the circle at E - E0 = %.7f\n",
         NDIM, e0, nin, e_ref);

  printf("\n# sites  poles clusters rank  singular values of the summed residue"
         "  |R - R_ref|  rank of the input  weight in the circle / total\n");
  for (k = 0; k < 3; k++) {
    selection_t sel;
    double ref[NSEL * NSEL], gram[NSEL * NSEL], sgram[NSEL], err = 0.0, tr = 0.0, trg = 0.0;
    int nl = nsites[k], rank_in = 0, b;
    char label[32];

    sel.nsel = nl;
    for (c = 0; c < nl; c++)
      for (i = 0; i < NDIM; i++)
        sel.vec[c][i] = (((basis[i] >> sites[k][c]) & 1) - 0.5) * ground[i];

    /* [diagnose] */
    int nq = 32, nmom = 8, neig, status[2], ncl, dstatus[2];
    double complex center = CENTER, ceig[NSEL * NMOMMAX], cweight[NSEL * NSEL * NSEL * NMOMMAX];
    double radius = RADIUS, tol = 1e-12;
    double dist = 1e-6;      /* poles closer than this are one cluster */
    double rank_tol = 1e-6;  /* relative cut-off of the singular values */
    double sv[NSEL * NSEL * NMOMMAX], spread[NSEL * NMOMMAX], gap[NSEL * NMOMMAX];
    int member[NSEL * NMOMMAX], rank[NSEL * NMOMMAX];

    if (response(&sel, nq, g) != 0) return 1;
    komega_ss_eig(&nq, &nl, &center, &radius, g, &nmom, &tol, &neig, eig, weight, status);
    if (status[0] != 0) { printf("komega_ss_eig: status %d\n", status[0]); return 1; }
    komega_ss_diagnose(&nl, &neig, eig, weight, &dist, &rank_tol, &ncl, ceig, cweight,
                       member, sv, rank, spread, gap, dstatus);
    if (dstatus[0] != 0) { printf("komega_ss_diagnose: status %d\n", dstatus[0]); return 1; }
    /* [diagnose-end] */

    /* reference: R_ref(a,b) = sum over the states inside <v_a|phi><phi|v_b>,
     * and the Gram matrix <v_a|v_b> of the input */
    for (c = 0; c < nl; c++)
      for (b = 0; b < nl; b++) {
        ref[c + nl * b] = gram[c + nl * b] = 0.0;
        for (i = 0; i < NDIM; i++) gram[c + nl * b] += sel.vec[c][i] * sel.vec[b][i];
        for (j = 0; j < nin; j++) {
          double pa = 0.0, pb = 0.0;
          for (i = 0; i < NDIM; i++) {
            pa += phi[i][inside[j]] * sel.vec[c][i];
            pb += phi[i][inside[j]] * sel.vec[b][i];
          }
          ref[c + nl * b] += pa * pb;
        }
      }
    sv_sym(nl, gram, sgram);
    for (c = 0; c < nl; c++) {
      if (sgram[c] > rank_tol * sgram[0]) rank_in++;
      trg += gram[c + nl * c];
    }
    for (c = 0; c < ncl; c++)
      for (b = 0; b < nl; b++) tr += creal(cweight[b + nl * (b + nl * c)]);
    if (ncl == 1) {
      for (i = 0; i < nl * nl; i++) {
        double d = cabs(cweight[i] - ref[i]);
        if (!(d <= err)) err = d;
      }
    } else {
      err = NAN;
    }
    if (nl > 1) snprintf(label, sizeof(label), "{%d,%d}", sites[k][0], sites[k][1]);
    else snprintf(label, sizeof(label), "{%d}", sites[k][0]);
    printf("%-8s %5d %8d %4d  %.6e", label, neig, ncl, ncl > 0 ? rank[0] : -1,
           ncl > 0 ? sv[0] : 0.0);
    if (nl > 1) printf(" %.6e", ncl > 0 ? sv[1] : 0.0);
    else printf("             ");
    printf(" %12.1e %10d %22.6f\n", err, rank_in, tr / trg);
    if (!(ncl == 1 && rank[0] == rank_expected[k] && err < 1e-8 && dstatus[1] == 0 &&
          cabs(ceig[0] - e_ref) < 1e-8))
      failed = 1;
  }

  /* [sensitivity] */
  /* Position and total weight of the cluster for the sites {0, 1} against the
   * number of quadrature points, the number of moments and the cut-off tol
   * of komega_ss_eig */
  {
    static const int nqs[7] = {8, 8, 16, 32, 64, 32, 32}, nmoms[7] = {2, 4, 4, 8, 16, 8, 8};
    static const double tols[7] = {1e-12, 1e-12, 1e-12, 1e-12, 1e-12, 1e-6, 1e-2};
    selection_t sel;
    double tr_ref = 0.0;

    sel.nsel = 2;
    for (c = 0; c < 2; c++)
      for (i = 0; i < NDIM; i++)
        sel.vec[c][i] = (((basis[i] >> c) & 1) - 0.5) * ground[i];
    for (j = 0; j < nin; j++)
      for (c = 0; c < 2; c++) {
        double pa = 0.0;
        for (i = 0; i < NDIM; i++) pa += phi[i][inside[j]] * sel.vec[c][i];
        tr_ref += pa * pa;
      }
    printf("\n# sites {0,1}:  nq nmom    tol  Hankel rank  poles  rank"
           "   |E - E_ref|   |tr R - tr R_ref|\n");
    for (k = 0; k < 7; k++) {
      int nq = nqs[k], nmom = nmoms[k], nl = 2, neig, status[2], ncl, dstatus[2];
      double complex center = CENTER, ceig[NSEL * NMOMMAX], cweight[NSEL * NSEL * NSEL * NMOMMAX];
      double radius = RADIUS, tol = tols[k], dist = 1e-6, rank_tol = 1e-6;
      double sv[NSEL * NSEL * NMOMMAX], spread[NSEL * NMOMMAX], gap[NSEL * NMOMMAX];
      int member[NSEL * NMOMMAX], rank[NSEL * NMOMMAX];

      if (response(&sel, nq, g) != 0) return 1;
      komega_ss_eig(&nq, &nl, &center, &radius, g, &nmom, &tol, &neig, eig, weight, status);
      komega_ss_diagnose(&nl, &neig, eig, weight, &dist, &rank_tol, &ncl, ceig, cweight,
                         member, sv, rank, spread, gap, dstatus);
      if (status[0] != 0 || dstatus[0] != 0) return 1;
      if (ncl == 1)
        printf("%17d %4d %6.0e %12d %6d %5d %13.1e %19.1e\n", nq, nmom, tol, status[1],
               neig, rank[0], cabs(ceig[0] - e_ref),
               cabs(cweight[0] + cweight[3] - tr_ref));
      else
        printf("%17d %4d %6.0e %12d %6d   (%d clusters)\n", nq, nmom, tol, status[1],
               neig, ncl);
    }
  }
  /* [sensitivity-end] */

  if (failed) {
    printf("FAILED: a rank, a position or a summed residue differs from the reference\n");
    return 1;
  }
  printf("OK\n");
  return 0;
}
