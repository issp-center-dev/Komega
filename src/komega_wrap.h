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
 * komega_wrap.h - convenience layer for C / C++ callers of the shifted BiCG
 * solver (komega_bicg_*).
 *
 * Everything here is "static inline" and only calls the functions declared in
 * komega.h, so there is nothing extra to link.  It provides
 *
 *   - names and messages for the termination codes (status[1]),
 *   - komega_bicg_solve():  the whole init / update / finalize loop driven by
 *     callbacks, with a "long" dimension that is range-checked, a non-finite
 *     guard, and restart data handled for any nl,
 *   - komega_bicg_recalc(): the solution at (new) shifts from saved restart
 *     data, without any matrix-vector product,
 *   - komega_bicg_set_comm(): takes an MPI_Comm (only when <mpi.h> has been
 *     included before this header).
 *
 * The library keeps its state in global variables shared by all four solvers
 * (cg_r, cg_c, cocg, bicg): only one solve of any kind can be active at a
 * time, and the callbacks must not call any komega_* routine.
 */

#ifndef KOMEGA_WRAP_H
#define KOMEGA_WRAP_H

#include <limits.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include "komega.h"

#ifdef __cplusplus
extern "C" {
#endif

/* Termination codes. 0-5 are status[1] of komega_*_update / komega_*_restart;
 * the negative ones are produced by this wrapper only. */
enum komega_code {
  KOMEGA_ERR_NOMEM = -2,         /* memory allocation failed */
  KOMEGA_ERR_ARG = -1,           /* invalid argument; the library was not called */
  KOMEGA_CONVERGED = 0,          /* residual of the seed equation < threshold */
  KOMEGA_ITERMAX = 1,            /* not converged within itermax iterations */
  KOMEGA_ALPHA_DIVERGED = 2,     /* breakdown: alpha diverged */
  KOMEGA_PI_SEED_ZERO = 3,       /* breakdown: pi of the seed became zero */
  KOMEGA_SHADOW_ORTHOGONAL = 4,  /* breakdown: residual orthogonal to shadow residual */
  KOMEGA_NONFINITE = 5           /* NaN or Inf appeared in the iteration */
};

static inline const char *komega_status_message(int code) {
  switch (code) {
    case KOMEGA_ERR_NOMEM: return "memory allocation failed";
    case KOMEGA_ERR_ARG: return "invalid argument";
    case KOMEGA_CONVERGED: return "converged";
    case KOMEGA_ITERMAX: return "not converged within the maximum number of iterations";
    case KOMEGA_ALPHA_DIVERGED: return "breakdown: alpha diverged";
    case KOMEGA_PI_SEED_ZERO: return "breakdown: pi of the seed equation became zero";
    case KOMEGA_SHADOW_ORTHOGONAL:
      return "breakdown: residual orthogonal to the shadow residual";
    case KOMEGA_NONFINITE: return "NaN or Inf appeared in the iteration";
    default: return "unknown status code";
  }
}

/* out = H v (matvec) or out = H^dagger v (matvec_dagger); unshifted products.
 * With MPI, v and out are the local parts of the distributed vectors. */
typedef void (*komega_matvec_fn)(const double _Complex *v, double _Complex *out,
                                 void *ctx);
/* r_l[0..nl-1] = projection of v onto the nl "left" vectors, r_l[i] = <l_i|v>.
 * With MPI this must be the globally reduced value. */
typedef void (*komega_project_fn)(const double _Complex *v, double _Complex *r_l,
                                  void *ctx);

/* Problem description. Initialize with "= {0}" and fill in the members. */
typedef struct {
  long ndim;                 /* (local) dimension of the vectors; must fit in int */
  int nl;                    /* dimension of the projected solution */
  int nz;                    /* number of shifts */
  const double _Complex *z;  /* shifts z[0..nz-1] */
  int itermax;               /* number of iterations allowed in this call (>= 1) */
  double threshold;          /* convergence threshold for the residual 2-norm */
  komega_matvec_fn matvec;         /* H v */
  komega_matvec_fn matvec_dagger;  /* H^dagger v; the same as matvec only for Hermitian H */
  komega_project_fn project; /* NULL: the first nl components (not with has_comm) */
  void *ctx;                 /* passed to the callbacks */
  int has_comm;              /* non-zero: pass comm to the library */
  int comm;                  /* Fortran communicator handle, MPI_Comm_c2f(comm) */
} komega_bicg_problem;

#ifdef MPI_VERSION
/* Available when <mpi.h> is included before this header. */
static inline void komega_bicg_set_comm(komega_bicg_problem *p, MPI_Comm comm) {
  p->has_comm = 1;
  p->comm = (int)MPI_Comm_c2f(comm);
}
#endif

/* Restart data. Initialize with "= {0}"; release with komega_bicg_state_free().
 * The array sizes are given so that the data can be written to / read from a
 * file by the caller (allocate with komega_bicg_state_alloc() before reading). */
typedef struct {
  long ndim;
  int nl;
  int iter;                 /* number of iterations done so far */
  double _Complex z_seed;
  double _Complex *alpha;   /* [iter] */
  double _Complex *beta;    /* [iter] */
  double _Complex *r_l;     /* [nl * iter], r_l[i + nl * (it - 1)] */
  double _Complex *v2;      /* [ndim] residual */
  double _Complex *v12;     /* [ndim] previous residual */
  double _Complex *v4;      /* [ndim] shadow residual */
  double _Complex *v14;     /* [ndim] previous shadow residual */
} komega_bicg_state;

static inline void komega_bicg_state_free(komega_bicg_state *s) {
  if (s == NULL) return;
  free(s->alpha); free(s->beta); free(s->r_l);
  free(s->v2); free(s->v12); free(s->v4); free(s->v14);
  memset(s, 0, sizeof(*s));
}

static inline double _Complex *komega_zalloc_(size_t n) {
  /* never ask for 0 bytes, so that NULL always means failure */
  return (double _Complex *)calloc(n > 0 ? n : 1, sizeof(double _Complex));
}

/* (Re)allocate the arrays of *s for the given sizes. Previous contents are lost. */
static inline int komega_bicg_state_alloc(komega_bicg_state *s, long ndim, int nl,
                                          int iter) {
  if (s == NULL || ndim < 0 || ndim > INT_MAX || nl < 0 || iter < 0)
    return KOMEGA_ERR_ARG;
  /* nl * iter elements must be representable (matters where size_t is 32 bit) */
  if (iter > 0 && (size_t)nl > SIZE_MAX / sizeof(double _Complex) / (size_t)iter)
    return KOMEGA_ERR_NOMEM;
  komega_bicg_state_free(s);
  s->alpha = komega_zalloc_((size_t)iter);
  s->beta = komega_zalloc_((size_t)iter);
  s->r_l = komega_zalloc_((size_t)nl * (size_t)iter);
  s->v2 = komega_zalloc_((size_t)ndim);
  s->v12 = komega_zalloc_((size_t)ndim);
  s->v4 = komega_zalloc_((size_t)ndim);
  s->v14 = komega_zalloc_((size_t)ndim);
  if (!s->alpha || !s->beta || !s->r_l || !s->v2 || !s->v12 || !s->v4 || !s->v14) {
    komega_bicg_state_free(s);
    return KOMEGA_ERR_NOMEM;
  }
  s->ndim = ndim;
  s->nl = nl;
  s->iter = iter;
  return KOMEGA_CONVERGED;
}

/* 1 if all n complex numbers are finite. (v - v is NaN for NaN and Inf.) */
static inline int komega_all_finite_(const double _Complex *a, size_t n) {
  const double *d = (const double *)a;
  size_t i;
  for (i = 0; i < 2 * n; i++)
    if (!(d[i] - d[i] == 0.0)) return 0;
  return 1;
}

/* Checks which give the same answer on every process of an MPI program. */
static inline int komega_bicg_check_(const komega_bicg_problem *p) {
  if (p == NULL || p->z == NULL) return KOMEGA_ERR_ARG;
  if (p->nl < 1 || p->nz < 1) return KOMEGA_ERR_ARG;
  /* The default projection takes local components; with MPI the projection
   * must be reduced over the processes by the caller. */
  if (p->has_comm && p->project == NULL) return KOMEGA_ERR_ARG;
  return KOMEGA_CONVERGED;
}

/* 1 if *s holds restart data (all arrays present) for this ndim and nl. */
static inline int komega_bicg_state_ok_(const komega_bicg_state *s, long ndim,
                                        int nl) {
  return s != NULL && s->iter >= 1 && s->ndim == ndim && s->nl == nl &&
         s->alpha && s->beta && s->r_l && s->v2 && s->v12 && s->v4 && s->v14;
}

/* The smallest value of "code" over the processes, so that all of them leave
 * (or enter) the solver together: local dimensions and allocations can fail
 * on one process only, and the others would wait forever in a reduction.
 * Without <mpi.h>, or without a communicator, this is the identity. */
static inline int komega_agree_(const komega_bicg_problem *p, int code) {
#ifdef MPI_VERSION
  if (p->has_comm) {
    int all = code;
    MPI_Allreduce(&code, &all, 1, MPI_INT, MPI_MIN, MPI_Comm_f2c((MPI_Fint)p->comm));
    return all;
  }
#else
  (void)p;
#endif
  return code;
}

/*
 * Solve (z_k - H) x_k = rhs for all shifts with the shifted BiCG method and
 * return the projected solutions x[i + nl * k] = <l_i|x_k>.
 *
 *   p        : problem description (see above).
 *   rhs      : right-hand side [ndim]; not used (may be NULL) when resuming.
 *   x        : output [nl * nz].
 *   state    : NULL, or restart data.
 *              On entry, state->iter > 0 resumes that run: p->itermax then
 *              counts the additional iterations, and nl, ndim and the
 *              projection must be those of the original run (the shifts may
 *              differ).
 *              On return with KOMEGA_CONVERGED or KOMEGA_ITERMAX it holds the
 *              data to resume from; with any other code it is left unchanged.
 *   residual : NULL, or output [nz]: estimated residual 2-norm of each shift.
 *   iter     : NULL, or output: total number of iterations (including those
 *              of the resumed run).
 *
 * Returns an enum komega_code value.
 */
static inline int komega_bicg_solve(const komega_bicg_problem *p,
                                    const double _Complex *rhs, double _Complex *x,
                                    komega_bicg_state *state, double *residual,
                                    int *iter) {
  int resume = (state != NULL && state->iter > 0);
  int ndim, nl, nz, itermax, status[3] = {0, 0, 0}, code, niter = 0;
  double threshold;
  double _Complex *v2, *v12, *v4, *v14, *r_l;
  int *comm;
  size_t n;

  if (iter != NULL) *iter = 0;
  if (komega_bicg_check_(p) != KOMEGA_CONVERGED) return KOMEGA_ERR_ARG;
  if (x == NULL || p->matvec == NULL || p->matvec_dagger == NULL) return KOMEGA_ERR_ARG;
  if (p->itermax < 1) return KOMEGA_ERR_ARG;

  /* From here on the checks depend on local data (dimension, state, memory):
   * collect the result and let all processes agree before going on. */
  code = KOMEGA_CONVERGED;
  v2 = v12 = v4 = v14 = r_l = NULL;
  if (p->ndim < 0 || p->ndim > INT_MAX) code = KOMEGA_ERR_ARG;
  else if (p->project == NULL && (long)p->nl > p->ndim) code = KOMEGA_ERR_ARG;
  else if (resume && (!komega_bicg_state_ok_(state, p->ndim, p->nl) ||
                      p->itermax > INT_MAX - state->iter)) code = KOMEGA_ERR_ARG;
  else if (!resume && rhs == NULL) code = KOMEGA_ERR_ARG;

  ndim = (int)p->ndim;
  nl = p->nl;
  nz = p->nz;
  n = (size_t)(code == KOMEGA_CONVERGED ? ndim : 0);
  threshold = p->threshold;
  /* The library declares its arguments INTENT(IN) but the prototypes are not
   * const-qualified. */
  comm = p->has_comm ? (int *)&p->comm : NULL;

  if (code == KOMEGA_CONVERGED) {
    v2 = komega_zalloc_(n);
    v12 = komega_zalloc_(n);
    v4 = komega_zalloc_(n);
    v14 = komega_zalloc_(n);
    r_l = komega_zalloc_((size_t)nl);
    if (!v2 || !v12 || !v4 || !v14 || !r_l) code = KOMEGA_ERR_NOMEM;
  }
  code = komega_agree_(p, code);
  if (code != KOMEGA_CONVERGED) {
    free(v2); free(v12); free(v4); free(v14); free(r_l);
    return code;
  }

  if (resume) {
    int iter_old = state->iter;
    double _Complex z_seed = state->z_seed;
    itermax = iter_old + p->itermax;
    memcpy(v2, state->v2, n * sizeof(*v2));
    memcpy(v12, state->v12, n * sizeof(*v12));
    memcpy(v4, state->v4, n * sizeof(*v4));
    memcpy(v14, state->v14, n * sizeof(*v14));
    komega_bicg_restart(&ndim, &nl, &nz, x, (double _Complex *)p->z, &itermax,
                        &threshold, status, &iter_old, v2, v12, v4, v14,
                        state->alpha, state->beta, &z_seed, state->r_l, comm);
  } else {
    itermax = p->itermax;
    memcpy(v2, rhs, n * sizeof(*v2));
    /* Shadow residual = rhs, so that rho = <rhs|rhs> is non-zero. */
    memcpy(v4, rhs, n * sizeof(*v4));
    komega_bicg_init(&ndim, &nl, &nz, x, (double _Complex *)p->z, &itermax,
                     &threshold, comm);
  }

  code = -100; /* not decided yet */
  while (status[0] >= 0) {
    if (p->project != NULL)
      p->project(v2, r_l, p->ctx);
    else
      memcpy(r_l, v2, (size_t)nl * sizeof(*r_l));
    /* The library checks this too; stopping here also saves the two
     * matrix-vector products. */
    if (!komega_all_finite_(r_l, (size_t)nl)) {
      code = KOMEGA_NONFINITE;
      break;
    }
    p->matvec(v2, v12, p->ctx);
    p->matvec_dagger(v4, v14, p->ctx);
    komega_bicg_update(v12, v2, v14, v4, x, r_l, status);
  }
  niter = abs(status[0]);
  if (code == -100) code = status[1];
  if (code == KOMEGA_CONVERGED &&
      !komega_all_finite_(x, (size_t)nl * (size_t)nz))
    code = KOMEGA_NONFINITE;

  if (residual != NULL) komega_bicg_getresidual(residual);

  if (state != NULL && niter > 0 &&
      (code == KOMEGA_CONVERGED || code == KOMEGA_ITERMAX)) {
    int rc = komega_bicg_state_alloc(state, p->ndim, nl, niter);
    if (rc == KOMEGA_CONVERGED) {
      komega_bicg_getcoef(state->alpha, state->beta, &state->z_seed, state->r_l);
      komega_bicg_getvec(state->v12, state->v14);
      memcpy(state->v2, v2, n * sizeof(*v2));
      memcpy(state->v4, v4, n * sizeof(*v4));
    } else {
      code = rc;
    }
  }

  komega_bicg_finalize();
  free(v2); free(v12); free(v4); free(v14); free(r_l);
  if (iter != NULL) *iter = niter;
  return code;
}

/*
 * Recompute the projected solutions at the shifts p->z from saved restart data,
 * without any matrix-vector product. Only ndim, nl, nz, z, threshold and the
 * communicator of *p are used; ndim and nl must be those of the saved run.
 *
 * The saved history is not extended, so new shifts that need more iterations
 * than were saved give KOMEGA_ITERMAX (x then holds the unconverged values).
 * "residual" (NULL or [nz]) receives the estimated residual norms.
 */
static inline int komega_bicg_recalc(const komega_bicg_problem *p,
                                     const komega_bicg_state *state,
                                     double _Complex *x, double *residual) {
  int ndim, nl, nz, itermax = 0, iter_old, status[3] = {0, 0, 0}, code, iz;
  double threshold, *res;
  double _Complex z_seed, *v2, *v12, *v4, *v14;
  int *comm;
  size_t n;

  if (p == NULL || p->z == NULL || p->nl < 1 || p->nz < 1 || x == NULL)
    return KOMEGA_ERR_ARG;

  /* Local checks and allocations; all processes agree before going on. */
  code = KOMEGA_CONVERGED;
  v2 = v12 = v4 = v14 = NULL;
  res = NULL;
  if (p->ndim < 0 || p->ndim > INT_MAX ||
      !komega_bicg_state_ok_(state, p->ndim, p->nl)) code = KOMEGA_ERR_ARG;

  ndim = (int)p->ndim;
  nl = p->nl;
  nz = p->nz;
  n = (size_t)(code == KOMEGA_CONVERGED ? ndim : 0);
  threshold = p->threshold;
  comm = p->has_comm ? (int *)&p->comm : NULL;

  /* komega_bicg_restart overwrites its vector arguments. */
  if (code == KOMEGA_CONVERGED) {
    v2 = komega_zalloc_(n);
    v12 = komega_zalloc_(n);
    v4 = komega_zalloc_(n);
    v14 = komega_zalloc_(n);
    res = (double *)calloc((size_t)nz, sizeof(double));
    if (!v2 || !v12 || !v4 || !v14 || !res) code = KOMEGA_ERR_NOMEM;
  }
  code = komega_agree_(p, code);
  if (code != KOMEGA_CONVERGED) {
    free(v2); free(v12); free(v4); free(v14); free(res);
    return code;
  }
  iter_old = state->iter;
  z_seed = state->z_seed;
  memcpy(v2, state->v2, n * sizeof(*v2));
  memcpy(v12, state->v12, n * sizeof(*v12));
  memcpy(v4, state->v4, n * sizeof(*v4));
  memcpy(v14, state->v14, n * sizeof(*v14));

  komega_bicg_restart(&ndim, &nl, &nz, x, (double _Complex *)p->z, &itermax,
                      &threshold, status, &iter_old, v2, v12, v4, v14,
                      state->alpha, state->beta, &z_seed, state->r_l, comm);
  komega_bicg_getresidual(res);
  komega_bicg_finalize();

  /* A positive status[0] means "more iterations needed", which recalc cannot
   * do; a breakdown code is passed through. */
  code = status[1];
  if (code == KOMEGA_CONVERGED) {
    if (!komega_all_finite_(x, (size_t)nl * (size_t)nz)) {
      code = KOMEGA_NONFINITE;
    } else {
      for (iz = 0; iz < nz; iz++) {
        if (!(res[iz] - res[iz] == 0.0)) { code = KOMEGA_NONFINITE; break; }
        if (!(res[iz] < threshold)) code = KOMEGA_ITERMAX;
      }
    }
  }
  if (residual != NULL) memcpy(residual, res, (size_t)nz * sizeof(double));
  free(v2); free(v12); free(v4); free(v14); free(res);
  return code;
}

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* KOMEGA_WRAP_H */
