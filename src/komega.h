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

For more details, See ‘COPYING.LESSER’ in the root directory of this library.
*/

#include <complex.h>
#pragma once

#ifdef __cplusplus
extern "C" {
#endif

/* status[3] of *_update and *_restart:
 *   status[0]: number of iterations; negative when the iteration must stop.
 *   status[1]: 0 converged (or to be continued), 1 itermax reached,
 *              2 alpha diverged, 3 pi_seed became zero,
 *              4 residual orthogonal to the shadow residual (cocg, bicg),
 *              5 NaN or Inf appeared.
 *   status[2]: index of the seed shift.
 * *_restart with 0 < itermax < iter_old regards iter_old as the limit. */

void komega_bicg_init(int *ndim, int *nl, int *nz, double _Complex *x,
                      double _Complex *z, int *itermax, double *threshold, int *comm);
void komega_cocg_init(int *ndim, int *nl, int *nz, double _Complex *x,
                      double _Complex *z, int *itermax, double *threshold, int *comm);
void komega_cg_c_init(int *ndim, int *nl, int *nz, double _Complex *x,
                      double *z, int *itermax, double *threshold, int *comm);
void komega_cg_r_init(int *ndim, int *nl, int *nz, double *x,
                      double *z, int *itermax, double *threshold, int *comm);

/* Restart uses saved residuals v2/v4 and previous residuals
 * v12/v14 returned by getvec, NOT the matrix-vector products.
 * The work vectors may be overwritten. */
void komega_bicg_restart(int *ndim, int *nl, int *nz, double _Complex *x,
                         double _Complex *z, int *itermax, double *threshold,
                         int *status, int *iter_old, double _Complex *v2,
                         double _Complex *v12, double _Complex *v4, double _Complex *v14,
                         double _Complex *alpha_save, double _Complex *beta_save,
                         double _Complex *z_seed, double _Complex *r_l_save, int *comm);
void komega_cocg_restart(int *ndim, int *nl, int *nz, double _Complex *x,
                         double _Complex *z, int *itermax, double *threshold,
                         int *status, int *iter_old, double _Complex *v2,
                         double _Complex *v12, 
                         double _Complex *alpha_save, double _Complex *beta_save,
                         double _Complex *z_seed, double _Complex *r_l_save, int *comm);
void komega_cg_c_restart(int *ndim, int *nl, int *nz, double _Complex *x,
                         double *z, int *itermax, double *threshold,
                         int *status, int *iter_old, double _Complex *v2,
                         double _Complex *v12, 
                         double *alpha_save, double *beta_save,
                         double *z_seed, double _Complex *r_l_save, int *comm);
void komega_cg_r_restart(int *ndim, int *nl, int *nz, double *x,
                         double *z, int *itermax, double *threshold,
                         int *status, int *iter_old, double *v2,
                         double *v12, 
                         double *alpha_save, double *beta_save,
                         double *z_seed, double *r_l_save, int *comm);

/* On entry: v12 = H*v2, v14 = H^dagger*v4 (unshifted products).
 * Only for Hermitian H can the same operator be used for both.
 * v2/v4 are updated; v12/v14 are overwritten work arrays.
 * r_l is the projection of v2 before the update. */
void komega_bicg_update(double _Complex *v12, double _Complex *v2,
                        double _Complex *v14, double _Complex *v4,
                        double _Complex *x, double _Complex *r_l, int *status);
void komega_cocg_update(double _Complex *v12, double _Complex *v2,
                        double _Complex *x, double _Complex *r_l, int *status);
void komega_cg_c_update(double _Complex *v12, double _Complex *v2,
                        double _Complex *x, double _Complex *r_l, int *status);
void komega_cg_r_update(double *v12, double *v2,
                        double *x, double *r_l, int *status);


void komega_bicg_getcoef(double _Complex *alpha_save, double _Complex *beta_save,
                         double _Complex *z_seed, double _Complex *r_l_save);
void komega_cocg_getcoef(double _Complex *alpha_save, double _Complex *beta_save,
                         double _Complex *z_seed, double _Complex *r_l_save);
void komega_cg_c_getcoef(double *alpha_save, double *beta_save,
                         double *z_seed, double _Complex *r_l_save);
void komega_cg_r_getcoef(double *alpha_save, double *beta_save,
                         double *z_seed, double *r_l_save);

void komega_bicg_getvec(double _Complex *r_old, double _Complex *r_tilde_old);
void komega_cocg_getvec(double _Complex *r_old);
void komega_cg_c_getvec(double _Complex *r_old);
void komega_cg_r_getvec(double *r_old);

void komega_bicg_getresidual(double *res);
/*
 * Scalars of the last komega_bicg_update call, for diagnosing a breakdown
 * or a non-finite status. No communication is done: this can be called on
 * any process at any time between init and finalize.
 *   stage : how far the update went (1 ... 15; 15 = completed, 0 = no update yet)
 *   iter  : iteration of that update
 *   seed  : index of the seed frequency (1-based)
 *   values[ 0], [ 1] : <shadow r|r> on this process / reduced over the processes (rho)
 *   values[ 2]       : beta
 *   values[ 3], [ 4] : <shadow r|(z_seed - H) r> on this process / reduced
 *   values[ 5]       : denominator of alpha
 *   values[ 6], [ 7] : previous alpha / alpha
 *   values[ 8], [ 9] : first local element of the new residual / shadow residual
 *   values[10], [11] : <r|r> on this process / reduced
 *   values[12], [13] : z_seed / pi of the seed
 */
#define KOMEGA_BICG_DIAG_VALUE_COUNT 14
void komega_bicg_getdiag(int *stage, int *iter, int *seed,
                         double _Complex values[KOMEGA_BICG_DIAG_VALUE_COUNT]);
void komega_cocg_getresidual(double *res);
void komega_cg_c_getresidual(double *res);
void komega_cg_r_getresidual(double *res);

void komega_bicg_finalize();
void komega_cocg_finalize();
void komega_cg_r_finalize();
void komega_cg_c_finalize();

/* Sakurai-Sugiura method: eigenvalues inside a circle and their weights.
 * These two routines are in libkomega_ss (link it in addition to libkomega;
 * it needs LAPACK). They keep no state and do not communicate.
 *
 * komega_ss_points: quadrature points z[j] = center + radius exp(i theta_j),
 *   theta_j = 2 pi (j + 1/2) / nq (j = 0, ..., nq-1), to be used as the
 *   shifts of komega_bicg / komega_cocg.
 * komega_ss_eig:
 *   g[a + nl*(b + nl*j)] = u_a^dagger (z[j] - H)^{-1} v_b : for the
 *     right-hand side v_b, the projected solution x[a + nl*j] of the solver.
 *   nmom : number of block moments; the Hankel matrices have the size
 *     nl*nmom, which must exceed the number of eigenvalues in and around the
 *     circle. 2*nmom <= nq.
 *   tol : singular values of the Hankel matrix <= tol * (the largest) are
 *     dropped (e.g. 1e-12). The Hankel matrix is that of g(a,b,:) times
 *     2^(p_a + q_b), with integers p, q chosen (least squares on the
 *     logarithms) so that the non-zero elements are of the order one: the
 *     result does not depend on the lengths of u_a and v_b. Singular values
 *     <= nl*nmom * (2*nmom+2) * DBL_EPSILON * (largest element of the scaled
 *     g) are dropped whatever tol is: tol = 0 means this rounding-error
 *     level. If all the moments are below it (e.g. g is a constant), the
 *     rank is 0.
 *   neig : number of eigenvalues found inside the circle.
 *   eig[nl*nmom] : the eigenvalues (the first neig elements), sorted by the
 *     real part.
 *   weight[a + nl*(b + nl*i)] : residue of g at eig[i]
 *     (<u_a|phi_i><phi_i|v_b> for a Hermitian H). The copies of a degenerate
 *     eigenvalue share its residue: only their sum is meaningful.
 *   status[0] : 0 success, 1 invalid argument, 2 LAPACK failed or a result
 *     overflowed,
 *     3 NaN or Inf in the input.
 *   status[1] : numerical rank of the Hankel matrix; if it equals nl*nmom,
 *     increase nmom (or nl).
 */
void komega_ss_points(int *nq, double _Complex *center, double *radius, double _Complex *z);
void komega_ss_eig(int *nq, int *nl, double _Complex *center, double *radius,
                   double _Complex *g, int *nmom, double *tol, int *neig,
                   double _Complex *eig, double _Complex *weight, int *status);

/* Shifted block BiCG method: (z[k] - H) X_k = B for a block B of nrhs
 * right-hand sides at all the shifts, with one block Krylov subspace.
 * These routines are in libkomega_block (link it in addition to libkomega;
 * it needs LAPACK). As for the other solvers, only one solve can be active
 * at a time, of any solver of the library.
 *
 * The arrays are stored column by column: v[i + ndim*b] is the component i
 * of the vector b of a block, x[a + nl*(b + nrhs*k)] =
 * u_a^dagger (z[k] - H)^{-1} B_b is the projected solution, which is the
 * input g of komega_ss_eig when nl = nrhs and z are the points of
 * komega_ss_points.
 *
 * komega_bbicg_init:
 *   v2 : the right-hand sides B on input; an orthonormal basis V_1 of their
 *     span on output. v4 : the shadow block on input (any block of full
 *     rank, usually a copy of B); W_1 on output.
 *   itermax : maximum number of iterations (0: no limit).
 *   threshold : the iteration stops when the Frobenius norm of the residual
 *     block divided by that of B is not larger than it at all the shifts
 *     (relative, unlike the threshold of the other solvers).
 *   comm : communicator (Fortran handle) or NULL.
 *   status[0] : 0, or -1 if the solver could not be initialized;
 *   status[1] : 0 success, 5 NaN or Inf in v2 or v4, 6 the columns of v2 or
 *     of v4 are linearly dependent (or zero), 7 invalid argument, a solve
 *     is already active, or no memory. Nothing stays allocated when it is
 *     not 0, and with 7 x, v2 and v4 are not touched.
 * komega_bbicg_update: one iteration. On input v2 = V_k and v4 = W_k (as
 *   left by init or by the previous call), v12 = H V_k, v14 = H^dagger W_k,
 *   r_l[a + nl*b] = u_a^dagger V_k(:,b). On output v2 = V_{k+1},
 *   v4 = W_{k+1}; v12 and v14 are work space.
 *   status[0] : iteration count, negative if the iteration should stop;
 *   status[1] : 0 converged (when status[0] < 0) or going on, 1 itermax
 *     reached, 2 the Galerkin solution does not exist at this step for the
 *     shift status[2] (exactly singular block), 4 W_k^dagger V_k is exactly
 *     singular, 5 NaN or Inf, 6 a block became linearly dependent, at the
 *     level of the rounding errors, before convergence (there is no
 *     deflation), 7 not initialized;
 *   status[2] : the shift with the largest residual, or the shift concerned
 *     by a failure (from 1; 0 if none).
 *   With the codes 2, 4 and 7, and with 5 when it is found before the
 *   solution is updated, x, v2 and v4 are not changed. After a code >= 2
 *   every further call returns the same code.
 * komega_bbicg_getresidual: res[k] = Frobenius norm of B - (z[k] - H) X_k
 *   divided by that of B.
 * komega_bbicg_finalize: releases the solver (can be called in any state).
 */
void komega_bbicg_init(int *ndim, int *nrhs, int *nl, int *nz, double _Complex *x,
                       double _Complex *z, int *itermax, double *threshold,
                       double _Complex *v2, double _Complex *v4, int *status, int *comm);
void komega_bbicg_update(double _Complex *v12, double _Complex *v2, double _Complex *v14,
                         double _Complex *v4, double _Complex *x, double _Complex *r_l,
                         int *status);
void komega_bbicg_getresidual(double *res);
void komega_bbicg_finalize();

#ifdef __cplusplus
} // extern "C"
#endif

