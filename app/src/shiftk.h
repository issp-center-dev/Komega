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

/* C interface of libshiftk: the computational part of the sample program
 * ShiftK.out (Hamiltonian-vector product, ground state by LOBPCG, dynamical
 * Green's function by the shifted COCG/BiCG method of Komega).
 *
 * Link with -lshiftk -lkomega and LAPACK/BLAS.
 *
 * All the arguments are passed by reference; strings are null-terminated
 * (at most 255 characters). Every function returns 0 or an error code
 * (SHIFTK_ERR_*). The state is kept in the library: only one calculation
 * (shiftk_init ... shiftk_finalize) at a time, and not thread-safe.
 *
 * Messages are written to the standard output of Fortran, or to the log
 * file given to shiftk_init.
 *
 * MPI: the library uses MPI_COMM_WORLD when the calling program has called
 * MPI_Init before shiftk_init (or shiftk_run), and runs serially otherwise.
 * With MPI an error aborts the job (MPI_Abort) instead of returning, the
 * vectors are the local parts of each process (in the order of the ranks),
 * every process must make the same calls, and the conditions of ShiftK.out
 * hold: the spin chain only, and 2^n processes (test/test_shiftk_mpi.c).
 * A program which has not called MPI_Init (Python too) runs serially.
 *
 * Memory: an allocation of this library which fails returns
 * SHIFTK_ERR_MEMORY. The allocations inside libkomega (the vectors of the
 * solver and, with outrestart, the storage of maxloops iterations) have no
 * status: if the memory runs out there, the process ends. Before starting
 * the solver the library tries to allocate the same amount, which catches
 * sizes that are plainly impossible but is not a guarantee.
 */

#include <complex.h>
#pragma once

#ifdef __cplusplus
extern "C" {
#endif

#define SHIFTK_OK            0
#define SHIFTK_ERR_INPUT     1 /* input file (namelists): open or read */
#define SHIFTK_ERR_HAM       2 /* Hamiltonian file: open, read or contents */
#define SHIFTK_ERR_VEC       3 /* vector file: open, read or dimension */
#define SHIFTK_ERR_RESTART   4 /* restart files in output/: open, read or dimension */
#define SHIFTK_ERR_ARG       5 /* invalid argument or parameter */
#define SHIFTK_ERR_STATE     6 /* wrong order of the calls */
#define SHIFTK_ERR_NPROC     7 /* not available with this number of processes */
#define SHIFTK_ERR_OUTPUT    8 /* output file can not be opened or written */
#define SHIFTK_ERR_MEMORY    9 /* memory can not be allocated (see above) */

/* mode of shiftk_green (calctype of the namelist DYN) */
#define SHIFTK_NORMAL  0 /* from scratch */
#define SHIFTK_RESTART 1 /* continue the iteration saved in output/ */
#define SHIFTK_RECALC  2 /* no iteration: from output/TriDiagComp.dat */

/* The whole calculation of "ShiftK.out namelist": the same output files. */
int shiftk_run(const char *namelist);

/* Start a calculation. logfile: file for the messages, "" for the standard output. */
int shiftk_init(const char *logfile);
/* End the calculation and release the memory. Always returns 0. */
int shiftk_finalize(void);

/* Read an input file of ShiftK.out: sets the Hamiltonian, the right hand
 * side vector and the parameters (FILENAME, HAM, CG, DYN).
 * Nothing must be set before it (call it just after shiftk_init). */
int shiftk_setup(const char *namelist);
/* After shiftk_setup: compute at the frequencies of the input file and write
 * output/dynamicalG.dat, residual.dat and (outrestart) the restart files. */
int shiftk_solve(void);

/* Set the Hamiltonian: from a file in the format of ShiftK.out ... */
int shiftk_set_ham_file(const char *filename);
/* ... or the spin chain of the namelist HAM (matrix-free). */
int shiftk_set_ham_chain(const int *nsite, const double *Jx, const double *Jy,
                         const double *Jz, const double *Dz);
/* Parameters of the namelist CG. maxloops <= 0: the dimension (with MPI,
 * that of the vectors of one process: give a number then).
 * The threshold is 10^(-convfactor), 0 <= convfactor <= 300.
 * Default: (dimension, 8). */
int shiftk_set_cg(const int *maxloops, const int *convfactor);

/* Set the right hand side vector: from a file in the format of ShiftK.out, */
int shiftk_set_rhs_file(const char *filename);
/* from the ground state computed by LOBPCG (as ShiftK.out without InVec), */
int shiftk_set_rhs_ground(void);
/* or from an array of the dimension of the Hamiltonian. */
int shiftk_set_rhs(const double _Complex *vec);

/* G(z) = <rhs|(z - H)^{-1}|rhs> at nz frequencies -> g[nz].
 * mode: SHIFTK_NORMAL, SHIFTK_RESTART or SHIFTK_RECALC.
 * outrestart != 0: write output/TriDiagComp.dat and output/ResVec.dat<rank>
 * (<rank>: number of the process, 0 without MPI), and
 * output/RHSVec.dat<rank> if the vector is that of shiftk_set_rhs_ground (it starts
 * from random numbers; SHIFTK_RESTART reads it back and continues with it).
 * status[3]: status of Komega (see komega.h); status[1] == 0 when converged
 * and abs(status[0]) is the number of iterations (for SHIFTK_RESTART those
 * of the saved run included: maxloops limits the sum). When maxloops is
 * reached without convergence, status[1] == 1 and status[0] < 0, with and
 * without the restart files. SHIFTK_RESTART of a saved run which had
 * converged or had already done maxloops iterations or more does no
 * iteration and leaves the restart files as they are. For SHIFTK_RECALC
 * there is no iteration and status tells nothing about the convergence:
 * the accuracy is that of the saved run.
 * A calculation that did not converge is NOT an error: check status[1]. */
int shiftk_green(const int *nz, const double _Complex *z, const int *mode,
                 const int *outrestart, double _Complex *g, int *status);

/* out = H * in */
int shiftk_ham_prod(const double _Complex *in, double _Complex *out);
/* Estimates of the smallest and the largest eigenvalue (LOBPCG). Converged
 * values are kept; they are computed again after shiftk_set_cg, and at
 * every call as long as they are not converged. They are Rayleigh
 * quotients: e_min is not below and e_max is not above the true values.
 * res: the larger residual norm |H x - e x| of the two normalized vectors;
 * converged: 1 if it is below the threshold of shiftk_set_cg, 0 if the
 * iteration ended at maxloops. Values which are not converged must not be
 * used as the bounds of the spectrum. */
int shiftk_energy_range(double *e_min, double *e_max, double *res, int *converged);

/* ndim: dimension; lbicg: 1 BiCG, 0 COCG; nomega: number of frequencies of
 * the input file (0 without shiftk_setup or after shiftk_solve; shiftk_green
 * with its own frequencies does not change it);
 * maxloops, threshold: 0 if not set yet. */
int shiftk_get_info(int *ndim, int *lbicg, int *nomega, int *maxloops,
                    double *threshold);
/* Copy of the right hand side vector -> vec[ndim]. */
int shiftk_get_rhs(double _Complex *vec);
/* Frequencies of the input file -> z[nomega] (after shiftk_setup, before
 * shiftk_solve; shiftk_green does not change them). */
int shiftk_get_z(double _Complex *z);

#ifdef __cplusplus
}
#endif
