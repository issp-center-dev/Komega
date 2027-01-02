!
! ISSP Math Library - A library for solving linear systems in materials science
! Copyright (C) 2016 Mitsuaki Kawamura
!
! This library is free software; you can redistribute it and/or
! modify it under the terms of the GNU Lesser General Public
! License as published by the Free Software Foundation; either
! version 2.1 of the License, or (at your option) any later version.
!
! This library is distributed in the hope that it will be useful,
! but WITHOUT ANY WARRANTY; without even the implied warranty of
! MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU
! Lesser General Public License for more details.
!
! You should have received a copy of the GNU Lesser General Public
! License along with this library; if not, write to the Free Software
! Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA 02111-1307 USA
!
! For more details, See `COPYING.LESSER' in the root directory of this library.
!
! Tests of the Fortran interface of the solver objects of the shifted BiCG
! method (TYPE(komega_bicg_solver)) and of komega_bicg_green:
!
!  1. Two objects on two OpenMP threads at the same time, in any build of
!     the library (no --enable-threadsafe needed): the same results as the
!     same problems solved one after the other with komega_BICG_init /
!     _update. In an MPI build this part runs before MPI_Init (solves
!     local to the process, without a communicator).
!     With --enable-threadsafe also komega_BICG_init / _update on two
!     threads at the same time (one state per thread).
!  2. Two objects used in turn in one thread, with a solve of
!     komega_BICG_init in progress: the same results as the solves alone.
!  3. Life cycle of an object: create on an object in use, destroy twice,
!     create again.
!  4. komega_bicg_green with products and a projection of the caller and a
!     context (C_LOC): the same results as the loop; an error of a product.
!
MODULE test_solver_object_mod
  !
  USE ISO_C_BINDING
  !
  IMPLICIT NONE
  !
  INTEGER,PARAMETER :: nmax = 40, nzmax = 5
  !
  TYPE prob
     INTEGER :: n = 0, nl = 0, nz = 0, itermax = 0
     REAL(8) :: threshold = 1d-12
     COMPLEX(8) :: h(nmax,nmax), b(nmax), z(nzmax)
     COMPLEX(8) :: x(nmax*nzmax)
     INTEGER :: status(3) = 0
     INTEGER :: fail_at = 0, ncall = 0
  END TYPE prob
  !
  ! Comparisons of two solves (same_x), and those identical bit by bit
  !
  INTEGER,SAVE :: n_same = 0, n_same_bits = 0
  !
CONTAINS
!
! Deterministic pseudo-random numbers in [-0.5, 0.5)
!
FUNCTION rnd(seed) RESULT(r)
  INTEGER(8),INTENT(INOUT) :: seed
  REAL(8) :: r
  seed = MOD(seed * 1103515245_8 + 12345_8, 2147483648_8)
  r = DBLE(seed) / 2147483648d0 - 0.5d0
END FUNCTION rnd
!
SUBROUTINE prob_make(p, n, nl, nz, itermax, seed0)
  TYPE(prob),INTENT(OUT) :: p
  INTEGER,INTENT(IN) :: n, nl, nz, itermax, seed0
  INTEGER :: i, j
  INTEGER(8) :: seed
  REAL(8) :: re, im
  !
  seed = INT(seed0, 8)
  p%n = n
  p%nl = nl
  p%nz = nz
  p%itermax = itermax
  p%h(:,:) = (0d0, 0d0)
  p%b(:) = (0d0, 0d0)
  p%z(:) = (0d0, 0d0)
  p%x(:) = (0d0, 0d0)
  DO j = 1, n
     DO i = 1, n
        re = rnd(seed)
        im = rnd(seed)
        p%h(i,j) = 0.3d0 * CMPLX(re, im, KIND(0d0))
        IF(i == j) p%h(i,j) = p%h(i,j) + 2d0 * rnd(seed)
     END DO
  END DO
  DO i = 1, n
     re = rnd(seed)
     im = rnd(seed)
     p%b(i) = CMPLX(re, im, KIND(0d0))
  END DO
  DO i = 1, nz
     p%z(i) = CMPLX(-1d0 + 2d0 * DBLE(i - 1) / DBLE(MAX(nz - 1, 1)), 0.8d0, KIND(0d0))
  END DO
  !
END SUBROUTINE prob_make
!
! The problem solved alone with the routines of 3.0.0
!
SUBROUTINE solve_old(p, comm, lcomm)
  USE komega_bicg, ONLY : komega_BICG_init, komega_BICG_update, komega_BICG_finalize
  TYPE(prob),INTENT(INOUT) :: p
  INTEGER,INTENT(IN) :: comm
  LOGICAL,INTENT(IN) :: lcomm
  COMPLEX(8) :: v2(nmax), v12(nmax), v4(nmax), v14(nmax), r_l(nmax)
  INTEGER :: n
  !
  n = p%n
  v2(1:n) = p%b(1:n)
  v4(1:n) = p%b(1:n)
  p%status(1:3) = 0
  IF(lcomm) THEN
     CALL komega_BICG_init(p%n, p%nl, p%nz, p%x, p%z, p%itermax, p%threshold, comm)
  ELSE
     CALL komega_BICG_init(p%n, p%nl, p%nz, p%x, p%z, p%itermax, p%threshold)
  END IF
  DO WHILE(p%status(1) >= 0)
     r_l(1:p%nl) = v2(1:p%nl)
     CALL hmul(p, n, v2, v12, .FALSE.)
     CALL hmul(p, n, v4, v14, .TRUE.)
     CALL komega_BICG_update(v12, v2, v14, v4, p%x, r_l, p%status)
  END DO
  CALL komega_BICG_finalize()
  !
END SUBROUTINE solve_old
!
! The same through an object of this routine
!
SUBROUTINE solve_object(p, info, comm, lcomm)
  USE komega_bicg, ONLY : komega_bicg_solver, komega_bicg_solver_create, &
  &                       komega_bicg_solver_step, komega_bicg_solver_destroy
  TYPE(prob),INTENT(INOUT) :: p
  INTEGER,INTENT(OUT) :: info
  INTEGER,INTENT(IN) :: comm
  LOGICAL,INTENT(IN) :: lcomm
  TYPE(komega_bicg_solver) :: s
  COMPLEX(8) :: v2(nmax), v12(nmax), v4(nmax), v14(nmax), r_l(nmax)
  INTEGER :: n
  !
  n = p%n
  v2(1:n) = p%b(1:n)
  v4(1:n) = p%b(1:n)
  p%status(1:3) = 0
  IF(lcomm) THEN
     CALL komega_bicg_solver_create(s, INT(p%n, C_INT64_T), p%nl, p%nz, p%x, p%z, p%itermax, p%threshold, &
     &                              info, comm)
  ELSE
     CALL komega_bicg_solver_create(s, INT(p%n, C_INT64_T), p%nl, p%nz, p%x, p%z, p%itermax, p%threshold, info)
  END IF
  IF(info /= 0) RETURN
  DO WHILE(p%status(1) >= 0)
     r_l(1:p%nl) = v2(1:p%nl)
     CALL hmul(p, n, v2, v12, .FALSE.)
     CALL hmul(p, n, v4, v14, .TRUE.)
     CALL komega_bicg_solver_step(s, v12, v2, v14, v4, p%x, r_l, p%status)
  END DO
  CALL komega_bicg_solver_destroy(s)
  !
END SUBROUTINE solve_object
!
! Two solves of the same problem: both converged, and the same solution
! within 1e-9. The solver does the same operations in the same order in
! both, but the results are the same to the last bit only if the products
! and BLAS round in the same way for arrays at other addresses, which some
! vectorized kernels do not. The number of comparisons which are identical
! bit by bit is reported at the end (n_same_bits of n_same).
!
LOGICAL FUNCTION same_x(p, q)
  TYPE(prob),INTENT(IN) :: p, q
  INTEGER :: m
  m = p%nl * p%nz
  same_x = p%status(2) == 0 .AND. q%status(2) == 0 .AND. p%status(1) < 0 .AND. q%status(1) < 0 &
  &        .AND. MAXVAL(ABS(p%x(1:m) - q%x(1:m))) <= 1d-9 * MAX(1d0, MAXVAL(ABS(q%x(1:m))))
  n_same = n_same + 1
  IF(ALL(REAL(p%x(1:m)) == REAL(q%x(1:m)) .AND. AIMAG(p%x(1:m)) == AIMAG(q%x(1:m))) &
  &  .AND. ALL(p%status(1:3) == q%status(1:3))) n_same_bits = n_same_bits + 1
END FUNCTION same_x
!
! hv = H v (ladj = .FALSE.) or H^dagger v, with loops in a fixed order
!
SUBROUTINE hmul(p, n, v, hv, ladj)
  TYPE(prob),INTENT(IN) :: p
  INTEGER,INTENT(IN) :: n
  COMPLEX(8),INTENT(IN) :: v(*)
  COMPLEX(8),INTENT(INOUT) :: hv(*)
  LOGICAL,INTENT(IN) :: ladj
  INTEGER :: i, j
  COMPLEX(8) :: sum0
  DO i = 1, n
     sum0 = (0d0, 0d0)
     IF(ladj) THEN
        DO j = 1, n
           sum0 = sum0 + CONJG(p%h(j,i)) * v(j)
        END DO
     ELSE
        DO j = 1, n
           sum0 = sum0 + p%h(i,j) * v(j)
        END DO
     END IF
     hv(i) = sum0
  END DO
END SUBROUTINE hmul
!
! Routines given to komega_bicg_green: ctx is the address of the problem
!
FUNCTION cb_matvec(ctx, ndim, v, hv) RESULT(ierr) BIND(C)
  TYPE(C_PTR),VALUE :: ctx
  INTEGER(C_INT64_T),VALUE :: ndim
  COMPLEX(C_DOUBLE_COMPLEX),INTENT(IN) :: v(*)
  COMPLEX(C_DOUBLE_COMPLEX),INTENT(INOUT) :: hv(*)
  INTEGER(C_INT) :: ierr
  TYPE(prob),POINTER :: p
  INTEGER :: n
  CALL C_F_POINTER(ctx, p)
  n = INT(ndim)
  CALL hmul(p, n, v, hv, .FALSE.)
  p%ncall = p%ncall + 1
  ierr = 0
  IF(p%fail_at > 0 .AND. p%ncall == p%fail_at) ierr = 31
END FUNCTION cb_matvec
!
FUNCTION cb_matvec_adj(ctx, ndim, v, hv) RESULT(ierr) BIND(C)
  TYPE(C_PTR),VALUE :: ctx
  INTEGER(C_INT64_T),VALUE :: ndim
  COMPLEX(C_DOUBLE_COMPLEX),INTENT(IN) :: v(*)
  COMPLEX(C_DOUBLE_COMPLEX),INTENT(INOUT) :: hv(*)
  INTEGER(C_INT) :: ierr
  TYPE(prob),POINTER :: p
  INTEGER :: n
  !
  ! (the routines are called also after another one reported an error)
  !
  ierr = 33
  IF(.NOT. C_ASSOCIATED(ctx)) RETURN
  CALL C_F_POINTER(ctx, p)
  n = INT(ndim)
  CALL hmul(p, n, v, hv, .TRUE.)
  ierr = 0
END FUNCTION cb_matvec_adj
!
FUNCTION cb_project(ctx, ndim, nl, v, r_l) RESULT(ierr) BIND(C)
  TYPE(C_PTR),VALUE :: ctx
  INTEGER(C_INT64_T),VALUE :: ndim
  INTEGER(C_INT),VALUE :: nl
  COMPLEX(C_DOUBLE_COMPLEX),INTENT(IN) :: v(*)
  COMPLEX(C_DOUBLE_COMPLEX),INTENT(INOUT) :: r_l(*)
  INTEGER(C_INT) :: ierr
  r_l(1:nl) = v(1:nl)
  ierr = 0
  IF(.NOT. C_ASSOCIATED(ctx) .OR. ndim < INT(nl, C_INT64_T)) ierr = 32
END FUNCTION cb_project
!
END MODULE test_solver_object_mod
!
PROGRAM test_solver_object_f
  !
  USE ISO_C_BINDING
  USE komega_bicg, ONLY : komega_bicg_solver, komega_bicg_solver_create, &
  &                       komega_bicg_solver_step, komega_bicg_solver_destroy, &
  &                       komega_bicg_solver_getstate, komega_bicg_solver_getresidual, &
  &                       komega_bicg_solver_agree, komega_bicg_green, &
  &                       komega_BICG_init, komega_BICG_update, komega_BICG_finalize, &
  &                       KOMEGA_SOLVER_NONE, KOMEGA_SOLVER_READY, KOMEGA_SOLVER_STOPPED, &
  &                       KOMEGA_SOLVER_ERR_ARG, KOMEGA_SOLVER_CALLBACK_FAILED
  USE test_solver_object_mod
#if defined(__MPI)
  USE mpi
#endif
  !$ USE omp_lib, ONLY : omp_get_thread_num, omp_get_num_threads
  !
  IMPLICIT NONE
  !
  INTEGER,PARAMETER :: nthr = 2
  TYPE(prob),TARGET,SAVE :: ref(3), par(nthr), pa, pb, pc, pg
  TYPE(komega_bicg_solver) :: sa, sb
  COMPLEX(8) :: v2(nmax,3), v12(nmax,3), v4(nmax,3), v14(nmax,3), r_l(nmax)
  REAL(8) :: res(nzmax)
  INTEGER :: nfail, ncheck, info, infos(nthr), ith, nthreads, n, state, iter, st(3), cb
  INTEGER :: comm
  LOGICAL :: lcomm, more
#if defined(__MPI)
  INTEGER :: ierr
#endif
  !
  nfail = 0
  ncheck = 0
  comm = 0
  lcomm = .FALSE.
  !
  CALL prob_make(ref(1), 24, 24, 5, 200, 11)
  CALL prob_make(ref(2), 31, 3, 4, 200, 23)
  CALL prob_make(ref(3), 17, 17, 3, 200, 37)
  !
  ! 1. One object per thread (before MPI_Init in an MPI build)
  !
  par(1) = ref(1)
  par(2) = ref(2)
  infos(:) = 0
  nthreads = 1
  !$OMP PARALLEL NUM_THREADS(nthr) DEFAULT(SHARED) PRIVATE(ith)
  ith = 1
  !$ ith = omp_get_thread_num() + 1
  !$OMP MASTER
  !$ nthreads = omp_get_num_threads()
  !$OMP END MASTER
  !$OMP BARRIER
  IF(ith <= nthr) CALL solve_object(par(ith), infos(ith), comm, .FALSE.)
  !$OMP END PARALLEL
  IF(nthreads < nthr) CALL solve_object(par(2), infos(2), comm, .FALSE.)
  CALL solve_old(ref(1), comm, .FALSE.)
  CALL solve_old(ref(2), comm, .FALSE.)
  CALL check(ALL(infos(1:nthr) == 0), "create in the threads")
  CALL check(same_x(par(1), ref(1)) .AND. same_x(par(2), ref(2)), &
  &          "objects on two threads differ from the solves alone")
#if defined(__KOMEGA_THREAD)
  !
  ! 1b. Library built with --enable-threadsafe: the state of komega_BICG_init
  ! is one per thread, so that two threads can use these routines at the
  ! same time (this fails if the state kept by the module is shared).
  !
  par(1) = ref(1)
  par(2) = ref(2)
  par(1)%x(:) = (0d0, 0d0)
  par(2)%x(:) = (0d0, 0d0)
  !$OMP PARALLEL NUM_THREADS(nthr) DEFAULT(SHARED) PRIVATE(ith)
  ith = 1
  !$ ith = omp_get_thread_num() + 1
  !$OMP BARRIER
  IF(ith <= nthr .AND. nthreads >= nthr) CALL solve_old(par(ith), comm, .FALSE.)
  !$OMP END PARALLEL
  IF(nthreads >= nthr) THEN
     CALL check(same_x(par(1), ref(1)) .AND. same_x(par(2), ref(2)), &
     &          "komega_BICG_init on two threads (--enable-threadsafe) differs")
  END IF
#endif
  !
#if defined(__MPI)
  CALL MPI_Init(ierr)
  comm = MPI_COMM_WORLD
  lcomm = .TRUE.
  !
  ! MPI is initialized now: an object needs a communicator
  !
  pa = ref(1)
  CALL solve_object(pa, info, comm, .FALSE.)
  CALL check(info == KOMEGA_SOLVER_ERR_ARG, "MPI library: create without communicator")
#else
  pa = ref(1)
  CALL solve_object(pa, info, comm, .TRUE.)
  CALL check(info == KOMEGA_SOLVER_ERR_ARG, "serial library: create with a communicator")
#endif
  CALL solve_old(ref(3), comm, lcomm)
  !
  ! 2. Two objects and a solve of komega_BICG_init in turn
  !
  pa = ref(1)
  pb = ref(2)
  pc = ref(3)
  pa%x(:) = (0d0, 0d0)
  pb%x(:) = (0d0, 0d0)
  pc%x(:) = (0d0, 0d0)
  pa%status(:) = 0
  pb%status(:) = 0
  pc%status(:) = 0
  v2(1:nmax,1) = pa%b(1:nmax)
  v2(1:nmax,2) = pb%b(1:nmax)
  v2(1:nmax,3) = pc%b(1:nmax)
  v4(:,:) = v2(:,:)
  IF(lcomm) THEN
     CALL komega_bicg_solver_create(sa, INT(pa%n, C_INT64_T), pa%nl, pa%nz, pa%x, pa%z, pa%itermax, &
     &                              pa%threshold, info, comm)
     CALL check(info == 0, "create a")
     CALL komega_bicg_solver_create(sb, INT(pb%n, C_INT64_T), pb%nl, pb%nz, pb%x, pb%z, &
     &                              pb%itermax, pb%threshold, info, comm)
     CALL check(info == 0, "create b")
     CALL komega_BICG_init(pc%n, pc%nl, pc%nz, pc%x, pc%z, pc%itermax, pc%threshold, comm)
  ELSE
     CALL komega_bicg_solver_create(sa, INT(pa%n, C_INT64_T), pa%nl, pa%nz, pa%x, pa%z, pa%itermax, &
     &                              pa%threshold, info)
     CALL check(info == 0, "create a")
     CALL komega_bicg_solver_create(sb, INT(pb%n, C_INT64_T), pb%nl, pb%nz, pb%x, pb%z, &
     &                              pb%itermax, pb%threshold, info)
     CALL check(info == 0, "create b")
     CALL komega_BICG_init(pc%n, pc%nl, pc%nz, pc%x, pc%z, pc%itermax, pc%threshold)
  END IF
  CALL komega_bicg_solver_getstate(sa, state, iter, st)
  CALL check(state == KOMEGA_SOLVER_READY .AND. iter == 0, "state READY")
  !
  ! create on an object in use is refused and changes nothing
  !
  IF(lcomm) THEN
     CALL komega_bicg_solver_create(sa, INT(pa%n, C_INT64_T), pa%nl, pa%nz, pg%x, pa%z, pa%itermax, &
     &                              pa%threshold, info, comm)
  ELSE
     CALL komega_bicg_solver_create(sa, INT(pa%n, C_INT64_T), pa%nl, pa%nz, pg%x, pa%z, pa%itermax, &
     &                              pa%threshold, info)
  END IF
  CALL check(info == KOMEGA_SOLVER_ERR_ARG, "create on an object in use")
  !
  DO
     more = .FALSE.
     IF(pa%status(1) >= 0) THEN
        n = pa%n
        r_l(1:pa%nl) = v2(1:pa%nl,1)
        CALL hmul(pa, n, v2(:,1), v12(:,1), .FALSE.)
        CALL hmul(pa, n, v4(:,1), v14(:,1), .TRUE.)
        CALL komega_bicg_solver_step(sa, v12(:,1), v2(:,1), v14(:,1), v4(:,1), pa%x, r_l, pa%status)
        more = .TRUE.
     END IF
     IF(pc%status(1) >= 0) THEN
        n = pc%n
        r_l(1:pc%nl) = v2(1:pc%nl,3)
        CALL hmul(pc, n, v2(:,3), v12(:,3), .FALSE.)
        CALL hmul(pc, n, v4(:,3), v14(:,3), .TRUE.)
        CALL komega_BICG_update(v12(:,3), v2(:,3), v14(:,3), v4(:,3), pc%x, r_l, pc%status)
        more = .TRUE.
     END IF
     IF(pb%status(1) >= 0) THEN
        n = pb%n
        r_l(1:pb%nl) = v2(1:pb%nl,2)
        CALL hmul(pb, n, v2(:,2), v12(:,2), .FALSE.)
        CALL hmul(pb, n, v4(:,2), v14(:,2), .TRUE.)
        CALL komega_bicg_solver_step(sb, v12(:,2), v2(:,2), v14(:,2), v4(:,2), pb%x, r_l, pb%status)
        more = .TRUE.
     END IF
     IF(.NOT. more) EXIT
  END DO
  CALL komega_BICG_finalize()
  CALL check(same_x(pa, ref(1)), "object a in turn differs")
  CALL check(same_x(pb, ref(2)), "object b in turn differs")
  CALL check(same_x(pc, ref(3)), "komega_BICG_update between objects differs")
  !
  ! 3. Life cycle
  !
  CALL komega_bicg_solver_getstate(sa, state, iter, st)
  CALL check(state == KOMEGA_SOLVER_STOPPED .AND. iter == -pa%status(1) .AND. st(2) == 0, &
  &          "state STOPPED")
  CALL komega_bicg_solver_getresidual(sa, res, info)
  CALL check(info == 0 .AND. ALL(res(1:pa%nz) < 1d-9), "residual of an object")
  CALL check(komega_bicg_solver_agree(sa, -4) == 4 .AND. komega_bicg_solver_agree(sa, 0) == 0, &
  &          "agree")
  CALL komega_bicg_solver_destroy(sa)
  CALL komega_bicg_solver_destroy(sa)
  CALL komega_bicg_solver_destroy(sb)
  CALL komega_bicg_solver_getstate(sa, state, iter, st)
  CALL check(state == KOMEGA_SOLVER_NONE, "state after destroy")
  CALL komega_bicg_solver_getresidual(sa, res, info)
  CALL check(info == KOMEGA_SOLVER_ERR_ARG, "getresidual of a destroyed object")
  CALL komega_bicg_solver_step(sa, v12(:,1), v2(:,1), v14(:,1), v4(:,1), pa%x, r_l, st)
  CALL check(st(1) == -1 .AND. st(2) == KOMEGA_SOLVER_ERR_ARG, "step of a destroyed object")
  pa = ref(1)
  CALL solve_object(pa, info, comm, lcomm)
  CALL check(info == 0 .AND. same_x(pa, ref(1)), "solve after destroy")
  !
  ! 4. komega_bicg_green
  !
  pg = ref(2)
  pg%x(:) = (0d0, 0d0)
  IF(lcomm) THEN
     CALL komega_bicg_green(INT(pg%n, C_INT64_T), pg%nl, pg%nz, pg%z, pg%b, pg%x, pg%itermax, pg%threshold, &
     &  cb_matvec, cb_matvec_adj, pg%status, project = cb_project, ctx = C_LOC(pg), &
     &  res = res, cb_code = cb, comm = comm)
  ELSE
     CALL komega_bicg_green(INT(pg%n, C_INT64_T), pg%nl, pg%nz, pg%z, pg%b, pg%x, pg%itermax, pg%threshold, &
     &  cb_matvec, cb_matvec_adj, pg%status, project = cb_project, ctx = C_LOC(pg), &
     &  res = res, cb_code = cb)
  END IF
  CALL check(same_x(pg, ref(2)) .AND. cb == 0, "komega_bicg_green differs")
  CALL check(ALL(res(1:pg%nz) < 1d-9), "komega_bicg_green: residual")
  CALL check(pg%ncall == -pg%status(1), "komega_bicg_green: number of products")
#if !defined(__MPI)
  !
  ! without projection: the first nl components
  !
  pg%x(:) = (0d0, 0d0)
  CALL komega_bicg_green(INT(pg%n, C_INT64_T), pg%nl, pg%nz, pg%z, pg%b, pg%x, pg%itermax, &
  &  pg%threshold, cb_matvec, cb_matvec_adj, pg%status, ctx = C_LOC(pg))
  CALL check(same_x(pg, ref(2)), "komega_bicg_green without projection")
#endif
  !
  ! the third product fails
  !
  pg%ncall = 0
  pg%fail_at = 3
  IF(lcomm) THEN
     CALL komega_bicg_green(INT(pg%n, C_INT64_T), pg%nl, pg%nz, pg%z, pg%b, pg%x, pg%itermax, pg%threshold, &
     &  cb_matvec, cb_matvec_adj, pg%status, project = cb_project, ctx = C_LOC(pg), &
     &  cb_code = cb, comm = comm)
  ELSE
     CALL komega_bicg_green(INT(pg%n, C_INT64_T), pg%nl, pg%nz, pg%z, pg%b, pg%x, pg%itermax, pg%threshold, &
     &  cb_matvec, cb_matvec_adj, pg%status, project = cb_project, ctx = C_LOC(pg), &
     &  cb_code = cb)
  END IF
  CALL check(pg%status(1) == -2 .AND. pg%status(2) == KOMEGA_SOLVER_CALLBACK_FAILED .AND. &
  &          cb == 31, "komega_bicg_green with a failing product")
  !
  ! no context: the routines of this test report it (32, 33); the largest
  ! value is returned
  !
  pg%fail_at = 0
  IF(lcomm) THEN
     CALL komega_bicg_green(INT(pg%n, C_INT64_T), pg%nl, pg%nz, pg%z, pg%b, pg%x, pg%itermax, pg%threshold, &
     &  cb_matvec_adj, cb_matvec_adj, pg%status, project = cb_project, cb_code = cb, &
     &  comm = comm)
  ELSE
     CALL komega_bicg_green(INT(pg%n, C_INT64_T), pg%nl, pg%nz, pg%z, pg%b, pg%x, pg%itermax, pg%threshold, &
     &  cb_matvec_adj, cb_matvec_adj, pg%status, project = cb_project, cb_code = cb)
  END IF
  CALL check(pg%status(1) == -1 .AND. pg%status(2) == KOMEGA_SOLVER_CALLBACK_FAILED .AND. &
  &          cb == 33, "komega_bicg_green: errors of the projection and of the products")
  !
#if defined(__MPI)
  CALL MPI_Finalize(ierr)
#endif
  !
  IF(nfail > 0) THEN
     WRITE(*,'(a,i0,a,i0,a)') "test_solver_object_f: ", nfail, " of ", ncheck, " checks FAILED"
     STOP 1
  END IF
  WRITE(*,'(a,i0,a,i0,a,i0,a,i0,a)') "test_solver_object_f: all ", ncheck, " checks passed (", &
  &  nthreads, " threads; ", n_same_bits, " of ", n_same, " comparisons of two solves identical bit by bit)"
  !
CONTAINS
  !
  SUBROUTINE check(ok, msg)
    LOGICAL,INTENT(IN) :: ok
    CHARACTER(*),INTENT(IN) :: msg
    ncheck = ncheck + 1
    IF(.NOT. ok) THEN
       nfail = nfail + 1
       WRITE(*,'(2a)') "FAILED: ", msg
    END IF
  END SUBROUTINE check
  !
END PROGRAM test_solver_object_f
