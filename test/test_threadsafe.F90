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
! MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
! Lesser General Public License for more details.
!
! You should have received a copy of the GNU Lesser General Public
! License along with this library; if not, write to the Free Software
! Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA  02111-1307  USA
!
! For more details, See `COPYING.LESSER' in the root directory of this library.
!
!> Test of a library built with --enable-threadsafe (-D__KOMEGA_THREAD):
!! one solve per thread, at the same time.
!!
!! All the matrices are diagonal, so that the exact projected solution
!! x_k = sum_i b_i / (z_k - d_i) is known and no reference run is needed
!! (b is the right-hand side: 1 everywhere, except in solve_cg_c).
!!
!! 1. Four threads run the four shifted solvers (cg_r, cg_c, cocg, bicg) at
!!    the same time, each on a problem of its own size, matrix and shifts,
!!    several times. Without -D__KOMEGA_THREAD the threads share the module
!!    variables and this part fails (or aborts).
!!
!! 2. MPI build only (two or more processes): thread 0 solves a problem
!!    distributed over the processes, with a communicator; thread 1 solves a
!!    problem local to the process, without one. The two *_init calls are
!!    ordered by barriers. "Use MPI or not" (lmpi of komega_parameter) must
!!    be a value of the thread: when the threads share it, the inner
!!    products of one solve are reduced the way the other solve asked for.
!!    Only thread 0 (the thread that initialised MPI) calls MPI:
!!    MPI_THREAD_FUNNELED is enough, and the test is skipped on all the
!!    processes when the MPI library does not give that level.
!
MODULE test_threadsafe_mod
  !
  IMPLICIT NONE
  !
  REAL(8),PARAMETER :: tol = 1d-8
  !
CONTAINS
!
!> Diagonal of the matrix of solve "id", global index ig (1 ... )
!
FUNCTION diag(id, ig) RESULT(d)
  INTEGER,INTENT(IN) :: id, ig
  REAL(8) :: d
  d = 1d0 + (0.37d0 + 0.05d0 * DBLE(id)) * DBLE(ig - 1)
END FUNCTION diag
!
!> Shifted CG, real: H = diag(d), real negative shifts.
!! lcomm: the vectors are the local part (global indices ioff+1 ... ioff+n)
!! of a vector distributed over the processes of communicator comm0.
!! ibar: 0 = no barrier; 1 = this thread calls *_init first and waits for
!! the *_init of the other thread; 2 = it waits for the *_init of the other
!! thread and calls its own afterwards. In both cases the first update comes
!! after the two *_init calls.
!
SUBROUTINE solve_cg_r(id, n, ioff, nz, lcomm, comm0, ibar, err)
  !
#if defined(__MPI)
  USE mpi, ONLY : MPI_DOUBLE_PRECISION, MPI_INTEGER, MPI_SUM
#endif
  USE komega_cg_r, ONLY : komega_CG_R_init, komega_CG_R_update, komega_CG_R_finalize
  !
  INTEGER,INTENT(IN) :: id, n, ioff, nz, comm0, ibar
  LOGICAL,INTENT(IN) :: lcomm
  REAL(8),INTENT(OUT) :: err
  !
  INTEGER :: ii, iz, iter, status(3), itermax, ntot
#if defined(__MPI)
  INTEGER :: ierr
#endif
  REAL(8) :: threshold, exact, s
  REAL(8),ALLOCATABLE :: v2(:), v12(:), x(:,:), r_l(:), z(:), d(:)
  LOGICAL :: ldone
  !
  ntot = n
#if defined(__MPI)
  IF(lcomm) CALL MPI_Allreduce(n, ntot, 1, MPI_INTEGER, MPI_SUM, comm0, ierr)
#endif
  itermax = 4 * ntot
  threshold = 1d-12
  ALLOCATE(v2(n), v12(n), x(1,nz), r_l(1), z(nz), d(n))
  DO ii = 1, n
     d(ii) = diag(id, ioff + ii)
  END DO
  DO iz = 1, nz
     z(iz) = - 0.5d0 - 0.75d0 * DBLE(iz - 1) - 0.1d0 * DBLE(id)
  END DO
  v2(1:n) = 1d0
  !
  ! Both threads of the ordered case meet the same two barriers: the thread
  ! with ibar = 1 calls *_init before the first one, the thread with
  ! ibar = 2 between the two.
  !
  IF(ibar /= 2) CALL init()
  IF(ibar /= 0) THEN
     !$OMP BARRIER
  END IF
  IF(ibar == 2) CALL init()
  IF(ibar /= 0) THEN
     !$OMP BARRIER
  END IF
  !
  ! A fixed number of passes, so that the reductions of the projection
  ! stay balanced over the processes whatever the solver decides.
  !
  ldone = .FALSE.
  status(1:3) = 0
  DO iter = 1, itermax
     s = SUM(v2(1:n))
     r_l(1) = s
#if defined(__MPI)
     IF(lcomm) CALL MPI_Allreduce(s, r_l(1), 1, MPI_DOUBLE_PRECISION, MPI_SUM, comm0, ierr)
#endif
     IF(.NOT. ldone) THEN
        v12(1:n) = d(1:n) * v2(1:n)
        CALL komega_CG_R_update(v12, v2, x, r_l, status)
        IF(status(1) < 0) ldone = .TRUE.
     END IF
     IF(ldone .AND. .NOT. lcomm) EXIT
  END DO
  !
  err = 0d0
  IF(.NOT. ldone .OR. status(2) /= 0) err = HUGE(1d0)
  DO iz = 1, nz
     exact = 0d0
     DO ii = 1, ntot
        exact = exact + 1d0 / (z(iz) - diag(id, ii))
     END DO
     err = MAX(err, ABS(x(1,iz) - exact))
  END DO
  !
  CALL komega_CG_R_finalize()
  DEALLOCATE(v2, v12, x, r_l, z, d)
  !
CONTAINS
  !
  SUBROUTINE init()
    IF(lcomm) THEN
       CALL komega_CG_R_init(n, 1, nz, x, z, itermax, threshold, comm0)
    ELSE
       CALL komega_CG_R_init(n, 1, nz, x, z, itermax, threshold)
    END IF
  END SUBROUTINE init
  !
END SUBROUTINE solve_cg_r
!
!> Shifted CG, complex Hermitian: H = diag(d) (real), real negative shifts.
!
SUBROUTINE solve_cg_c(id, n, nz, err)
  !
  USE komega_cg_c, ONLY : komega_CG_C_init, komega_CG_C_update, komega_CG_C_finalize
  !
  INTEGER,INTENT(IN) :: id, n, nz
  REAL(8),INTENT(OUT) :: err
  !
  INTEGER :: ii, iz, iter, status(3), itermax
  REAL(8) :: threshold
  REAL(8),ALLOCATABLE :: z(:), d(:)
  COMPLEX(8) :: exact
  COMPLEX(8),ALLOCATABLE :: v2(:), v12(:), x(:,:), r_l(:)
  !
  itermax = 4 * n
  threshold = 1d-12
  ALLOCATE(v2(n), v12(n), x(1,nz), r_l(1), z(nz), d(n))
  DO ii = 1, n
     d(ii) = diag(id, ii)
  END DO
  DO iz = 1, nz
     z(iz) = - 0.3d0 - 0.6d0 * DBLE(iz - 1) - 0.1d0 * DBLE(id)
  END DO
  DO ii = 1, n
     v2(ii) = CMPLX(COS(0.3d0 * DBLE(ii)), SIN(0.3d0 * DBLE(ii)), KIND(0d0))
  END DO
  !
  CALL komega_CG_C_init(n, 1, nz, x, z, itermax, threshold)
  status(1:3) = 0
  DO iter = 1, itermax
     r_l(1) = SUM(v2(1:n))
     v12(1:n) = d(1:n) * v2(1:n)
     CALL komega_CG_C_update(v12, v2, x, r_l, status)
     IF(status(1) < 0) EXIT
  END DO
  !
  err = 0d0
  IF(status(1) >= 0 .OR. status(2) /= 0) err = HUGE(1d0)
  DO iz = 1, nz
     exact = (0d0, 0d0)
     DO ii = 1, n
        exact = exact + CMPLX(COS(0.3d0 * DBLE(ii)), SIN(0.3d0 * DBLE(ii)), KIND(0d0)) &
        &             / (z(iz) - d(ii))
     END DO
     err = MAX(err, ABS(x(1,iz) - exact))
  END DO
  !
  CALL komega_CG_C_finalize()
  DEALLOCATE(v2, v12, x, r_l, z, d)
  !
END SUBROUTINE solve_cg_c
!
!> Shifted COCG: H = diag(d) (real, so complex symmetric), complex shifts.
!
SUBROUTINE solve_cocg(id, n, nz, err)
  !
  USE komega_cocg, ONLY : komega_COCG_init, komega_COCG_update, komega_COCG_finalize
  !
  INTEGER,INTENT(IN) :: id, n, nz
  REAL(8),INTENT(OUT) :: err
  !
  INTEGER :: ii, iz, iter, status(3), itermax
  REAL(8) :: threshold
  REAL(8),ALLOCATABLE :: d(:)
  COMPLEX(8) :: exact
  COMPLEX(8),ALLOCATABLE :: v2(:), v12(:), x(:,:), r_l(:), z(:)
  !
  itermax = 4 * n
  threshold = 1d-12
  ALLOCATE(v2(n), v12(n), x(1,nz), r_l(1), z(nz), d(n))
  DO ii = 1, n
     d(ii) = diag(id, ii)
  END DO
  DO iz = 1, nz
     z(iz) = CMPLX(0.5d0 * DBLE(iz) + 0.1d0 * DBLE(id), 0.8d0, KIND(0d0))
  END DO
  v2(1:n) = (1d0, 0d0)
  !
  CALL komega_COCG_init(n, 1, nz, x, z, itermax, threshold)
  status(1:3) = 0
  DO iter = 1, itermax
     r_l(1) = SUM(v2(1:n))
     v12(1:n) = d(1:n) * v2(1:n)
     CALL komega_COCG_update(v12, v2, x, r_l, status)
     IF(status(1) < 0) EXIT
  END DO
  !
  err = 0d0
  IF(status(1) >= 0 .OR. status(2) /= 0) err = HUGE(1d0)
  DO iz = 1, nz
     exact = (0d0, 0d0)
     DO ii = 1, n
        exact = exact + 1d0 / (z(iz) - d(ii))
     END DO
     err = MAX(err, ABS(x(1,iz) - exact))
  END DO
  !
  CALL komega_COCG_finalize()
  DEALLOCATE(v2, v12, x, r_l, z, d)
  !
END SUBROUTINE solve_cocg
!
!> Shifted BiCG: H = diag(d) with complex d (not Hermitian), complex shifts.
!
SUBROUTINE solve_bicg(id, n, nz, err)
  !
  USE komega_bicg, ONLY : komega_BICG_init, komega_BICG_update, komega_BICG_finalize
  !
  INTEGER,INTENT(IN) :: id, n, nz
  REAL(8),INTENT(OUT) :: err
  !
  INTEGER :: ii, iz, iter, status(3), itermax
  REAL(8) :: threshold
  COMPLEX(8) :: exact
  COMPLEX(8),ALLOCATABLE :: v2(:), v12(:), v4(:), v14(:), x(:,:), r_l(:), z(:), d(:)
  !
  itermax = 4 * n
  threshold = 1d-12
  ALLOCATE(v2(n), v12(n), v4(n), v14(n), x(1,nz), r_l(1), z(nz), d(n))
  DO ii = 1, n
     d(ii) = CMPLX(diag(id, ii), -0.05d0 * DBLE(MOD(ii, 3)), KIND(0d0))
  END DO
  DO iz = 1, nz
     z(iz) = CMPLX(0.4d0 * DBLE(iz) - 0.1d0 * DBLE(id), 0.7d0, KIND(0d0))
  END DO
  v2(1:n) = (1d0, 0d0)
  v4(1:n) = (1d0, 0d0)
  !
  CALL komega_BICG_init(n, 1, nz, x, z, itermax, threshold)
  status(1:3) = 0
  DO iter = 1, itermax
     r_l(1) = SUM(v2(1:n))
     v12(1:n) = d(1:n) * v2(1:n)
     v14(1:n) = CONJG(d(1:n)) * v4(1:n)
     CALL komega_BICG_update(v12, v2, v14, v4, x, r_l, status)
     IF(status(1) < 0) EXIT
  END DO
  !
  err = 0d0
  IF(status(1) >= 0 .OR. status(2) /= 0) err = HUGE(1d0)
  DO iz = 1, nz
     exact = (0d0, 0d0)
     DO ii = 1, n
        exact = exact + 1d0 / (z(iz) - d(ii))
     END DO
     err = MAX(err, ABS(x(1,iz) - exact))
  END DO
  !
  CALL komega_BICG_finalize()
  DEALLOCATE(v2, v12, v4, v14, x, r_l, z, d)
  !
END SUBROUTINE solve_bicg
!
END MODULE test_threadsafe_mod
!
!
!
PROGRAM test_threadsafe
  !
#if defined(__MPI)
  USE mpi
#endif
  !$ USE omp_lib, ONLY : omp_get_thread_num, omp_get_num_threads, omp_set_dynamic
  USE test_threadsafe_mod
  !
  IMPLICIT NONE
  !
  INTEGER,PARAMETER :: nthr = 4, nrep = 20
  INTEGER :: it, irep, nfail, nrun, myrank, nprocs, ierr, provided, provmin, comm, nt, nloc
  REAL(8) :: err, errmax(0:nthr-1), erra, errb, errg
  LOGICAL :: lomp, lmaster
  !
  lomp = .FALSE.
  !$ lomp = .TRUE.
  myrank = 0
  nprocs = 1
  comm = 0
#if defined(__MPI)
  CALL MPI_Init_thread(MPI_THREAD_FUNNELED, provided, ierr)
  comm = MPI_COMM_WORLD
  CALL MPI_Comm_rank(comm, myrank, ierr)
  CALL MPI_Comm_size(comm, nprocs, ierr)
  !
  ! The thread level, agreed over the processes before any thread is started
  !
  CALL MPI_Allreduce(provided, provmin, 1, MPI_INTEGER, MPI_MIN, comm, ierr)
#endif
  lmaster = myrank == 0
  nfail = 0
  !
  IF(.NOT. lomp) THEN
     IF(lmaster) WRITE(*,'(a)') "SKIPPED: this test is compiled without OpenMP"
#if defined(__MPI)
     CALL MPI_Finalize(ierr)
#endif
     STOP
  END IF
#if defined(__MPI)
  IF(provmin < MPI_THREAD_FUNNELED) THEN
     IF(lmaster) WRITE(*,'(a)') "SKIPPED: the MPI library does not provide MPI_THREAD_FUNNELED"
     CALL MPI_Finalize(ierr)
     STOP
  END IF
#endif
  !$ CALL omp_set_dynamic(.FALSE.)
  !
  ! 1. Four solvers on four threads at the same time (no communicator).
  !
  errmax(0:nthr-1) = 0d0
  nt = 0
  !$OMP PARALLEL NUM_THREADS(nthr) DEFAULT(NONE) SHARED(errmax, nt) PRIVATE(it, irep, err)
  it = 0
  !$ it = omp_get_thread_num()
  !$OMP SINGLE
  !$ nt = omp_get_num_threads()
  !$OMP END SINGLE
  DO irep = 1, nrep
     SELECT CASE(MOD(it + irep, 4))
     CASE(0)
        CALL solve_cg_r(it, 17 + 5 * it + irep, 0, 3 + it, .FALSE., 0, 0, err)
     CASE(1)
        CALL solve_cg_c(it, 19 + 4 * it + irep, 2 + it, err)
     CASE(2)
        CALL solve_cocg(it, 23 + 3 * it + irep, 4 + it, err)
     CASE DEFAULT
        CALL solve_bicg(it, 21 + 6 * it + irep, 3 + it, err)
     END SELECT
     errmax(it) = MAX(errmax(it), err)
  END DO
  !$OMP END PARALLEL
  !
  IF(nt /= nthr) THEN
     nfail = nfail + 1
     IF(lmaster) WRITE(*,'(a,i0,a,i0)') "  FAILED four solvers: ", nt, " threads instead of ", nthr
  END IF
  DO it = 0, nthr - 1
     IF(.NOT. errmax(it) <= tol) THEN
        nfail = nfail + 1
        WRITE(*,'(a,i0,a,i0,a,e10.3)') "  FAILED four solvers: process ", myrank, &
        &    ", thread ", it, ", error ", errmax(it)
     END IF
  END DO
  nrun = 1
  !
  ! 2. A solve with a communicator and one without, on two threads.
  !
#if defined(__MPI)
  IF(nprocs >= 2) THEN
     DO irep = 1, 2
        erra = 0d0
        errb = 0d0
        !$OMP PARALLEL NUM_THREADS(2) DEFAULT(NONE) SHARED(erra, errb, irep, comm, myrank, nprocs) &
        !$OMP & PRIVATE(it, nloc)
        it = 0
        !$ it = omp_get_thread_num()
        nloc = 9 + 2 * myrank
        IF(irep == 1) THEN
           !
           ! First the solve with the communicator is initialised, then the
           ! one without: a shared "use MPI" would end as "no".
           !
           IF(it == 0) THEN
              CALL solve_cg_r(5, nloc, offset(myrank), 3, .TRUE., comm, 1, erra)
           ELSE
              CALL solve_cg_r(6, 14, 0, 2, .FALSE., 0, 2, errb)
           END IF
        ELSE
           !
           ! The other order: a shared "use MPI" would end as "yes", and the
           ! solve without a communicator would call MPI.
           !
           IF(it == 0) THEN
              CALL solve_cg_r(7, nloc, offset(myrank), 3, .TRUE., comm, 2, erra)
           ELSE
              CALL solve_cg_r(8, 14, 0, 2, .FALSE., 0, 1, errb)
           END IF
        END IF
        !$OMP END PARALLEL
        !
        CALL MPI_Allreduce(erra, errg, 1, MPI_DOUBLE_PRECISION, MPI_MAX, comm, ierr)
        IF(.NOT. errg <= tol) THEN
           nfail = nfail + 1
           IF(lmaster) WRITE(*,'(a,i0,a,e10.3)') "  FAILED with and without a communicator (order ", &
           &    irep, "): solve with the communicator, error ", errg
        END IF
        CALL MPI_Allreduce(errb, errg, 1, MPI_DOUBLE_PRECISION, MPI_MAX, comm, ierr)
        IF(.NOT. errg <= tol) THEN
           nfail = nfail + 1
           IF(lmaster) WRITE(*,'(a,i0,a,e10.3)') "  FAILED with and without a communicator (order ", &
           &    irep, "): solve without a communicator, error ", errg
        END IF
     END DO
     nrun = 2
  END IF
  nloc = nfail
  CALL MPI_Allreduce(nloc, nfail, 1, MPI_INTEGER, MPI_SUM, comm, ierr)
#endif
  !
  IF(lmaster) THEN
     IF(nfail == 0) THEN
        IF(nrun == 2) THEN
           WRITE(*,'(a,i0,a)') "four solvers on four threads; with and without a communicator on two threads (", &
           &    nprocs, " processes): ok"
        ELSE
           WRITE(*,'(a)') "four solvers on four threads: ok"
        END IF
     ELSE
        WRITE(*,'(i0,a)') nfail, " checks FAILED"
     END IF
  END IF
#if defined(__MPI)
  CALL MPI_Finalize(ierr)
#endif
  IF(nfail /= 0) STOP 1
  !
CONTAINS
!
!> First global index (minus one) of the local part of process irank
!
FUNCTION offset(irank) RESULT(ioff)
  INTEGER,INTENT(IN) :: irank
  INTEGER :: ioff, ir
  ioff = 0
  DO ir = 0, irank - 1
     ioff = ioff + 9 + 2 * ir
  END DO
END FUNCTION offset
!
END PROGRAM test_threadsafe
