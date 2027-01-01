!
! Template: Green's function G_ij(z) = <l_i| (z - H)^{-1} |rhs> at many
! complex z with the shifted BiCG solver of Komega, called from Fortran.
! The library never sees the matrix: the caller computes H v and
! H^dagger v inside the loop ("reverse communication"). These routines
! exist with the same arguments since Komega 2.0.0.
!
! With -DUSE_MPI this is the version for vectors distributed over MPI
! processes (the library must have been built with --with-mpi): ndim is
! the local dimension, the communicator is the last argument of
! komega_BICG_init, and the projection r_l must be summed over the
! processes by the caller.
!
! This file is in the public domain (CC0): copy it into the host project
! and edit it. The parts to replace are marked "HOST:". As distributed it
! computes G_00(z) of an open tight-binding chain and compares it with the
! closed form.
!
! Build (the compiler must be the one that built libkomega: komega_bicg.mod
! in $KOMEGA/include belongs to it):
!   gfortran -O2 -fopenmp -I$KOMEGA/include -o komega_green \
!            komega_host_checks.F90 komega_green.F90 -L$KOMEGA/lib -lkomega -lblas \
!            -Wl,-rpath,$KOMEGA/lib
!   mpif90 -DUSE_MPI ... (the same; komega_host_checks.F90 is not needed then)
! komega_host_checks.F90 (same directory) holds the test of the operator and
! the dense reference solution used in the serial build; it is a test helper.
!
! In a host that already has its modules and its Makefile, do not copy the
! MODULE host below: put the loop of the PROGRAM into a new subroutine (a new
! file) which USEs the host's own module, add its object to the host's
! Makefile, -I$KOMEGA/include to the compile line of that file and
! -L$KOMEGA/lib -lkomega (+ BLAS) to the link line.
!
! Kinds: the library uses double precision, REAL(8) / COMPLEX(8) with
! gfortran and ifort, the same kind as KIND(1d0) or a host parameter
! dp = KIND(1.0d0); pass the host's arrays as they are. Only options which
! change the default kinds (-fdefault-real-8, -r8, -i8) need care.
! Run:  ./komega_green [nsite]      exit status 0 = the check passed
!
! ------------------------------------------------------------------ HOST: --
MODULE host
#if defined(USE_MPI)
  USE mpi
#endif
  IMPLICIT NONE
  INTEGER,SAVE :: nsite = 4      !< Global dimension
  INTEGER,SAVE :: nlocal         !< Local dimension (= nsite without MPI)
  INTEGER,SAVE :: first          !< Global index (1-based) of the first local site
  REAL(8),PARAMETER :: hopping = 1d0 !< H_{i,i+1} = H_{i+1,i} = -hopping
  INTEGER,SAVE :: comm = 0, rank = 0, nproc = 1
CONTAINS
!> Block distribution of the sites
SUBROUTINE host_setup()
  first = (nsite * rank) / nproc + 1
  nlocal = (nsite * (rank + 1)) / nproc - first + 1
END SUBROUTINE host_setup
!> out = H v (ldagger = .FALSE.) or H^dagger v (.TRUE.). They are the same
!! here because this H is Hermitian; for a general H the adjoint (conjugate
!! transpose) must be programmed.
!! HOST: "out" must be OVERWRITTEN with the unshifted product. If the host
!! routine accumulates (out = out + H v), clear first:
!!    out(1:nlocal) = (0d0, 0d0)
!!    CALL host_routine_which_adds(v, out)
SUBROUTINE host_matvec(v, out, ldagger)
  COMPLEX(8),INTENT(IN) :: v(*)
  COMPLEX(8),INTENT(OUT) :: out(*)
  LOGICAL,INTENT(IN) :: ldagger
  COMPLEX(8) :: from_left, from_right
  INTEGER :: i
#if defined(USE_MPI)
  COMPLEX(8) :: mine_first, mine_last
  INTEGER :: left, right, r, ierr
#endif
  from_left = CMPLX(0d0, 0d0, KIND(0d0))
  from_right = CMPLX(0d0, 0d0, KIND(0d0))
#if defined(USE_MPI)
  ! One boundary value from each neighbour (nearest non-empty block)
  left = MPI_PROC_NULL
  right = MPI_PROC_NULL
  mine_first = CMPLX(0d0, 0d0, KIND(0d0))
  mine_last = CMPLX(0d0, 0d0, KIND(0d0))
  IF(nlocal > 0) THEN
     mine_first = v(1)
     mine_last = v(nlocal)
     IF(first > 1) THEN
        DO r = rank - 1, 0, -1
           IF((nsite * (r + 1)) / nproc - (nsite * r) / nproc > 0) THEN
              left = r
              EXIT
           END IF
        END DO
     END IF
     IF(first + nlocal - 1 < nsite) THEN
        DO r = rank + 1, nproc - 1
           IF((nsite * (r + 1)) / nproc - (nsite * r) / nproc > 0) THEN
              right = r
              EXIT
           END IF
        END DO
     END IF
  END IF
  CALL MPI_SENDRECV(mine_last, 1, MPI_DOUBLE_COMPLEX, right, 1, &
  &                 from_left, 1, MPI_DOUBLE_COMPLEX, left, 1, comm, MPI_STATUS_IGNORE, ierr)
  CALL MPI_SENDRECV(mine_first, 1, MPI_DOUBLE_COMPLEX, left, 2, &
  &                 from_right, 1, MPI_DOUBLE_COMPLEX, right, 2, comm, MPI_STATUS_IGNORE, ierr)
#endif
  DO i = 1, nlocal
     out(i) = CMPLX(0d0, 0d0, KIND(0d0))
     IF(i > 1) THEN
        out(i) = out(i) - hopping * v(i - 1)
     ELSE
        out(i) = out(i) - hopping * from_left
     END IF
     IF(i < nlocal) THEN
        out(i) = out(i) - hopping * v(i + 1)
     ELSE
        out(i) = out(i) - hopping * from_right
     END IF
  END DO
  IF(ldagger) CONTINUE ! Hermitian: nothing to change
END SUBROUTINE host_matvec
!> r_l(i) = <l_i|v>; here nl = 1 and l_1 = unit vector of the first site.
!! For a general l_i: SUM(CONJG(l_i(:)) * v(:)). With MPI the value must be
!! summed over the processes, so that all of them pass the same r_l.
!! HOST: for a correlation function <psi|A^dagger (z - H)^{-1} B|psi> the
!! right-hand side is B|psi> and r_l(1) = DOT_PRODUCT(a_psi, v) with the
!! vector a_psi = A|psi> computed once and kept in the module.
SUBROUTINE host_project(v, r_l)
  COMPLEX(8),INTENT(IN) :: v(*)
  COMPLEX(8),INTENT(OUT) :: r_l(1)
#if defined(USE_MPI)
  COMPLEX(8) :: mine(1)
  INTEGER :: ierr
  mine(1) = CMPLX(0d0, 0d0, KIND(0d0))
  IF(first == 1 .AND. nlocal > 0) mine(1) = v(1)
  CALL MPI_ALLREDUCE(mine, r_l, 1, MPI_DOUBLE_COMPLEX, MPI_SUM, comm, ierr)
#else
  r_l(1) = v(1)
#endif
END SUBROUTINE host_project
!> Closed form of the demonstration model only (delete with it)
FUNCTION chain_exact_g00(z) RESULT(g)
  COMPLEX(8),INTENT(IN) :: z
  COMPLEX(8) :: g
  REAL(8),PARAMETER :: pi = 3.14159265358979323846d0
  REAL(8) :: th
  INTEGER :: k
  g = CMPLX(0d0, 0d0, KIND(0d0))
  DO k = 1, nsite
     th = DBLE(k) * pi / DBLE(nsite + 1)
     g = g + 2d0 / DBLE(nsite + 1) * SIN(th)**2 / (z + 2d0 * hopping * COS(th))
  END DO
END FUNCTION chain_exact_g00
END MODULE host
! -------------------------------------------------------------- end HOST --
PROGRAM komega_green
  USE komega_bicg, ONLY : komega_BICG_init, komega_BICG_update, &
  &                       komega_BICG_getresidual, komega_BICG_finalize
  USE host
#if !defined(USE_MPI)
  USE komega_host_checks, ONLY : komega_host_probe, komega_host_direct
#endif
  IMPLICIT NONE
  INTEGER,PARAMETER :: nz = 9       !< Number of shifts
  INTEGER,PARAMETER :: nl = 1       !< Number of projected components
  INTEGER,PARAMETER :: itermax = 1000
  REAL(8),PARAMETER :: threshold = 1d-12 !< On the 2-norm of the residual (not relative)
  COMPLEX(8) :: z(nz), x(nl,nz), r_l(nl)
  COMPLEX(8),ALLOCATABLE :: v2(:), v4(:), v12(:), v14(:)
  REAL(8) :: res(nz), err, diff
  INTEGER :: status(3), iz, ierr, nalloc, ifail
#if defined(USE_MPI)
  INTEGER :: ifail_all
#endif
  CHARACTER(32) :: arg
  LOGICAL :: lok
#if !defined(USE_MPI)
  REAL(8) :: adjoint_err, hermitian_err, symmetric_err, scale, err_direct
  COMPLEX(8) :: g_direct
  COMPLEX(8),ALLOCATABLE :: rhs(:)
#endif
  !
#if defined(USE_MPI)
  ! The host owns MPI_INIT / MPI_FINALIZE; Komega calls neither.
  CALL MPI_INIT(ierr)
  comm = MPI_COMM_WORLD
  CALL MPI_COMM_RANK(comm, rank, ierr)
  CALL MPI_COMM_SIZE(comm, nproc, ierr)
#endif
  IF(COMMAND_ARGUMENT_COUNT() >= 1) THEN
     CALL GET_COMMAND_ARGUMENT(1, arg)
     READ(arg,*,IOSTAT=ierr) nsite
     IF(ierr /= 0 .OR. nsite < 1) nsite = 4
  END IF
  CALL host_setup()
  !
  ! Komega solves (z - H) x = rhs: z = omega + i eta, eta > 0 for the
  ! retarded Green's function.
  !
  DO iz = 1, nz
     z(iz) = CMPLX(-2d0 + 0.5d0 * DBLE(iz - 1), 0.25d0, KIND(0d0))
  END DO
  !
  ! v2 = right-hand side, v4 = shadow vector (a copy of v2 is the usual
  ! choice). The four vectors have the local dimension.
  !
#if !defined(USE_MPI)
  !
  ! Test the operator before solving: is the dagger product the adjoint?
  ! (hermitian_err ~ 0: the same product may serve for both; symmetric_err
  ! ~ 0: komega_cocg would do without the adjoint.)
  !
  CALL komega_host_probe(nlocal, host_matvec, adjoint_err, hermitian_err, symmetric_err, scale)
  WRITE(*,'(a,3e9.1,a,e9.1,a)') "# operator: adjoint, Hermitian, symmetric error = ", &
  &  adjoint_err, hermitian_err, symmetric_err, " (scale ", scale, ")"
  IF(.NOT. (adjoint_err <= 1d-10 * scale)) THEN
     WRITE(*,'(a)') "FAILED: the dagger product is not the adjoint of the product"
     STOP 1
  END IF
#endif
  nalloc = MAX(nlocal, 1)
  ALLOCATE(v2(nalloc), v4(nalloc), v12(nalloc), v14(nalloc), STAT=ierr)
  !
  ! An allocation can fail on one process only. All the processes must
  ! agree on it BEFORE the first reduction (host_project, the library):
  ! otherwise the others wait there for the one which has left.
  !
  ifail = 0
  IF(ierr /= 0) ifail = 1
#if defined(USE_MPI)
  CALL MPI_ALLREDUCE(ifail, ifail_all, 1, MPI_INTEGER, MPI_MAX, comm, ierr)
  ifail = ifail_all
#endif
  IF(ifail /= 0) THEN
     IF(rank == 0) WRITE(*,'(a)') "FAILED: allocation of the vectors"
#if defined(USE_MPI)
     CALL MPI_FINALIZE(ierr)
#endif
     STOP 1   ! komega_BICG_init was not called: no finalize here
  END IF
  v2(1:nalloc) = CMPLX(0d0, 0d0, KIND(0d0))
  IF(first == 1 .AND. nlocal > 0) v2(1) = CMPLX(1d0, 0d0, KIND(0d0))
  v4(1:nalloc) = v2(1:nalloc)
  !
  ! The communicator is an optional last argument. Without it the inner
  ! products are not summed over the processes.
  !
#if defined(USE_MPI)
  CALL komega_BICG_init(nlocal, nl, nz, x, z, itermax, threshold, comm)
#else
  CALL komega_BICG_init(nlocal, nl, nz, x, z, itermax, threshold)
#endif
  !
  DO
     !
     ! Order inside one iteration: projection of the CURRENT v2, the two
     ! products, then the update.
     !
     CALL host_project(v2, r_l)
     CALL host_matvec(v2, v12, .FALSE.)  ! v12 = H v2
     CALL host_matvec(v4, v14, .TRUE.)   ! v14 = H^dagger v4
     CALL komega_BICG_update(v12, v2, v14, v4, x, r_l, status)
     !
     ! status(1) < 0: stop; its absolute value is the number of iterations.
     ! The status is the same on all the processes.
     !
     IF(status(1) < 0) EXIT
  END DO
  !
  ! The residuals are meaningful after a converged stop only; ask for them
  ! before finalize.
  !
  IF(status(2) == 0) CALL komega_BICG_getresidual(res)
  CALL komega_BICG_finalize()         ! on every path
  !
  IF(status(2) /= 0) THEN
     !
     ! 1 itermax, 2 alpha diverged, 3 pi_seed zero, 4 residual orthogonal to
     ! the shadow residual, 5 NaN/Inf (3.0.0). status(3): the seed shift, or
     ! the shift which caused the stop. x must not be used.
     !
     IF(rank == 0) WRITE(*,'(a,i0,a,i0,a,i0)') "FAILED: status(2) = ", status(2), &
     &  " at iteration ", ABS(status(1)), ", status(3) = ", status(3)
#if defined(USE_MPI)
     CALL MPI_FINALIZE(ierr)
#endif
     STOP 1
  END IF
  !
  ! x and res are the same on every process.
  !
  err = 0d0
  lok = .TRUE.
#if !defined(USE_MPI)
  !
  ! Reference which does not use Komega: dense solve built from the product.
  ! HOST: keep this for small dimensions only (memory n**2, time n**3 per
  ! shift), e.g. behind IF(nlocal <= 2000), or drop it after the validation.
  !
  ALLOCATE(rhs(nalloc))
  rhs(1:nalloc) = CMPLX(0d0, 0d0, KIND(0d0))
  rhs(1) = CMPLX(1d0, 0d0, KIND(0d0))
  err_direct = 0d0
  DO iz = 1, nz
     ! l = rhs here (G_11); for another projection pass that vector as "l"
     CALL komega_host_direct(nlocal, z(iz), host_matvec, rhs, rhs, g_direct, ierr)
     diff = ABS(x(1,iz) - g_direct)
     IF(ierr /= 0 .OR. .NOT. (diff <= 1d-8)) lok = .FALSE.
     err_direct = MAX(err_direct, diff)
  END DO
  WRITE(*,'(a,e9.2)') "# max |G - G_direct| = ", err_direct
#endif
  DO iz = 1, nz
     diff = ABS(x(1,iz) - chain_exact_g00(z(iz)))
     IF(.NOT. (diff <= 1d-8)) lok = .FALSE.
     err = MAX(err, diff)
     IF(rank == 0) WRITE(*,'(2f9.4,2f19.12,2e10.1)') DBLE(z(iz)), AIMAG(z(iz)), &
     &  DBLE(x(1,iz)), AIMAG(x(1,iz)), res(iz), diff
  END DO
  IF(rank == 0) THEN
     WRITE(*,'(i0,a,i0,a,i0,a,e9.2)') nproc, " processes, nsite ", nsite, ", ", &
     &  ABS(status(1)), " iterations: max |G - G_exact| = ", err
     IF(lok) THEN
        WRITE(*,'(a)') "OK"
     ELSE
        WRITE(*,'(a)') "FAILED"
     END IF
  END IF
#if defined(USE_MPI)
  CALL MPI_FINALIZE(ierr)
#endif
  IF(.NOT. lok) STOP 1
END PROGRAM komega_green
