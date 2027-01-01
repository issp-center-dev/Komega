!
! komega_host_checks.F90 - two checks of the HOST side of a Komega
! integration (the Fortran counterpart of templates/c/komega_host_checks.h).
! They do not call Komega and work with any release of it:
!
!   komega_host_probe  : is the "dagger" product the adjoint of the product?
!                        is the operator Hermitian, or complex symmetric?
!                        (decides which solver may be used)
!   komega_host_direct : dense direct solution of (z - H) x = rhs built from
!                        the product itself, for small dimensions (the
!                        reference of the validation; no LAPACK needed)
!
! Serial vectors only (with MPI: run the checks on one process). This is a
! test helper: it need not stay in the host program once the integration is
! validated. Public domain (CC0).
!
! The product is passed as a procedure with the interface below. A host
! routine with other arguments is wrapped in a few lines, e.g.
!   SUBROUTINE my_matvec(v, out, ldagger)
!     ...
!     out(1:n) = (0d0, 0d0)          ! if the host routine ADDS to its output
!     IF(ldagger) THEN ; CALL host_apply_dagger(v, out)
!     ELSE ; CALL host_apply(v, out) ; END IF
!   END SUBROUTINE
!
MODULE komega_host_checks
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: komega_host_matvec, komega_host_probe, komega_host_direct
  INTEGER,PARAMETER :: dp = KIND(1d0)
  ABSTRACT INTERFACE
     !> out = H v (ldagger = .FALSE.) or out = H^dagger v (.TRUE.); out is
     !! overwritten
     SUBROUTINE komega_host_matvec(v, out, ldagger)
       COMPLEX(KIND(1d0)),INTENT(IN) :: v(*)
       COMPLEX(KIND(1d0)),INTENT(OUT) :: out(*)
       LOGICAL,INTENT(IN) :: ldagger
     END SUBROUTINE komega_host_matvec
  END INTERFACE
CONTAINS
!> Tests the operator with two fixed pseudo-random vectors u, v:
!!   adjoint_err   = |<u|H v> - <H^dagger u|v>|  must be ~1e-14 * scale,
!!                   otherwise the dagger product is not the adjoint;
!!   hermitian_err = |<u|H v> - <H u|v>|         ~0: H is Hermitian (the same
!!                   product may be used for both; real z: komega_cg_c);
!!   symmetric_err = |u^T H v - v^T H u|         ~0: H is complex symmetric
!!                   (komega_cocg needs no adjoint product).
SUBROUTINE komega_host_probe(ndim, matvec, adjoint_err, hermitian_err, symmetric_err, scale)
  INTEGER,INTENT(IN) :: ndim
  PROCEDURE(komega_host_matvec) :: matvec
  REAL(dp),INTENT(OUT) :: adjoint_err, hermitian_err, symmetric_err, scale
  COMPLEX(dp),ALLOCATABLE :: u(:), v(:), hu(:), hv(:), hdu(:)
  INTEGER :: i, n
  n = MAX(ndim, 1)
  ALLOCATE(u(n), v(n), hu(n), hv(n), hdu(n))
  DO i = 1, n
     ! fixed, non-periodic values in (-1, 1): reproducible without a seed
     u(i) = CMPLX(SIN(1.3d0 * DBLE(i) + 0.4d0), COS(2.9d0 * DBLE(i) + 1.7d0), dp)
     v(i) = CMPLX(COS(0.7d0 * DBLE(i) + 2.1d0), SIN(3.1d0 * DBLE(i) + 0.3d0), dp)
  END DO
  CALL matvec(v, hv, .FALSE.)
  CALL matvec(u, hu, .FALSE.)
  CALL matvec(u, hdu, .TRUE.)
  adjoint_err = ABS(DOT_PRODUCT(u(1:ndim), hv(1:ndim)) - DOT_PRODUCT(hdu(1:ndim), v(1:ndim)))
  hermitian_err = ABS(DOT_PRODUCT(u(1:ndim), hv(1:ndim)) - DOT_PRODUCT(hu(1:ndim), v(1:ndim)))
  symmetric_err = ABS(SUM(u(1:ndim) * hv(1:ndim)) - SUM(v(1:ndim) * hu(1:ndim)))
  scale = SQRT(SUM(ABS(u(1:ndim))**2)) * SQRT(SUM(ABS(hv(1:ndim))**2))
  DEALLOCATE(u, v, hu, hv, hdu)
END SUBROUTINE komega_host_probe
!> g = <l|(z - H)^{-1}|rhs> by Gaussian elimination with partial pivoting on
!! the dense matrix built column by column from the product. ierr = 0, or 1
!! if (z - H) is singular. Memory ndim**2, time ndim**3: small ndim only.
SUBROUTINE komega_host_direct(ndim, z, matvec, rhs, l, g, ierr)
  INTEGER,INTENT(IN) :: ndim
  COMPLEX(dp),INTENT(IN) :: z, rhs(ndim), l(ndim)
  PROCEDURE(komega_host_matvec) :: matvec
  COMPLEX(dp),INTENT(OUT) :: g
  INTEGER,INTENT(OUT) :: ierr
  COMPLEX(dp),ALLOCATABLE :: a(:,:), b(:), e(:), col(:), row(:)
  COMPLEX(dp) :: f
  INTEGER :: i, j, p
  ierr = 0
  g = CMPLX(0d0, 0d0, dp)
  ALLOCATE(a(ndim,ndim), b(ndim), e(ndim), col(ndim), row(ndim))
  DO j = 1, ndim
     e(1:ndim) = CMPLX(0d0, 0d0, dp)
     e(j) = CMPLX(1d0, 0d0, dp)
     CALL matvec(e, col, .FALSE.)
     a(1:ndim,j) = -col(1:ndim)
     a(j,j) = a(j,j) + z
  END DO
  b(1:ndim) = rhs(1:ndim)
  DO j = 1, ndim
     p = j - 1 + MAXLOC(ABS(a(j:ndim,j)), 1)
     IF(.NOT. (ABS(a(p,j)) > 0d0)) THEN
        ierr = 1
        RETURN
     END IF
     IF(p /= j) THEN
        row(1:ndim) = a(j,1:ndim)
        a(j,1:ndim) = a(p,1:ndim)
        a(p,1:ndim) = row(1:ndim)
        f = b(j)
        b(j) = b(p)
        b(p) = f
     END IF
     DO i = j + 1, ndim
        f = a(i,j) / a(j,j)
        a(i,j:ndim) = a(i,j:ndim) - f * a(j,j:ndim)
        b(i) = b(i) - f * b(j)
     END DO
  END DO
  DO j = ndim, 1, -1
     b(j) = (b(j) - SUM(a(j,j+1:ndim) * b(j+1:ndim))) / a(j,j)
  END DO
  g = DOT_PRODUCT(l(1:ndim), b(1:ndim))
  DEALLOCATE(a, b, e, col, row)
END SUBROUTINE komega_host_direct
END MODULE komega_host_checks
