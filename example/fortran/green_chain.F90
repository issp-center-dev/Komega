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
!
!> Example of calling the shifted BiCG solver of Komega from Fortran:
!! the local Green's function of a tight-binding chain with an absorbing end,
!!
!!     G(omega) = <i0| (omega + i eta - H)^{-1} |i0>,
!!
!! for many frequencies at once (the same model as example/c/green_chain.c).
!! The library never sees the matrix: this program computes the products
!! H v and H^dagger v in the loop ("reverse communication"). The result is
!! compared with a direct solution of the tridiagonal system.
!! See the tutorial in the manual of the Komega library.
!
! [model]
MODULE chain
  !
  IMPLICIT NONE
  !
  INTEGER,PARAMETER :: nsite = 100       !< Number of sites = dimension of the vectors
  INTEGER,PARAMETER :: site0 = nsite / 2 + 1 !< The site i0 of the Green's function
  REAL(8),PARAMETER :: hopping = 1d0     !< H_{i,i+1} = H_{i+1,i} = -hopping
  REAL(8),PARAMETER :: gamma = 0.5d0     !< H_{N,N} = -i gamma: absorbing end, H is not Hermitian
  !
CONTAINS
!
!> out = H v (ldagger = .FALSE.) or H^dagger v (.TRUE.: the sign of the
!! absorbing term changes)
!
SUBROUTINE matvec(v, out, ldagger)
  !
  COMPLEX(8),INTENT(IN) :: v(nsite)
  COMPLEX(8),INTENT(OUT) :: out(nsite)
  LOGICAL,INTENT(IN) :: ldagger
  !
  INTEGER :: i
  !
  DO i = 1, nsite
     out(i) = CMPLX(0d0, 0d0, KIND(0d0))
     IF(i > 1) out(i) = out(i) - hopping * v(i - 1)
     IF(i < nsite) out(i) = out(i) - hopping * v(i + 1)
  END DO
  IF(ldagger) THEN
     out(nsite) = out(nsite) + CMPLX(0d0, gamma, KIND(0d0)) * v(nsite)
  ELSE
     out(nsite) = out(nsite) - CMPLX(0d0, gamma, KIND(0d0)) * v(nsite)
  END IF
  !
END SUBROUTINE matvec
!
!> <i0|(z - H)^{-1}|i0> by Gaussian elimination of the tridiagonal matrix
!
FUNCTION direct(z) RESULT(x)
  !
  COMPLEX(8),INTENT(IN) :: z
  COMPLEX(8) :: x
  !
  COMPLEX(8) :: diag(nsite), rhs(nsite), f
  INTEGER :: i
  !
  diag(1:nsite) = z
  diag(nsite) = diag(nsite) + CMPLX(0d0, gamma, KIND(0d0))
  rhs(1:nsite) = CMPLX(0d0, 0d0, KIND(0d0))
  rhs(site0) = CMPLX(1d0, 0d0, KIND(0d0))
  ! The off-diagonal elements of (z - H) are +hopping
  DO i = 2, nsite
     f = hopping / diag(i - 1)
     diag(i) = diag(i) - f * hopping
     rhs(i) = rhs(i) - f * rhs(i - 1)
  END DO
  x = rhs(nsite) / diag(nsite)
  DO i = nsite - 1, site0, -1
     x = (rhs(i) - hopping * x) / diag(i)
  END DO
  !
END FUNCTION direct
!
END MODULE chain
! [model-end]
!
!> Main program
!
PROGRAM green_chain
  !
  ! [use]
  USE komega_bicg, ONLY : komega_BICG_init, komega_BICG_update, &
  &                       komega_BICG_getresidual, komega_BICG_finalize
  ! [use-end]
  USE chain, ONLY : nsite, site0, matvec, direct
  !
  IMPLICIT NONE
  !
  INTEGER,PARAMETER :: nz = 11      !< Number of frequencies
  INTEGER,PARAMETER :: nl = 1       !< One projected component: <i0|x>
  INTEGER,PARAMETER :: itermax = 1000
  REAL(8),PARAMETER :: threshold = 1d-10
  !
  COMPLEX(8) :: z(nz), x(nl,nz), r_l(nl)
  COMPLEX(8) :: v2(nsite), v4(nsite), v12(nsite), v14(nsite)
  REAL(8) :: res(nz), err, diff
  INTEGER :: status(3), iter, iz
  LOGICAL :: lok
  !
  ! [setup]
  ! Frequencies omega_k + i eta, equally spaced in [-2.5, 2.5]
  !
  DO iz = 1, nz
     z(iz) = CMPLX(-2.5d0 + 5d0 * DBLE(iz - 1) / DBLE(nz - 1), 0.1d0, KIND(0d0))
  END DO
  !
  ! v2 = right-hand side |i0>, v4 = the shadow vector (here the same vector)
  !
  v2(1:nsite) = CMPLX(0d0, 0d0, KIND(0d0))
  v2(site0) = CMPLX(1d0, 0d0, KIND(0d0))
  v4(1:nsite) = v2(1:nsite)
  !
  CALL komega_BICG_init(nsite, nl, nz, x, z, itermax, threshold)
  ! [setup-end]
  !
  ! [loop]
  DO iter = 1, itermax
     !
     ! Projection of the residual vector: only <i0|x> is wanted
     !
     r_l(1) = v2(site0)
     !
     ! The two products with the matrix, done by the caller
     !
     CALL matvec(v2, v12, .FALSE.)
     CALL matvec(v4, v14, .TRUE.)
     !
     CALL komega_BICG_update(v12, v2, v14, v4, x, r_l, status)
     !
     IF(status(1) < 0) EXIT
     !
  END DO
  ! [loop-end]
  !
  ! [result]
  IF(status(2) /= 0) THEN
     WRITE(*,'(a,i0,a,i0)') "FAILED: status(2) = ", status(2), &
     &                      " at iteration ", ABS(status(1))
     CALL komega_BICG_finalize()
     STOP 1
  END IF
  WRITE(*,'(a,i0,a)') "Converged in ", ABS(status(1)), " iterations"
  !
  CALL komega_BICG_getresidual(res)
  CALL komega_BICG_finalize()
  ! [result-end]
  !
  WRITE(*,'(a)') "#    omega       Re G          Im G       residual"
  err = 0d0
  lok = .TRUE.
  DO iz = 1, nz
     WRITE(*,'(f10.4,2e14.6,e10.1)') DBLE(z(iz)), DBLE(x(1,iz)), AIMAG(x(1,iz)), res(iz)
     diff = ABS(x(1,iz) - direct(z(iz)))
     !
     ! Every error is tested by itself, with a negated comparison:
     ! MAX can drop a NaN, and "diff >= 1d-8" is false for a NaN.
     !
     IF(.NOT. (diff < 1d-8)) lok = .FALSE.
     err = MAX(err, diff)
  END DO
  WRITE(*,'(a,e9.2)') "max |G - G_direct| = ", err
  !
  IF(.NOT. lok) THEN
     WRITE(*,'(a)') "FAILED: an error is not below 1e-8 (or is NaN)"
     STOP 1
  END IF
  WRITE(*,'(a)') "OK"
  !
END PROGRAM green_chain
