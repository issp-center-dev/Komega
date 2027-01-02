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
!> Smallest example of the shifted COCG solver for a real symmetric matrix
!! and complex shifts (module komega_cocg): the local Green's function
!!
!!     G(omega_k) = <i0| (omega_k + i eta - H)^{-1} |i0>
!!
!! of an open tight-binding chain. One product H v per iteration is enough
!! (the shifted BiCG solver of green_chain.F90 needs two), because H is
!! symmetric: H^T = H. The vectors and the shifts are COMPLEX(8).
!! The result is compared with a direct solution.
!! See the tutorial in the manual of the Komega library.
!
PROGRAM green_cocg
  !
  USE komega_cocg, ONLY : komega_COCG_init, komega_COCG_update, &
  &                       komega_COCG_getresidual, komega_COCG_finalize
  !
  IMPLICIT NONE
  !
  INTEGER,PARAMETER :: nsite = 100, site0 = nsite / 2 + 1
  INTEGER,PARAMETER :: nz = 11, nl = 1, itermax = 1000
  REAL(8),PARAMETER :: hopping = 1d0, threshold = 1d-10
  !
  REAL(8) :: res(nz), err, diff
  COMPLEX(8) :: z(nz), x(nl,nz), r_l(nl), v2(nsite), v12(nsite)
  INTEGER :: status(3), iter, iz, i
  LOGICAL :: lok
  !
  ! Frequencies omega_k + i eta, equally spaced in [-2.5, 2.5]
  !
  DO iz = 1, nz
     z(iz) = CMPLX(-2.5d0 + 5d0 * DBLE(iz - 1) / DBLE(nz - 1), 0.1d0, KIND(0d0))
  END DO
  !
  ! [loop]
  v2(1:nsite) = CMPLX(0d0, 0d0, KIND(0d0))
  v2(site0) = CMPLX(1d0, 0d0, KIND(0d0))   ! right-hand side |i0>
  !
  CALL komega_COCG_init(nsite, nl, nz, x, z, itermax, threshold)
  !
  DO iter = 1, itermax
     !
     r_l(1) = v2(site0)                ! projection <i0|v2>
     !
     DO i = 1, nsite                   ! v12 = H v2, done by the caller
        v12(i) = CMPLX(0d0, 0d0, KIND(0d0))
        IF(i > 1) v12(i) = v12(i) - hopping * v2(i - 1)
        IF(i < nsite) v12(i) = v12(i) - hopping * v2(i + 1)
     END DO
     !
     CALL komega_COCG_update(v12, v2, x, r_l, status)
     !
     IF(status(1) < 0) EXIT
     !
  END DO
  ! [loop-end]
  !
  IF(status(2) /= 0) THEN
     WRITE(*,'(a,i0,a,i0)') "FAILED: status(2) = ", status(2), &
     &                      " at iteration ", ABS(status(1))
     CALL komega_COCG_finalize()
     STOP 1
  END IF
  WRITE(*,'(a,i0,a)') "Converged in ", ABS(status(1)), " iterations"
  !
  CALL komega_COCG_getresidual(res)
  CALL komega_COCG_finalize()
  !
  WRITE(*,'(a)') "#    omega       Re G          Im G       residual"
  err = 0d0
  lok = .TRUE.
  DO iz = 1, nz
     WRITE(*,'(f10.4,2e14.6,e10.1)') DBLE(z(iz)), DBLE(x(1,iz)), AIMAG(x(1,iz)), res(iz)
     diff = ABS(x(1,iz) - direct(z(iz)))
     IF(.NOT. (diff < 1d-8)) lok = .FALSE.   ! false also for a NaN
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
CONTAINS
!
!> <i0|(z - H)^{-1}|i0> by Gaussian elimination of the tridiagonal matrix
!! (its off-diagonal elements are +hopping)
!
FUNCTION direct(z0) RESULT(y0)
  !
  COMPLEX(8),INTENT(IN) :: z0
  COMPLEX(8) :: y0
  !
  COMPLEX(8) :: d(nsite), y(nsite), f
  INTEGER :: j
  !
  d(1:nsite) = z0
  y(1:nsite) = CMPLX(0d0, 0d0, KIND(0d0))
  y(site0) = CMPLX(1d0, 0d0, KIND(0d0))
  DO j = 2, nsite
     f = hopping / d(j - 1)
     d(j) = d(j) - f * hopping
     y(j) = y(j) - f * y(j - 1)
  END DO
  y(nsite) = y(nsite) / d(nsite)
  DO j = nsite - 1, site0, -1
     y(j) = (y(j) - hopping * y(j + 1)) / d(j)
  END DO
  y0 = y(site0)
  !
END FUNCTION direct
!
END PROGRAM green_cocg
