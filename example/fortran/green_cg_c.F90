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
!> Smallest example of the shifted CG solver for a complex Hermitian matrix
!! and real shifts (module komega_cg_c):
!!
!!     x_a(z_k) = <l_a| (z_k - H)^{-1} |i0>,   l_1 = i0, l_2 = i0 + 1,
!!
!! for a tight-binding chain whose hopping carries a phase,
!! H_{i,i+1} = -t exp(i phi) = CONJG(H_{i+1,i}), and several z_k below the
!! spectrum of H (z - H must be definite for CG). The vectors are COMPLEX(8),
!! the shifts REAL(8). The result is compared with a direct solution.
!! See the tutorial in the manual of the Komega library.
!
PROGRAM green_cg_c
  !
  USE komega_cg_c, ONLY : komega_CG_C_init, komega_CG_C_update, &
  &                       komega_CG_C_getresidual, komega_CG_C_finalize
  !
  IMPLICIT NONE
  !
  INTEGER,PARAMETER :: nsite = 100, site0 = nsite / 2 + 1
  INTEGER,PARAMETER :: nz = 5, nl = 2, itermax = 1000
  REAL(8),PARAMETER :: hopping = 1d0, phi = 0.3d0, threshold = 1d-10
  !
  REAL(8) :: z(nz), res(nz), err, diff
  COMPLEX(8) :: x(nl,nz), r_l(nl), v2(nsite), v12(nsite), up, ref(nl)
  INTEGER :: status(3), iter, iz, i, il
  LOGICAL :: lok
  !
  up = hopping * CMPLX(COS(phi), SIN(phi), KIND(0d0))   ! H_{i,i+1} = -up
  !
  DO iz = 1, nz
     z(iz) = -4d0 + 1.5d0 * DBLE(iz - 1) / DBLE(nz - 1)
  END DO
  !
  ! [loop]
  v2(1:nsite) = CMPLX(0d0, 0d0, KIND(0d0))
  v2(site0) = CMPLX(1d0, 0d0, KIND(0d0))   ! right-hand side |i0>
  !
  CALL komega_CG_C_init(nsite, nl, nz, x, z, itermax, threshold)
  !
  DO iter = 1, itermax
     !
     r_l(1) = v2(site0)                ! projections <l_a|v2>
     r_l(2) = v2(site0 + 1)
     !
     DO i = 1, nsite                   ! v12 = H v2, done by the caller
        v12(i) = CMPLX(0d0, 0d0, KIND(0d0))
        IF(i > 1) v12(i) = v12(i) - CONJG(up) * v2(i - 1)
        IF(i < nsite) v12(i) = v12(i) - up * v2(i + 1)
     END DO
     !
     CALL komega_CG_C_update(v12, v2, x, r_l, status)
     !
     IF(status(1) < 0) EXIT
     !
  END DO
  ! [loop-end]
  !
  IF(status(2) /= 0) THEN
     WRITE(*,'(a,i0,a,i0)') "FAILED: status(2) = ", status(2), &
     &                      " at iteration ", ABS(status(1))
     CALL komega_CG_C_finalize()
     STOP 1
  END IF
  WRITE(*,'(a,i0,a)') "Converged in ", ABS(status(1)), " iterations"
  !
  CALL komega_CG_C_getresidual(res)
  CALL komega_CG_C_finalize()
  !
  WRITE(*,'(a)') "#        z       Re x_1        Im x_1        Re x_2        Im x_2    residual"
  err = 0d0
  lok = .TRUE.
  DO iz = 1, nz
     WRITE(*,'(f10.4,4e14.6,e10.1)') z(iz), DBLE(x(1,iz)), AIMAG(x(1,iz)), &
     &                               DBLE(x(2,iz)), AIMAG(x(2,iz)), res(iz)
     CALL direct(z(iz), ref)
     DO il = 1, nl
        diff = ABS(x(il,iz) - ref(il))
        IF(.NOT. (diff < 1d-8)) lok = .FALSE.   ! false also for a NaN
        err = MAX(err, diff)
     END DO
  END DO
  WRITE(*,'(a,e9.2)') "max |x - x_direct| = ", err
  !
  IF(.NOT. lok) THEN
     WRITE(*,'(a)') "FAILED: an error is not below 1e-8 (or is NaN)"
     STOP 1
  END IF
  WRITE(*,'(a)') "OK"
  !
CONTAINS
!
!> Components i0 and i0 + 1 of (z - H)^{-1}|i0> by Gaussian elimination of
!! the tridiagonal matrix: (z - H)_{j,j-1} = CONJG(up), (z - H)_{j,j+1} = up
!
SUBROUTINE direct(z0, y0)
  !
  REAL(8),INTENT(IN) :: z0
  COMPLEX(8),INTENT(OUT) :: y0(nl)
  !
  COMPLEX(8) :: d(nsite), y(nsite), f
  INTEGER :: j
  !
  d(1:nsite) = CMPLX(z0, 0d0, KIND(0d0))
  y(1:nsite) = CMPLX(0d0, 0d0, KIND(0d0))
  y(site0) = CMPLX(1d0, 0d0, KIND(0d0))
  DO j = 2, nsite
     f = CONJG(up) / d(j - 1)
     d(j) = d(j) - f * up
     y(j) = y(j) - f * y(j - 1)
  END DO
  y(nsite) = y(nsite) / d(nsite)
  DO j = nsite - 1, site0, -1
     y(j) = (y(j) - up * y(j + 1)) / d(j)
  END DO
  y0(1) = y(site0)
  y0(2) = y(site0 + 1)
  !
END SUBROUTINE direct
!
END PROGRAM green_cg_c
