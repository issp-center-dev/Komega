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
!> Example of the solver objects of the shifted BiCG solver from Fortran
!! (experimental interface of the module komega_bicg): local Green's functions
!!
!!     G(omega) = <i0| (omega + i eta - H)^{-1} |i0>
!!
!! of two different tight-binding chains with an absorbing end, calculated
!! in one process (the same models as example/c/green_pair.c). The program
!!
!!   1. calls komega_bicg_green: the whole solve, with the products H v and
!!      H^dagger v given as functions which return an error code,
!!   2. advances two solves in turn, one iteration each, through two
!!      objects of TYPE(komega_bicg_solver),
!!
!! and compares the results with a direct solution of the tridiagonal
!! systems. See the tutorial in the manual of the Komega library.
!
! [model]
MODULE chain_pair
  !
  USE ISO_C_BINDING
  !
  IMPLICIT NONE
  !
  INTEGER,PARAMETER :: nmax = 120   !< Largest number of sites
  !
  TYPE chain_t
     INTEGER :: nsite       !< Number of sites = dimension of the vectors
     INTEGER :: site0       !< The site i0 of the Green's function
     REAL(8) :: hopping     !< H_{i,i+1} = H_{i+1,i} = -hopping
     REAL(8) :: gamma       !< H_{N,N} = -i gamma: absorbing end, H is not Hermitian
  END TYPE chain_t
  !
CONTAINS
! [model-end]
!
! [callbacks]
!> hv = H v. The routines given to komega_bicg_green are BIND(C) functions
!! which return 0, or another value for an error; ctx is the address given
!! to komega_bicg_green (here: of the chain).
!
FUNCTION chain_matvec(ctx, ndim, v, hv) RESULT(ierr) BIND(C)
  !
  TYPE(C_PTR),VALUE :: ctx
  INTEGER(C_INT64_T),VALUE :: ndim
  COMPLEX(C_DOUBLE_COMPLEX),INTENT(IN) :: v(*)
  COMPLEX(C_DOUBLE_COMPLEX),INTENT(INOUT) :: hv(*)
  INTEGER(C_INT) :: ierr
  !
  TYPE(chain_t),POINTER :: c
  !
  ierr = 1
  IF(.NOT. C_ASSOCIATED(ctx)) RETURN
  CALL C_F_POINTER(ctx, c)
  IF(ndim /= INT(c%nsite, C_INT64_T)) RETURN
  CALL product(c, .FALSE., v, hv)
  ierr = 0
  !
END FUNCTION chain_matvec
!
!> hv = H^dagger v
!
FUNCTION chain_matvec_adj(ctx, ndim, v, hv) RESULT(ierr) BIND(C)
  !
  TYPE(C_PTR),VALUE :: ctx
  INTEGER(C_INT64_T),VALUE :: ndim
  COMPLEX(C_DOUBLE_COMPLEX),INTENT(IN) :: v(*)
  COMPLEX(C_DOUBLE_COMPLEX),INTENT(INOUT) :: hv(*)
  INTEGER(C_INT) :: ierr
  !
  TYPE(chain_t),POINTER :: c
  !
  ierr = 1
  IF(.NOT. C_ASSOCIATED(ctx)) RETURN
  CALL C_F_POINTER(ctx, c)
  IF(ndim /= INT(c%nsite, C_INT64_T)) RETURN
  CALL product(c, .TRUE., v, hv)
  ierr = 0
  !
END FUNCTION chain_matvec_adj
!
!> r_l(1) = <i0|v>: the component at the site i0
!
FUNCTION chain_project(ctx, ndim, nl, v, r_l) RESULT(ierr) BIND(C)
  !
  TYPE(C_PTR),VALUE :: ctx
  INTEGER(C_INT64_T),VALUE :: ndim
  INTEGER(C_INT),VALUE :: nl
  COMPLEX(C_DOUBLE_COMPLEX),INTENT(IN) :: v(*)
  COMPLEX(C_DOUBLE_COMPLEX),INTENT(INOUT) :: r_l(*)
  INTEGER(C_INT) :: ierr
  !
  TYPE(chain_t),POINTER :: c
  !
  ierr = 2
  IF(.NOT. C_ASSOCIATED(ctx)) RETURN
  CALL C_F_POINTER(ctx, c)
  IF(nl /= 1 .OR. ndim /= INT(c%nsite, C_INT64_T)) RETURN
  r_l(1) = v(c%site0)
  ierr = 0
  !
END FUNCTION chain_project
! [callbacks-end]
!
!> out = H v (ldagger = .FALSE.) or H^dagger v (.TRUE.: the sign of the
!! absorbing term changes)
!
SUBROUTINE product(c, ldagger, v, out)
  !
  TYPE(chain_t),INTENT(IN) :: c
  LOGICAL,INTENT(IN) :: ldagger
  COMPLEX(8),INTENT(IN) :: v(*)
  COMPLEX(8),INTENT(INOUT) :: out(*)
  !
  INTEGER :: i, n
  !
  n = c%nsite
  DO i = 1, n
     out(i) = CMPLX(0d0, 0d0, KIND(0d0))
     IF(i > 1) out(i) = out(i) - c%hopping * v(i - 1)
     IF(i < n) out(i) = out(i) - c%hopping * v(i + 1)
  END DO
  IF(ldagger) THEN
     out(n) = out(n) + CMPLX(0d0, c%gamma, KIND(0d0)) * v(n)
  ELSE
     out(n) = out(n) - CMPLX(0d0, c%gamma, KIND(0d0)) * v(n)
  END IF
  !
END SUBROUTINE product
!
!> <i0|(z - H)^{-1}|i0> by Gaussian elimination of the tridiagonal matrix
!
FUNCTION direct(c, z) RESULT(x)
  !
  TYPE(chain_t),INTENT(IN) :: c
  COMPLEX(8),INTENT(IN) :: z
  COMPLEX(8) :: x
  !
  COMPLEX(8) :: diag(nmax), rhs(nmax), f
  INTEGER :: i, n
  !
  n = c%nsite
  diag(1:n) = z
  diag(n) = diag(n) + CMPLX(0d0, c%gamma, KIND(0d0))
  rhs(1:n) = CMPLX(0d0, 0d0, KIND(0d0))
  rhs(c%site0) = CMPLX(1d0, 0d0, KIND(0d0))
  ! The off-diagonal elements of (z - H) are +hopping
  DO i = 2, n
     f = c%hopping / diag(i - 1)
     diag(i) = diag(i) - f * c%hopping
     rhs(i) = rhs(i) - f * rhs(i - 1)
  END DO
  x = rhs(n) / diag(n)
  DO i = n - 1, c%site0, -1
     x = (rhs(i) - c%hopping * x) / diag(i)
  END DO
  !
END FUNCTION direct
!
END MODULE chain_pair
!
!> Main program
!
PROGRAM green_pair
  !
  ! [use]
  USE ISO_C_BINDING
  USE komega_bicg, ONLY : komega_bicg_solver, komega_bicg_solver_create, &
  &                       komega_bicg_solver_step, komega_bicg_solver_destroy, &
  &                       komega_bicg_green
  ! [use-end]
  USE chain_pair
  !
  IMPLICIT NONE
  !
  INTEGER,PARAMETER :: nz = 41      !< Number of frequencies
  INTEGER,PARAMETER :: nl = 1       !< One projected component: <i0|x>
  INTEGER,PARAMETER :: itermax = 2000
  REAL(8),PARAMETER :: threshold = 1d-10
  !
  TYPE(chain_t),TARGET :: ca, cb
  TYPE(komega_bicg_solver) :: sa, sb
  COMPLEX(8) :: z(nz), ga(nl,nz), gb(nl,nz), rhs_a(nmax), rhs_b(nmax), ra(nl), rb(nl)
  COMPLEX(8) :: va2(nmax), va4(nmax), va12(nmax), va14(nmax)
  COMPLEX(8) :: vb2(nmax), vb4(nmax), vb12(nmax), vb14(nmax)
  REAL(8) :: res(nz), err_a, err_b
  INTEGER :: status(3), sta(3), stb(3), info, iz, cb_code
  !
  ca = chain_t(100, 51, 1d0, 0.5d0)
  cb = chain_t(120, 31, 0.7d0, 1d0)
  DO iz = 1, nz
     z(iz) = CMPLX(-2d0 + 4d0 * DBLE(iz - 1) / DBLE(nz - 1), 0.1d0, KIND(0d0))
  END DO
  rhs_a(1:nmax) = CMPLX(0d0, 0d0, KIND(0d0))
  rhs_b(1:nmax) = CMPLX(0d0, 0d0, KIND(0d0))
  rhs_a(ca%site0) = CMPLX(1d0, 0d0, KIND(0d0))
  rhs_b(cb%site0) = CMPLX(1d0, 0d0, KIND(0d0))
  !
  ! 1. The whole solve in one call
  !
  ! [green]
  CALL komega_bicg_green(INT(ca%nsite, C_INT64_T), nl, nz, z, rhs_a, ga, itermax, threshold, &
  &                      chain_matvec, chain_matvec_adj, status, &
  &                      project = chain_project, ctx = C_LOC(ca), res = res, &
  &                      cb_code = cb_code)
  IF(status(2) /= 0) THEN
     WRITE(*,'(a,i0,a,i0,a)') "komega_bicg_green stopped with the code ", status(2), &
     &                        " after ", ABS(status(1)), " iterations"
     STOP 1
  END IF
  ! [green-end]
  err_a = 0d0
  DO iz = 1, nz
     err_a = MAX(err_a, ABS(ga(1,iz) - direct(ca, z(iz))))
  END DO
  WRITE(*,'(a,i4,a,es8.1)') "1. komega_bicg_green : ", ABS(status(1)), &
  &                         " iterations, max |G - G_direct| = ", err_a
  IF(.NOT. err_a < 1d-7) STOP 1
  !
  ! 2. Two solves in turn
  !
  ! [objects]
  CALL komega_bicg_solver_create(sa, INT(ca%nsite, C_INT64_T), nl, nz, ga, z, itermax, threshold, info)
  IF(info == 0) &
  &  CALL komega_bicg_solver_create(sb, INT(cb%nsite, C_INT64_T), nl, nz, gb, z, itermax, threshold, info)
  IF(info /= 0) THEN
     WRITE(*,'(a,i0)') "komega_bicg_solver_create failed: ", info
     CALL komega_bicg_solver_destroy(sa)
     CALL komega_bicg_solver_destroy(sb)
     STOP 1
  END IF
  !
  ! Residual and shadow residual start from the right-hand side
  !
  va2(1:nmax) = rhs_a(1:nmax)
  va4(1:nmax) = rhs_a(1:nmax)
  vb2(1:nmax) = rhs_b(1:nmax)
  vb4(1:nmax) = rhs_b(1:nmax)
  sta(1:3) = 0
  stb(1:3) = 0
  !
  DO WHILE(sta(1) >= 0 .OR. stb(1) >= 0)
     IF(sta(1) >= 0) THEN
        ra(1) = va2(ca%site0)
        CALL product(ca, .FALSE., va2, va12)
        CALL product(ca, .TRUE., va4, va14)
        CALL komega_bicg_solver_step(sa, va12, va2, va14, va4, ga, ra, sta)
     END IF
     IF(stb(1) >= 0) THEN
        rb(1) = vb2(cb%site0)
        CALL product(cb, .FALSE., vb2, vb12)
        CALL product(cb, .TRUE., vb4, vb14)
        CALL komega_bicg_solver_step(sb, vb12, vb2, vb14, vb4, gb, rb, stb)
     END IF
  END DO
  CALL komega_bicg_solver_destroy(sa)
  CALL komega_bicg_solver_destroy(sb)
  ! [objects-end]
  IF(sta(2) /= 0 .OR. stb(2) /= 0) THEN
     WRITE(*,'(a,i0,a,i0)') "the solves stopped with the codes ", sta(2), " and ", stb(2)
     STOP 1
  END IF
  err_a = 0d0
  err_b = 0d0
  DO iz = 1, nz
     err_a = MAX(err_a, ABS(ga(1,iz) - direct(ca, z(iz))))
     err_b = MAX(err_b, ABS(gb(1,iz) - direct(cb, z(iz))))
  END DO
  WRITE(*,'(a,i4,a,i0,a,es8.1,a,es8.1)') "2. two solver objects: ", ABS(sta(1)), " and ", &
  &  ABS(stb(1)), " iterations, max |G - G_direct| = ", err_a, ",", err_b
  IF(.NOT. (err_a < 1d-7 .AND. err_b < 1d-7)) STOP 1
  !
  WRITE(*,'(a)') "green_pair: OK"
  !
END PROGRAM green_pair
