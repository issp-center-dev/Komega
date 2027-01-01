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
! Routines for COCG
!
! komega_cg_r.F90, komega_cg_c.F90 and komega_cocg.F90 are the same text
! except for the following. After editing one of them, apply the change to
! the other two and compare, e.g.
!   sed 's/CG_C/CG_R/g;s/cg_c/cg_r/g' komega_cg_c.F90 | diff - komega_cg_r.F90
! (only the differences listed here, and this comment, should remain).
!
!                        cg_r           cg_c           cocg
!   H                    real symm.     Hermitian      complex symm.
!   vectors (x, r, r_l)  REAL(8)        COMPLEX(8)     COMPLEX(8)
!   shifts z, alpha,     REAL(8)        REAL(8)        COMPLEX(8)
!     beta, rho, pi
!   state modules        komega_vals_r  komega_vals_r  komega_vals_c
!                        komega_vecs_r  komega_vecs_c  komega_vecs_c
!   rho, <r|(z-H)r>      ddotMPI        zdotcMPI       zdotuMPI (r^T r,
!                                       (real part)      not conjugated)
!   residual norm        ddotMPI        zdotcMPI       zdotcMPI
!   BLAS for vectors     dcopy, dscal,  zcopy, zscal,  zcopy, zscal,
!                        daxpy          zaxpy          zaxpy
!   real scalar times    as it is       CMPLX(...)     as it is
!     a vector (BLAS)                                  (complex scalar)
!   finite check of      komega_        _r (scalars)   komega_
!     arrays             finite_r       _c (vectors)   finite_c
!   constants 0, 1       0d0, 1d0       0d0 / CMPLX    CMPLX(...)
!   breakdown code 4     no (rho =      no             yes: rho = r^T r
!     (rho = 0)          |r|^2 > 0)                    can vanish
!
! komega_bicg.F90 has the same steps with the shadow residual (v4, v14, v5)
! and the diagnostics in addition; it is kept identical to the copy in HPhi.
!
MODULE komega_cocg
  !
  PRIVATE
  !
  PUBLIC komega_COCG_init, komega_COCG_restart, komega_COCG_update, komega_COCG_getcoef, &
  &      komega_COCG_getvec, komega_COCG_finalize, komega_COCG_getresidual
  !
  ! Residual norm of each converged shift, at the iteration where it converged
  ! (0 if it was frozen while the restart data were replayed).
  ! x, pi and pi_old of a converged shift are not updated any more.
  !
  REAL(8),ALLOCATABLE,SAVE :: res_conv(:)
#if defined(__KOMEGA_THREAD)
  !$OMP THREADPRIVATE(res_conv)
#endif
  !
CONTAINS
!>
!! Stop the iteration with a breakdown (status(2) = 2, 3, 4) or because NaN
!! or Inf appeared (status(2) = 5).
!! lstored = .FALSE.: the iteration stopped before its restart data were
!! stored, and defined values are left there.
!!
SUBROUTINE komega_COCG_set_failure(status, code, lstored)
  !
  USE komega_parameter, ONLY : iter, itermax, nl, iz_seed
  USE komega_vals_c, ONLY : alpha_save, beta_save
  USE komega_vecs_c, ONLY : r_l_save
  !
  IMPLICIT NONE
  !
  INTEGER,INTENT(INOUT) :: status(3)
  INTEGER,INTENT(IN) :: code
  LOGICAL,INTENT(IN) :: lstored
  !
  status(1) = - iter
  status(2) = code
  IF(status(3) == 0) status(3) = iz_seed
  !
  IF(.NOT. lstored .AND. itermax > 0 .AND. iter >= 1 .AND. iter <= itermax) THEN
     alpha_save(iter) = CMPLX(0d0, 0d0, KIND(0d0))
     beta_save(iter) = CMPLX(0d0, 0d0, KIND(0d0))
     r_l_save(1:nl,iter) = CMPLX(0d0, 0d0, KIND(0d0))
  END IF
  !
END SUBROUTINE komega_COCG_set_failure
!>
!! Check the recurrences of the shifted equations before they are applied,
!! so that x is not touched when they break down.
!!
SUBROUTINE komega_COCG_check_shiftedeqn(status)
  !
  USE komega_parameter, ONLY : nz, almost0, lz_conv
  USE komega_vals_c, ONLY : alpha, alpha_old, beta, pi, pi_old, z, z_seed
  USE komega_math, ONLY : komega_isfinite
  !
  IMPLICIT NONE
  !
  INTEGER,INTENT(INOUT) :: status(3)
  !
  INTEGER :: iz
  COMPLEX(8) :: pi_new
  !
  IF(.NOT. (komega_isfinite(alpha) .AND. komega_isfinite(alpha_old) .AND. &
  &         komega_isfinite(beta))) THEN
     CALL komega_COCG_set_failure(status, 5, .FALSE.)
     RETURN
  END IF
  !
  ! alpha scales with 1/H, so a small alpha is not a breakdown by itself:
  ! only an exact zero (a division by it follows) is.
  !
  IF(ABS(alpha_old) == 0d0) THEN
     CALL komega_COCG_set_failure(status, 2, .FALSE.)
     RETURN
  END IF
  !
  DO iz = 1, nz
     !
     IF(lz_conv(iz)) cycle
     !
     IF(.NOT. (komega_isfinite(pi(iz)) .AND. komega_isfinite(pi_old(iz)))) THEN
        status(3) = iz
        CALL komega_COCG_set_failure(status, 5, .FALSE.)
        RETURN
     END IF
     IF(ABS(pi(iz)) < almost0) THEN
        status(3) = iz
        CALL komega_COCG_set_failure(status, 3, .FALSE.)
        RETURN
     END IF
     pi_new = (1d0 + alpha * (z(iz) - z_seed)) * pi(iz) &
     &      - alpha * beta / alpha_old * (pi_old(iz) - pi(iz))
     IF(.NOT. komega_isfinite(pi_new)) THEN
        status(3) = iz
        CALL komega_COCG_set_failure(status, 5, .FALSE.)
        RETURN
     END IF
     IF(ABS(pi_new) < almost0) THEN
        status(3) = iz
        CALL komega_COCG_set_failure(status, 3, .FALSE.)
        RETURN
     END IF
     !
  END DO
  !
END SUBROUTINE komega_COCG_check_shiftedeqn
!>
!! Shifted Part
!!
SUBROUTINE komega_COCG_shiftedeqn(r_l, x)
  !
  USE komega_parameter, ONLY : iter, itermax, nl, nz, lz_conv
  USE komega_vals_c, ONLY : alpha, alpha_old, beta, pi, pi_old, pi_save, z, z_seed
  USE komega_vecs_c, ONLY : p
  USE komega_math, ONLY : zaxpy
  !
  IMPLICIT NONE
  !
  COMPLEX(8),INTENT(IN) :: r_l(nl)
  COMPLEX(8),INTENT(INOUT) :: x(nl,nz)
  !
  INTEGER :: iz
  COMPLEX(8) :: pi_new
  !
  DO iz = 1, nz
     !
     IF(lz_conv(iz)) cycle
     !
     pi_new = (1d0 + alpha * (z(iz) - z_seed)) * pi(iz) &
     &      - alpha * beta / alpha_old * (pi_old(iz) - pi(iz))
     p(1:nl,iz) = r_l(1:nl) / pi(iz) &
     &          + (pi_old(iz) / pi(iz))**2 * beta * p(1:nl,iz)
     CALL zaxpy(nl, pi(iz) / pi_new * alpha, p(1:nl,iz), 1, x(1:nl,iz), 1)
     pi_old(iz) = pi(iz)
     pi(iz) = pi_new
     !
     IF(itermax > 0) pi_save(iz,iter) = pi_new
     !
  END DO
  !
END SUBROUTINE komega_COCG_shiftedeqn
!>
!! Seed Switching.
!! Every quantity is checked before anything is rescaled: on a failure the
!! seed, the vectors and the restart data are those of the old seed.
!!
SUBROUTINE komega_COCG_seed_switch(v2, status)
  !
  USE komega_parameter, ONLY : iter, itermax, ndim, nz, nl, iz_seed, almost0, lz_conv
  USE komega_vals_c, ONLY : alpha, alpha_save, beta_save, pi, pi_old, &
  &                         pi_save, rho, z, z_seed
  USE komega_vecs_c, ONLY : v3, r_l_save
  USE komega_math, ONLY : dscal, zscal, komega_isfinite
  !
  IMPLICIT NONE
  !
  COMPLEX(8),INTENT(INOUT) :: v2(ndim)
  INTEGER,INTENT(INOUT) :: status(3)
  !
  INTEGER :: iz, jter, new_seed
  COMPLEX(8) :: scale, alpha_new, rho_new
  !
  ! Nothing is left to iterate: keep the seed.
  !
  IF(ALL(lz_conv(1:nz))) THEN
     status(3) = iz_seed
     RETURN
  END IF
  !
  DO iz = 1, nz
     IF(lz_conv(iz)) cycle
     IF(.NOT. (komega_isfinite(pi(iz)) .AND. komega_isfinite(pi_old(iz)))) THEN
        status(3) = iz
        CALL komega_COCG_set_failure(status, 5, .TRUE.)
        RETURN
     END IF
  END DO
  !
  new_seed = MINLOC(ABS(pi(1:nz)), 1, .NOT. lz_conv(1:nz))
  status(3) = new_seed
  !
  IF(ABS(pi(new_seed)) < almost0) THEN
     CALL komega_COCG_set_failure(status, 3, .TRUE.)
     RETURN
  END IF
  !
  IF(new_seed /= iz_seed) THEN
     !
     IF(.NOT. (komega_isfinite(alpha) .AND. komega_isfinite(rho))) THEN
        CALL komega_COCG_set_failure(status, 5, .TRUE.)
        RETURN
     END IF
     IF(ABS(pi_old(new_seed)) < almost0) THEN
        CALL komega_COCG_set_failure(status, 3, .TRUE.)
        RETURN
     END IF
     alpha_new = alpha * pi_old(new_seed) / pi(new_seed)
     rho_new = rho / pi_old(new_seed)**2
     IF(.NOT. (komega_isfinite(alpha_new) .AND. komega_isfinite(rho_new))) THEN
        CALL komega_COCG_set_failure(status, 5, .TRUE.)
        RETURN
     END IF
     !
     ! For restarting
     !
     IF(itermax > 0) THEN
        DO jter = 1, iter
           IF(.NOT. (komega_isfinite(pi_save(new_seed, jter - 2)) .AND. &
           &         komega_isfinite(pi_save(new_seed, jter - 1)) .AND. &
           &         komega_isfinite(pi_save(new_seed, jter)))) THEN
              CALL komega_COCG_set_failure(status, 5, .TRUE.)
              RETURN
           END IF
           IF(ABS(pi_save(new_seed, jter - 1)) < almost0 .OR. &
           &  ABS(pi_save(new_seed, jter)) < almost0) THEN
              CALL komega_COCG_set_failure(status, 3, .TRUE.)
              RETURN
           END IF
        END DO
     END IF
     !
     iz_seed = new_seed
     z_seed = z(iz_seed)
     !
     alpha = alpha_new
     rho = rho_new
     !
     scale = 1d0 / pi(iz_seed)
     CALL zscal(ndim, scale, v2, 1)
     ! (The converged shifts are frozen: pi_seed is usually small, so that
     ! scaling them at every seed switch would end in an overflow.)
     WHERE(.NOT. lz_conv(1:nz)) pi(1:nz) = scale * pi(1:nz)
     scale = 1d0 / pi_old(iz_seed)
     CALL zscal(ndim, scale, v3, 1)
     WHERE(.NOT. lz_conv(1:nz)) pi_old(1:nz) = scale * pi_old(1:nz)
     !
     ! For restarting
     !
     IF(itermax > 0) THEN
        !
        DO jter = 1, iter
           !
           alpha_save(jter) = alpha_save(jter) &
           &                * pi_save(iz_seed, jter - 1) / pi_save(iz_seed,jter)
           beta_save(jter) = beta_save(jter) &
           &               * (pi_save(iz_seed, jter - 2) / pi_save(iz_seed,jter - 1))**2
           !
           scale = 1d0 / pi_save(iz_seed, jter - 1)
           CALL zscal(nl, scale, r_l_save(1:nl,jter), 1)
           !
        END DO
        !
        DO jter = 1, iter
           scale = 1d0 / pi_save(iz_seed, jter)
           WHERE(.NOT. lz_conv(1:nz)) pi_save(1:nz,jter) = scale * pi_save(1:nz,jter)
        END DO
        !
     END IF
     !
  END IF
  !
END SUBROUTINE komega_COCG_seed_switch
!>
!! Allocate & initialize variables
!!
SUBROUTINE komega_COCG_init(ndim0, nl0, nz0, x, z0, itermax0, threshold0, comm0) BIND(C)
  !
  USE ISO_C_BINDING
  USE komega_parameter, ONLY : iter, itermax, ndim, nl, nz, &
  &                            threshold, iz_seed, lz_conv, lmpi, comm, resnorm
  USE komega_vals_c, ONLY : alpha, alpha_save, beta, beta_save, pi, &
  &                         pi_old, pi_save, rho, z, z_seed
  USE komega_vecs_c, ONLY : p, r_l_save, v3
  USE komega_math, ONLY : dcopy, zcopy
  !
  IMPLICIT NONE
  !
  INTEGER(C_INT),INTENT(IN) :: ndim0, nl0, nz0, itermax0
  REAL(C_DOUBLE),INTENT(IN) :: threshold0
  COMPLEX(C_DOUBLE_COMPLEX),INTENT(IN) :: z0(nz0)
  COMPLEX(C_DOUBLE_COMPLEX),INTENT(OUT) :: x(nl0,nz0)
  INTEGER(C_INT),INTENT(IN),OPTIONAL :: comm0
  !
  ndim = ndim0
  nl = nl0
  nz = nz0
  itermax = itermax0
  threshold = threshold0
  !
  comm = 0
  IF(PRESENT(comm0)) comm = comm0
  lmpi = .FALSE.
#if defined(__MPI)
  IF(PRESENT(comm0)) lmpi = .TRUE.
#endif
  !
  ALLOCATE(z(nz), v3(ndim), pi(nz), pi_old(nz), p(nl,nz), lz_conv(nz), &
  &        res_conv(nz))
  CALL zcopy(nz,z0,1,z,1)
  v3(1:ndim) = CMPLX(0d0, 0d0, KIND(0d0))
  p(1:nl,1:nz) = CMPLX(0d0, 0d0, KIND(0d0))
  x(1:nl,1:nz) = CMPLX(0d0, 0d0, KIND(0d0))
  pi(1:nz) = CMPLX(1d0, 0d0, KIND(0d0))
  pi_old(1:nz) = CMPLX(1d0, 0d0, KIND(0d0))
  rho = CMPLX(1d0, 0d0, KIND(0d0))
  alpha = CMPLX(1d0, 0d0, KIND(0d0))
  beta = CMPLX(0d0, 0d0, KIND(0d0))
  iz_seed = 1
  z_seed = z(iz_seed)
  iter = 0
  lz_conv(1:nz) = .FALSE.
  res_conv(1:nz) = 0d0
  !
  ! No residual is known before the first iteration has finished
  ! (*_getresidual returns this value then, also after a first iteration
  ! which failed).
  !
  resnorm = HUGE(1d0)
  !
  IF(itermax > 0) THEN
     ALLOCATE(alpha_save(itermax), beta_save(itermax), &
     &        r_l_save(nl,itermax), pi_save(nz,-1:itermax))
     pi_save(1:nz,-1:0) = CMPLX(1d0, 0d0, KIND(0d0))
  END IF
  !
END SUBROUTINE komega_COCG_init
!>
!! Restart by input
!!
SUBROUTINE komega_COCG_restart(ndim0, nl0, nz0, x, z0, itermax0, threshold0, status, &
& iter_old, v2, v12, alpha_save0, beta_save0, z_seed0, r_l_save0, comm0) BIND(C)
  !
  USE ISO_C_BINDING
  USE komega_parameter, ONLY : iter, itermax, ndim, nl, threshold, iz_seed, lz_conv, nz, resnorm
  USE komega_vals_c, ONLY : alpha, alpha_old, alpha_save, beta, beta_save, rho, z_seed, pi
  USE komega_vecs_c, ONLY : r_l_save, v3
  USE komega_math, ONLY : zdotuMPI, zdotcMPI, zcopy, komega_finite_all, komega_finite_r, komega_finite_c, komega_isfinite
  !
  IMPLICIT NONE
  !
  INTEGER(C_INT),INTENT(IN) :: ndim0, nl0, nz0, itermax0
  REAL(C_DOUBLE),INTENT(IN) :: threshold0
  COMPLEX(C_DOUBLE_COMPLEX),INTENT(IN) :: z0(nz0)
  COMPLEX(C_DOUBLE_COMPLEX),INTENT(OUT) :: x(nl0,nz0)
  INTEGER(C_INT),INTENT(OUT) :: status(3)
  INTEGER(C_INT),INTENT(IN),OPTIONAL :: comm0
  !
  ! For Restarting
  !
  INTEGER(C_INT),INTENT(IN) :: iter_old
  COMPLEX(C_DOUBLE_COMPLEX),INTENT(IN) :: &
  & alpha_save0(iter_old), beta_save0(iter_old), z_seed0
  COMPLEX(C_DOUBLE_COMPLEX),INTENT(IN) :: r_l_save0(nl0,iter_old)
  COMPLEX(C_DOUBLE_COMPLEX),INTENT(INOUT) :: v2(ndim0), v12(ndim0)
  !
  INTEGER :: iz, itermax_alloc
  LOGICAL :: lfinite
  REAL(8) :: pi_min
  REAL(8),PARAMETER :: pi_ratio_max = 1d150
  !
  ! The saved history (iter_old iterations) has to fit into the arrays
  ! allocated for itermax iterations. With 0 < itermax0 < iter_old the
  ! iteration limit becomes iter_old, i.e. it has been reached already.
  !
  itermax_alloc = itermax0
  IF(itermax0 > 0 .AND. iter_old > itermax0) itermax_alloc = iter_old
  !
  IF(PRESENT(comm0)) THEN
     CALL komega_COCG_init(ndim0, nl0, nz0, x, z0, itermax_alloc, threshold0, comm0)
  ELSE
     CALL komega_COCG_init(ndim0, nl0, nz0, x, z0, itermax_alloc, threshold0)
  END IF
  z_seed = z_seed0
  iz_seed = 0
  !
  status(1:3) = 0
  !
  DO iter = 1, iter_old
     !
     beta = beta_save0(iter)
     alpha_old = alpha
     alpha = alpha_save0(iter)
     !
     ! For restarting
     !
     IF(itermax > 0) THEN
        alpha_save(iter) = alpha
        beta_save(iter) = beta
        CALL zcopy(nl,r_l_save0(1:nl,iter),1,r_l_save(1:nl,iter),1)
     END IF
     !
     ! Shifted equation
     !
     CALL komega_COCG_shiftedeqn(r_l_save0(1:nl,iter), x)
     !
     ! The residual norms of the replayed iterations are not saved, so that the
     ! convergence cannot be checked against the threshold here. Without any
     ! freezing, however, pi of the fast shifts overflows. Freeze the shifts
     ! whose residual (proportional to 1/|pi|) is negligible compared with the
     ! largest one. The shift of the largest residual itself is never frozen.
     !
     pi_min = MINVAL(ABS(pi(1:nz)), MASK=.NOT. lz_conv(1:nz))
     WHERE(ABS(pi(1:nz)) / pi_ratio_max > pi_min) lz_conv(1:nz) = .TRUE.
     !
  END DO
  !
  ! Rewind
  !
  iter = iter_old
  !
  CALL zcopy(ndim,v12,1,v3,1)
  rho = zdotuMPI(ndim,v3,v3)
  !
  ! Seed Switching
  !
  CALL komega_COCG_seed_switch(v2,status)
  !
  ! Convergence check
  !
  resnorm = SQRT(DBLE(zdotcMPI(ndim,v2,v2)))
  !
  ! The seed switch stopped (pi_seed = 0, or NaN/Inf): its scalars are the
  ! same on all processes, so they all return here. The failure must not be
  ! replaced by "converged" or "itermax reached" below.
  !
  IF(status(2) /= 0) THEN
     status(1) = - iter
     IF(ndim > 0) v12(1) = resnorm
     RETURN
  END IF
  !
  DO iz = 1, nz
     IF(lz_conv(iz)) cycle
     IF(ABS(resnorm/pi(iz)) < threshold) THEN
        lz_conv(iz) = .TRUE.
        res_conv(iz) = ABS(resnorm/pi(iz))
     END IF
  END DO
  !
  ! NaN or Inf in the saved data, or produced while they are replayed.
  ! r_l_save0 and x may differ between the processes, so the decision is
  ! reduced over them; the scalars are the same everywhere.
  !
  lfinite = komega_finite_all(komega_finite_c(nl*iter_old, r_l_save0) .AND. &
  &                           komega_finite_c(nl*nz, x))
  lfinite = lfinite .AND. komega_isfinite(resnorm) .AND. &
  &         komega_isfinite(rho) .AND. komega_finite_c(nz, pi) .AND. &
  &         komega_finite_c(iter_old, alpha_save0) .AND. &
  &         komega_finite_c(iter_old, beta_save0)
  !
  IF(.NOT. lfinite) THEN
     !
     ! Non-finite data
     !
     CALL komega_COCG_set_failure(status, 5, .TRUE.)
  ELSE IF(resnorm < threshold) THEN
     !
     ! Converged
     !
     status(1) = - iter
     status(2) = 0
  ELSE IF(iter == itermax) THEN
     !
     ! NOT Converged in itermax
     !
     status(1) = - iter
     status(2) = 1
  ELSE
     !
     ! Continue
     !
     status(1) = iter
     status(2) = 0
  END IF
  !
  IF(ndim > 0) v12(1) = resnorm
  !
END SUBROUTINE komega_COCG_restart
!>
!! Update x, p, r
!!
SUBROUTINE komega_COCG_update(v12, v2, x, r_l, status) BIND(C)
  !
  USE ISO_C_BINDING
  USE komega_parameter, ONLY : iter, itermax, ndim, nl, nz, iz_seed, &
  &                            threshold, almost0, lz_conv, resnorm
  USE komega_vals_c, ONLY : alpha, alpha_old, alpha_save, &
  &                         beta, beta_save, rho, z, z_seed, pi
  USE komega_vecs_c, ONLY : r_l_save, v3
  USE komega_math, ONLY : zdotuMPI, zdotcMPI, zcopy, komega_finite_all, komega_finite_r, komega_finite_c, komega_isfinite
  !
  IMPLICIT NONE
  !
  COMPLEX(C_DOUBLE_COMPLEX),INTENT(INOUT) :: v12(ndim), v2(ndim), x(nl,nz)
  COMPLEX(C_DOUBLE_COMPLEX),INTENT(IN) :: r_l(nl)
  INTEGER(C_INT),INTENT(INOUT) :: status(3)
  !
  INTEGER :: iz
  REAL(8) :: res_shift, resnorm2
  COMPLEX(8) :: rho_old, alpha_inner, alpha_denom, rayleigh
  LOGICAL :: centered_first_step
  !
  iter = iter + 1
  status(1:3) = 0
  status(3) = iz_seed
  !
  ! Every scalar is checked as soon as it is computed, and the iteration
  ! stops before x, the residual vector and the restart data are modified.
  ! The scalars are reduced over the processes, so all of them return at the
  ! same place.
  !
  rho_old = rho
  rho = zdotuMPI(ndim,v2,v2)
  IF(.NOT. komega_isfinite(rho)) THEN
     CALL komega_COCG_set_failure(status, 5, .FALSE.)
     RETURN
  END IF
  IF(iter == 1) THEN
     beta = CMPLX(0d0, 0d0, KIND(0d0))
  ELSE
     ! (an exact zero only: rho scales with the square of the right-hand side)
     IF(ABS(rho_old) == 0d0) THEN
        CALL komega_COCG_set_failure(status, 4, .FALSE.)
        RETURN
     END IF
     beta = rho / rho_old
     IF(.NOT. komega_isfinite(beta)) THEN
        CALL komega_COCG_set_failure(status, 5, .FALSE.)
        RETURN
     END IF
  END IF
  alpha_old = alpha
  IF(.NOT. komega_isfinite(alpha)) THEN
     CALL komega_COCG_set_failure(status, 5, .FALSE.)
     RETURN
  END IF
  ! (only an exact zero: alpha scales with 1/H and may be small)
  IF(ABS(alpha) == 0d0) THEN
     CALL komega_COCG_set_failure(status, 2, .FALSE.)
     RETURN
  END IF
  !
  ! First iteration (beta = 0): r - alpha (z_seed - H) r is a difference of
  ! nearly equal vectors when r is close to an eigenvector, and the seed
  ! switch amplifies its rounding error. With the Rayleigh quotient
  ! mu = <r|H r>/<r|r>, alpha = 1 / (z_seed - mu) and the same residual is
  ! - alpha (mu r - H r), which is formed directly.
  !
  centered_first_step = .FALSE.
  IF(iter == 1 .AND. ABS(rho) > 0d0) THEN
     alpha_inner = zdotuMPI(ndim,v2,v12)
     rayleigh = alpha_inner / rho
     ! Near a pole the detuning can be lost in the quotient or the first
     ! shift factor. Retain the direct shifted product for such grids.
     IF(komega_isfinite(rayleigh)) THEN
        centered_first_step = ALL(ABS(z - rayleigh) > SQRT(EPSILON(1d0)) * &
        & MAX(ABS(z_seed), ABS(rayleigh), ABS(z_seed - rayleigh)))
     END IF
  END IF
  IF(centered_first_step) THEN
     alpha_inner = (z_seed - rayleigh) * rho
     v12(1:ndim) = rayleigh * v2(1:ndim) - v12(1:ndim)
  ELSE
     v12(1:ndim) = z_seed * v2(1:ndim) - v12(1:ndim)
     alpha_inner = zdotuMPI(ndim,v2,v12)
  END IF
  alpha_denom = alpha_inner - beta * rho / alpha
  !
  IF(.NOT. komega_isfinite(alpha_denom)) THEN
     CALL komega_COCG_set_failure(status, 5, .FALSE.)
     RETURN
  END IF
  !
  ! The denominator and rho scale with the matrix and with the square of the
  ! right-hand side, so they are not compared with an absolute threshold:
  ! only an exact zero is a breakdown here, and a quotient which is not
  ! finite is caught below.
  !
  IF(ABS(alpha_denom) == 0d0) THEN
     CALL komega_COCG_set_failure(status, 2, .FALSE.)
     RETURN
  ELSE IF(ABS(rho) == 0d0) THEN
     CALL komega_COCG_set_failure(status, 4, .FALSE.)
     RETURN
  END IF
  alpha = rho / alpha_denom
  IF(.NOT. komega_isfinite(alpha)) THEN
     CALL komega_COCG_set_failure(status, 5, .FALSE.)
     RETURN
  END IF
  !
  ! r_l can differ between the processes when the projection is distributed:
  ! the decision to stop is reduced over them.
  !
  IF(.NOT. komega_finite_all(komega_finite_c(nl, r_l))) THEN
     CALL komega_COCG_set_failure(status, 5, .FALSE.)
     RETURN
  END IF
  CALL komega_COCG_check_shiftedeqn(status)
  IF(status(2) /= 0) RETURN
  !
  ! For restarting
  !
  IF(itermax > 0) THEN
     alpha_save(iter) = alpha
     beta_save(iter) = beta
     CALL zcopy(nl,r_l,1,r_l_save(1:nl,iter),1)
  END IF
  !
  ! Shifted equation
  !
  CALL komega_COCG_shiftedeqn(r_l, x)
  !
  ! Update residual
  !
  IF(centered_first_step) THEN
     v12(1:ndim) = - alpha * v12(1:ndim)
  ELSE
     v12(1:ndim) = (1d0 + alpha * beta / alpha_old) * v2(1:ndim) &
     &           - alpha * v12(1:ndim) &
     &           - alpha * beta / alpha_old * v3(1:ndim)
  END IF
  CALL zcopy(ndim,v2,1,v3,1)
  CALL zcopy(ndim,v12,1,v2,1)
  !
  ! Seed Switching
  !
  CALL komega_COCG_seed_switch(v2,status)
  IF(status(2) /= 0) RETURN
  !
  ! Convergence check
  !
  resnorm2 = DBLE(zdotcMPI(ndim,v2,v2))
  IF(.NOT. komega_isfinite(resnorm2) .OR. resnorm2 < 0d0) THEN
     CALL komega_COCG_set_failure(status, 5, .TRUE.)
     RETURN
  END IF
  resnorm = SQRT(resnorm2)
  !
  ! From here on the residual norm is known: it is returned in v12(1) also
  ! when the iteration stops with a failure.
  !
  DO iz = 1, nz
     IF(lz_conv(iz)) cycle
     IF(.NOT. komega_isfinite(pi(iz))) THEN
        status(3) = iz
        CALL komega_COCG_set_failure(status, 5, .TRUE.)
        EXIT
     END IF
     IF(ABS(pi(iz)) < almost0) THEN
        status(3) = iz
        CALL komega_COCG_set_failure(status, 3, .TRUE.)
        EXIT
     END IF
     res_shift = ABS(resnorm/pi(iz))
     IF(.NOT. komega_isfinite(res_shift)) THEN
        status(3) = iz
        CALL komega_COCG_set_failure(status, 5, .TRUE.)
        EXIT
     END IF
     IF(res_shift < threshold) THEN
        lz_conv(iz) = .TRUE.
        res_conv(iz) = res_shift
     END IF
  END DO
  !
  ! The projected solution can overflow while every scalar above is finite.
  ! It may differ between the processes: the decision is reduced over them
  ! (status(2) is the same on all of them at this point).
  !
  IF(status(2) == 0) THEN
     IF(.NOT. komega_finite_all(komega_finite_c(nl*nz, x))) &
     &  CALL komega_COCG_set_failure(status, 5, .TRUE.)
  END IF
  !
  IF(status(2) /= 0) THEN
     !
     ! Stopped by one of the checks above
     !
     CONTINUE
  ELSE IF(resnorm < threshold) THEN
     !
     ! Converged
     !
     status(1) = - iter
     status(2) = 0
  ELSE IF(iter == itermax) THEN
     !
     ! NOT Converged in itermax
     !
     status(1) = - iter
     status(2) = 1
  ELSE
     !
     ! Continue
     !
     status(1) = iter
     status(2) = 0
  END IF
  !
  IF(ndim > 0) v12(1) = resnorm
  !
END SUBROUTINE komega_COCG_update
!>
!! Return saved alpha, beta, r_l
!!
SUBROUTINE komega_COCG_getcoef(alpha_save0, beta_save0, z_seed0, r_l_save0) BIND(C)
  !
  USE ISO_C_BINDING
  USE komega_parameter, ONLY : iter, nl
  USE komega_vals_c, ONLY : alpha_save, beta_save, z_seed
  USE komega_vecs_c, ONLY : r_l_save
  USE komega_math, ONLY : dcopy, zcopy
  !
  IMPLICIT NONE
  !
  COMPLEX(C_DOUBLE_COMPLEX),INTENT(OUT) :: alpha_save0(iter), beta_save0(iter), z_seed0
  COMPLEX(C_DOUBLE_COMPLEX),INTENT(OUT) :: r_l_save0(nl,iter)
  !
  z_seed0 = z_seed
  CALL zcopy(iter,alpha_save,1,alpha_save0,1)
  CALL zcopy(iter,beta_save,1,beta_save0,1)
  CALL zcopy(nl*iter,r_l_save,1,r_l_save0,1)
  !
END SUBROUTINE komega_COCG_getcoef
!>
!! Return r_old
!!
SUBROUTINE komega_COCG_getvec(r_old) BIND(C)
  !
  USE ISO_C_BINDING
  USE komega_parameter, ONLY : ndim
  USE komega_vecs_c, ONLY : v3
  USE komega_math, ONLY : zcopy
  !
  IMPLICIT NONE
  !
  COMPLEX(C_DOUBLE_COMPLEX),INTENT(OUT) :: r_old(ndim)
  !
  CALL zcopy(ndim,v3,1,r_old,1)
  !
END SUBROUTINE komega_COCG_getvec
!>
!! Return Residual Norm
!!
!! For a converged shift, that of the iteration where it converged (its
!! solution has not been updated since).
!!
SUBROUTINE komega_COCG_getresidual(res) BIND(C)
  !
  USE ISO_C_BINDING
  USE komega_parameter, ONLY : lz_conv, nz, resnorm
  USE komega_vals_c, ONLY : pi
  !
  IMPLICIT NONE
  !
  REAL(C_DOUBLE),INTENT(OUT) :: res(nz)
  !
  IF(resnorm >= HUGE(1d0)) THEN
     !
     ! No iteration has finished since *_init
     !
     res(1:nz) = HUGE(1d0)
     RETURN
  END IF
  !
  WHERE(lz_conv(1:nz))
     res(1:nz) = res_conv(1:nz)
  ELSEWHERE
     res(1:nz) = resnorm / ABS(pi(1:nz))
  END WHERE
  !
END SUBROUTINE komega_COCG_getresidual
!>
!! Deallocate private arrays
!!
SUBROUTINE komega_COCG_finalize() BIND(C)
  !
  USE komega_parameter, ONLY : itermax, lz_conv
  USE komega_vals_c, ONLY : alpha_save, beta_save, &
  &                         pi, pi_old, pi_save, z
  USE komega_vecs_c, ONLY : p, r_l_save, v3
  !
  IMPLICIT NONE
  !
  DEALLOCATE(z, v3, pi, pi_old, p, lz_conv, res_conv)
  !
  IF(itermax > 0) THEN
     DEALLOCATE(alpha_save, beta_save, r_l_save, pi_save)
  END IF
  !
END SUBROUTINE komega_COCG_finalize
!
END MODULE komega_cocg
