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
!> Routines for BiCG
!!
!!- \f$G_{i j}(z_k) = 0 (i=1 \cdots N_L,\; j = 1 \cdots N_R,\; k=1 \cdots N_z)\f$
!!- do \f$j = 1 \cdots N_R\f$
!!
!!   - \f${\boldsymbol r} = {\boldsymbol \varphi_j}\f$,
!!   - \f${\tilde {\boldsymbol r}} =\f$ an arbitrary vector,
!!     \f${\boldsymbol r}^{\rm old} = {\tilde {\boldsymbol r}}^{\rm old} = {\bf 0}\f$
!!   - \f$p_{i k} = 0(i=1 \cdots N_L,\; k=1 \cdots N_z),\; \pi_k=\pi_k^{\rm old} = 1(k=1 \cdots N_z)\f$
!!   - \f$\rho = \infty,\; \alpha = 1,\; z_{\rm seed}=0\f$
!!   - do iteration
!!      - \f$\circ\f$ Seed equation
!!      - \f$\rho^{\rm old} = \rho,\; \rho = {\tilde {\boldsymbol r}}^* \cdot {\boldsymbol r}\f$
!!      - \f$\beta = \rho / \rho^{\rm old}\f$
!!      - \f${\boldsymbol q} = (z_{\rm seed} {\hat I} - {\hat H}){\boldsymbol r}\f$
!!      - \f$\alpha^{\rm old} = \alpha,\;
!!           \alpha = \frac{\rho}{{\tilde {\boldsymbol r}}^*\cdot{\boldsymbol q} - \beta \rho / \alpha }\f$
!!      - \f$\circ\f$ Shifted equation
!!      - do \f$k = 1 \cdots N_z\f$
!!         - \f$\pi_k^{\rm new} = [1+\alpha(z_k-z_{\rm seed})]\pi_k -
!!              \frac{\alpha \beta}{\alpha^{\rm old}}(\pi_k^{\rm old} - \pi_k)\f$
!!         - do \f$i = 1 \cdots N_L\f$
!!            - \f$p_{i k} = \frac{1}{\pi_k} {\boldsymbol \varphi}_i^* \cdot {\boldsymbol r} +
!!                 \frac{\pi^{\rm old}_k \pi^{\rm old}_k}{\pi_k \pi_k} \beta p_{i k}\f$
!!            - \f$G_{i j}(z_k) = G_{i j}(z_k) + \frac{\pi_k}{\pi_k^{\rm new}} \alpha p_{i k}\f$
!!            - \f$\pi_k^{\rm old} = \pi_k\f$, \f$\pi_k = \pi_k^{\rm new}\f$
!!         - end do \f$i\f$
!!      - end do \f$k\f$
!!      - \f${\boldsymbol q} = \left( 1 + \frac{\alpha \beta}{\alpha^{\rm old}} \right) {\boldsymbol r} -
!!           \alpha {\boldsymbol q} - \frac{\alpha \beta}{\alpha^{\rm old}} {\boldsymbol r}^{\rm old},\;
!!           {\boldsymbol r}^{\rm old} = {\boldsymbol r},\; {\boldsymbol r} = {\boldsymbol q}\f$
!!      - \f${\boldsymbol q} = (z_{\rm seed}^* {\hat I} - {\hat H}^\dagger) {\tilde {\boldsymbol r}},\;
!!           {\boldsymbol q} = \left( 1 + \frac{\alpha^* \beta^*}{\alpha^{{\rm old}*}} \right)
!!           {\tilde {\boldsymbol r}} - \alpha^* {\boldsymbol q} -
!!           \frac{\alpha^* \beta^*}{\alpha^{{\rm old} *}} {\tilde {\boldsymbol r}}^{\rm old},\;
!!           {\tilde {\boldsymbol r}}^{\rm old} = {\tilde {\boldsymbol r}},\;
!!           {\tilde {\boldsymbol r}} = {\boldsymbol q}\f$
!!      - \f$\circ\f$ Seed switch
!!      - Search \f$k\f$ which gives the smallest \f$|\pi_k|\f$ .
!!               \f$\rightarrow z_{\rm seed},\;
!!               \pi_{\rm seed},\; \pi_{\rm seed}^{\rm old}\f$
!!      - \f${\boldsymbol r} = {\boldsymbol r} / \pi_{\rm seed},\;
!!           {\boldsymbol r}^{\rm old} = {\boldsymbol r}^{\rm old} / \pi_{\rm seed}^{\rm old},\;
!!           {\tilde {\boldsymbol r}} = {\tilde {\boldsymbol r}} / \pi_{\rm seed}^*,\;
!!           {\tilde {\boldsymbol r}}^{\rm old} =
!!           {\tilde {\boldsymbol r}}^{\rm old} / \pi_{\rm seed}^{{\rm old}*}\f$
!!      - \f$\alpha = (\pi_{\rm seed}^{\rm old} / \pi_{\rm seed}) \alpha\f$,
!!        \f$\rho = \rho / (\pi_{\rm seed}^{\rm old} \pi_{\rm seed}^{\rm old})\f$
!!      - \f$\{\pi_k = \pi_k / \pi_{\rm seed},\; \pi_k^{\rm old} =
!!        \pi_k^{\rm old} / \pi_{\rm seed}^{\rm old}\}\f$
!!        (only for \f$k\f$ which has not converged)
!!      - if( \f$|{\boldsymbol r}| <\f$ Threshold) exit
!!   - end do iteration
!!- end do \f$j\f$
!!
MODULE komega_bicg
  !
  USE ISO_C_BINDING
  !
  PRIVATE
  !
  ! Routines of 3.0.0: one solve at a time, on the state kept by this module
  !
  PUBLIC komega_BICG_init, komega_BICG_restart, komega_BICG_update, komega_BICG_getcoef, &
  &      komega_BICG_getvec, komega_BICG_finalize, komega_BICG_getresidual, &
  &      komega_BICG_getdiag
  !
  ! Solver objects (experimental): the same routines on a state given by the
  ! caller, so that several solves can be in progress
  !
  PUBLIC komega_bicg_solver, komega_bicg_solver_create, komega_bicg_solver_restart, &
  &      komega_bicg_solver_step, komega_bicg_solver_getcoef, komega_bicg_solver_getvec, &
  &      komega_bicg_solver_getresidual, komega_bicg_solver_getdiag, &
  &      komega_bicg_solver_getstate, komega_bicg_solver_agree, komega_bicg_solver_destroy
  PUBLIC KOMEGA_SOLVER_NONE, KOMEGA_SOLVER_READY, KOMEGA_SOLVER_RUNNING, &
  &      KOMEGA_SOLVER_STOPPED, KOMEGA_SOLVER_FAILED, &
  &      KOMEGA_SOLVER_ERR_ARG, KOMEGA_SOLVER_ERR_MEMORY
  !
  ! Their C interface (komega.h). A Fortran program has no use for these
  ! names, but a BIND(C) procedure which is PRIVATE in its module is not
  ! exported from the library by every compiler (gfortran 16 makes its
  ! symbol local).
  !
  PUBLIC komega_BICG_c_create, komega_BICG_c_restart, komega_BICG_c_step, &
  &      komega_BICG_c_getcoef, komega_BICG_c_getvec, komega_BICG_c_getresidual, &
  &      komega_BICG_c_getdiag, komega_BICG_c_getstate, komega_BICG_c_agree, &
  &      komega_BICG_c_destroy, komega_BICG_c_green
  !
  ! Whole solve with products given by the caller (experimental)
  !
  PUBLIC komega_bicg_green, komega_matvec_cb, komega_project_cb, &
  &      KOMEGA_SOLVER_CALLBACK_FAILED
  !
  INTEGER,PARAMETER :: BICG_DIAG_VALUE_COUNT = 14
  !
  ! Number of values compared between the processes at the creation of an
  ! object (komega_BICG_agree_init)
  !
  INTEGER,PARAMETER :: BICG_AGREE_COUNT = 5
  REAL(8),PARAMETER :: almost0 = 1d-50
  !
  ! States of a solver object
  !
  INTEGER,PARAMETER :: &
  & KOMEGA_SOLVER_NONE    = 0, & !< Not created (or destroyed)
  & KOMEGA_SOLVER_READY   = 1, & !< Created or restarted; no iteration since
  & KOMEGA_SOLVER_RUNNING = 2, & !< An iteration returned status(1) > 0
  & KOMEGA_SOLVER_STOPPED = 3, & !< Converged, or itermax reached
  & KOMEGA_SOLVER_FAILED  = 4    !< Breakdown or non-finite value
  !
  ! Codes of the routines of the solver objects (0 for success)
  !
  INTEGER,PARAMETER :: &
  & KOMEGA_SOLVER_ERR_ARG    = -1, & !< Invalid argument, or call not allowed in this state
  & KOMEGA_SOLVER_ERR_MEMORY = -2    !< Allocation failed
  !
  !> status(2) of komega_bicg_green when a routine of the caller reported an
  !! error (0 to 7 are the codes of the solvers of this library)
  !
  INTEGER,PARAMETER :: KOMEGA_SOLVER_CALLBACK_FAILED = 8
  !
  ! Routines of the caller for komega_bicg_green. They return 0 for success.
  ! ctx is the pointer given to komega_bicg_green; ndim is the local
  ! dimension.
  !
  ABSTRACT INTERFACE
     !> hv = H v (or H^dagger v); hv is overwritten
     FUNCTION komega_matvec_cb(ctx, ndim, v, hv) RESULT(ierr) BIND(C)
       IMPORT :: C_PTR, C_INT64_T, C_DOUBLE_COMPLEX, C_INT
       TYPE(C_PTR),VALUE :: ctx
       INTEGER(C_INT64_T),VALUE :: ndim
       COMPLEX(C_DOUBLE_COMPLEX),INTENT(IN) :: v(*)
       COMPLEX(C_DOUBLE_COMPLEX),INTENT(INOUT) :: hv(*)
       INTEGER(C_INT) :: ierr
     END FUNCTION komega_matvec_cb
     !> r_l(1:nl) = projection of v; with MPI the reduced value, the same on
     !! all the processes
     FUNCTION komega_project_cb(ctx, ndim, nl, v, r_l) RESULT(ierr) BIND(C)
       IMPORT :: C_PTR, C_INT64_T, C_DOUBLE_COMPLEX, C_INT
       TYPE(C_PTR),VALUE :: ctx
       INTEGER(C_INT64_T),VALUE :: ndim
       INTEGER(C_INT),VALUE :: nl
       COMPLEX(C_DOUBLE_COMPLEX),INTENT(IN) :: v(*)
       COMPLEX(C_DOUBLE_COMPLEX),INTENT(INOUT) :: r_l(*)
       INTEGER(C_INT) :: ierr
     END FUNCTION komega_project_cb
  END INTERFACE
  !
  !> State of one shifted BiCG solve. All components are private: the object
  !! is created, used and released by the routines of this module only.
  !
  TYPE komega_bicg_solver
     PRIVATE
     INTEGER :: state = KOMEGA_SOLVER_NONE
     INTEGER :: last_status(3) = 0 !< status of the last restart / step
     INTEGER :: &
     & comm = 0,    & !< Communicator for MPI
     & iz_seed = 0, & !< Index of frequency of seed
     & ndim = 0,    & !< Dimension of Hamiltonian
     & nl = 0,      & !< Dimension of projection
     & nz = 0,      & !< Number of Frequency (Shift)
     & itermax = 0, & !< Maximum number of iteration
     & iter = 0       !< Counter of iteration
     LOGICAL :: lmpi = .FALSE. !< Use MPI or not
     REAL(8) :: &
     & threshold = 0d0,    & !< Convergence threshold
     & resnorm = HUGE(1d0)   !< Residual norm
     COMPLEX(8) :: &
     & z_seed = (0d0, 0d0),    & !< Seed frequency
     & rho = (1d0, 0d0),       & !< \f$\rho\f$ of BiCG
     & alpha = (1d0, 0d0),     & !< \f$\alpha\f$ of BiCG
     & alpha_old = (1d0, 0d0), & !< \f$\alpha\f$ at the previous step
     & beta = (0d0, 0d0)         !< \f$\beta\f$ of BiCG
     COMPLEX(8),ALLOCATABLE :: z(:)          !< Frequencies
     COMPLEX(8),ALLOCATABLE :: pi(:)         !< \f$\pi\f$ of BiCG
     COMPLEX(8),ALLOCATABLE :: pi_old(:)     !< \f$\pi\f$ at the previous step
     COMPLEX(8),ALLOCATABLE :: pi_save(:,:)  !< \f$\pi\f$ saved for the restart
     COMPLEX(8),ALLOCATABLE :: alpha_save(:) !< \f$\alpha\f$ saved for restart
     COMPLEX(8),ALLOCATABLE :: beta_save(:)  !< \f$\beta\f$ saved for restart
     COMPLEX(8),ALLOCATABLE :: v3(:)         !< Residual at the previous step
     COMPLEX(8),ALLOCATABLE :: v5(:)         !< Shadow residual at the previous step
     COMPLEX(8),ALLOCATABLE :: p(:,:)        !< Projected search directions
     COMPLEX(8),ALLOCATABLE :: r_l_save(:,:) !< Projected residual for restart
     LOGICAL,ALLOCATABLE :: lz_conv(:)       !< If converged at this frequency -> .TRUE.
     !
     ! Residual norm of each converged shift, at the iteration where it
     ! converged (0 if it was frozen while the restart data were replayed).
     ! x, pi and pi_old of a converged shift are not updated any more.
     !
     REAL(8),ALLOCATABLE :: res_conv(:)
     !
     ! Diagnostics of the last iteration (komega_BICG_getdiag)
     !
     INTEGER :: diag_stage = 0
     INTEGER :: diag_iter = 0
     INTEGER :: diag_seed = 0
     COMPLEX(8) :: diag_values(BICG_DIAG_VALUE_COUNT) = (0d0, 0d0)
  END TYPE komega_bicg_solver
  !
  ! The state used by the routines of 3.0.0 (komega_BICG_init, ...), which
  ! by their arguments can only have one solve. No solver object of a caller
  ! refers to it.
  !
  TYPE(komega_bicg_solver),SAVE :: bicg_default
#if defined(__KOMEGA_THREAD)
  !$OMP THREADPRIVATE(bicg_default)
#endif
  !
CONTAINS
!>
!! Non-finite checks of the scalars of the recurrence. These avoid
!! compiler-dependent IEEE module support.
!!
LOGICAL FUNCTION komega_BICG_isfinite_c(val)
  !
  IMPLICIT NONE
  !
  COMPLEX(8),INTENT(IN) :: val
  !
  komega_BICG_isfinite_c = ABS(val) < HUGE(0d0)
  !
END FUNCTION komega_BICG_isfinite_c
!
LOGICAL FUNCTION komega_BICG_isfinite_r(val)
  !
  IMPLICIT NONE
  !
  REAL(8),INTENT(IN) :: val
  !
  komega_BICG_isfinite_r = ABS(val) < HUGE(0d0)
  !
END FUNCTION komega_BICG_isfinite_r
!
!>
!! Stop the iteration with a breakdown (code 2, 3, 4) or because NaN or Inf
!! appeared (code 5).
!!
SUBROUTINE komega_BICG_set_failure(s, status, code)
  !
  !
  IMPLICIT NONE
  !
  TYPE(komega_bicg_solver),INTENT(INOUT) :: s
  !
  INTEGER,INTENT(INOUT) :: status(3)
  INTEGER,INTENT(IN) :: code
  !
  status(1) = -s%iter
  status(2) = code
  IF(status(3) == 0) status(3) = s%iz_seed
  !
  ! Stopped before the restart data of this iteration were stored
  ! (stage 8 of komega_BICG_update): leave defined values there.
  !
  IF(s%diag_stage >= 1 .AND. s%diag_stage < 8 .AND. &
  &  s%itermax > 0 .AND. s%iter >= 1 .AND. s%iter <= s%itermax) THEN
     s%alpha_save(s%iter) = CMPLX(0d0, 0d0, KIND(0d0))
     s%beta_save(s%iter) = CMPLX(0d0, 0d0, KIND(0d0))
     s%r_l_save(1:s%nl,s%iter) = CMPLX(0d0, 0d0, KIND(0d0))
  END IF
  !
END SUBROUTINE komega_BICG_set_failure
!
SUBROUTINE komega_BICG_check_projection(s, r_l, status)
  !
  USE komega_math, ONLY : komega_finite_c, komega_all_comm
  !
  IMPLICIT NONE
  !
  TYPE(komega_bicg_solver),INTENT(INOUT) :: s
  !
  COMPLEX(8),INTENT(IN) :: r_l(s%nl)
  INTEGER,INTENT(INOUT) :: status(3)
  !
  ! r_l can differ between the processes when the projection is distributed:
  ! the decision to stop is reduced over them.
  !
  IF(.NOT. komega_all_comm(komega_finite_c(s%nl, r_l), s%lmpi, s%comm)) &
  &  CALL komega_BICG_set_failure(s, status, 5)
  !
END SUBROUTINE komega_BICG_check_projection
!
SUBROUTINE komega_BICG_check_shiftedeqn(s, status)
  !
  !
  IMPLICIT NONE
  !
  TYPE(komega_bicg_solver),INTENT(INOUT) :: s
  !
  INTEGER,INTENT(INOUT) :: status(3)
  !
  INTEGER :: iz
  COMPLEX(8) :: pi_new
  !
  IF(.NOT. komega_BICG_isfinite_c(s%alpha) .OR. &
  &  .NOT. komega_BICG_isfinite_c(s%alpha_old) .OR. &
  &  .NOT. komega_BICG_isfinite_c(s%beta)) THEN
     CALL komega_BICG_set_failure(s, status, 5)
     RETURN
  END IF
  !
  ! alpha scales with 1/H, so a small alpha is not a breakdown by itself:
  ! only an exact zero (a division by it follows) is.
  !
  IF(ABS(s%alpha_old) == 0d0) THEN
     CALL komega_BICG_set_failure(s, status, 2)
     RETURN
  END IF
  DO iz = 1, s%nz
     IF(s%lz_conv(iz)) cycle
     IF(.NOT. komega_BICG_isfinite_c(s%pi(iz)) .OR. &
     &  .NOT. komega_BICG_isfinite_c(s%pi_old(iz))) THEN
        status(3) = iz
        CALL komega_BICG_set_failure(s, status, 5)
        RETURN
     END IF
     IF(ABS(s%pi(iz)) < almost0) THEN
        status(3) = iz
        CALL komega_BICG_set_failure(s, status, 3)
        RETURN
     END IF
     pi_new = (1d0 + s%alpha * (s%z(iz) - s%z_seed)) * s%pi(iz) &
     &      - s%alpha * s%beta / s%alpha_old * (s%pi_old(iz) - s%pi(iz))
     IF(.NOT. komega_BICG_isfinite_c(pi_new)) THEN
        status(3) = iz
        CALL komega_BICG_set_failure(s, status, 5)
        RETURN
     END IF
     IF(ABS(pi_new) < almost0) THEN
        status(3) = iz
        CALL komega_BICG_set_failure(s, status, 3)
        RETURN
     END IF
  END DO
  !
END SUBROUTINE komega_BICG_check_shiftedeqn
!>
!! Shifted Part
!!
SUBROUTINE komega_BICG_shiftedeqn(s, r_l, x)
  !
  USE komega_math, ONLY : zaxpy
  !
  IMPLICIT NONE
  !
  TYPE(komega_bicg_solver),INTENT(INOUT) :: s
  !
  COMPLEX(8),INTENT(IN) :: r_l(s%nl)
  COMPLEX(8),INTENT(INOUT) :: x(s%nl,s%nz)
  !
  INTEGER :: iz
  COMPLEX(8) :: pi_new
  !
  DO iz = 1, s%nz
     !
     IF(s%lz_conv(iz)) cycle
     !
     pi_new = (1d0 + s%alpha * (s%z(iz) - s%z_seed)) * s%pi(iz) &
     &      - s%alpha * s%beta / s%alpha_old * (s%pi_old(iz) - s%pi(iz))
     s%p(1:s%nl,iz) = r_l(1:s%nl) / s%pi(iz) &
     &          + (s%pi_old(iz) / s%pi(iz))**2 * s%beta * s%p(1:s%nl,iz)
     CALL zaxpy(s%nl, s%pi(iz)/ pi_new * s%alpha, s%p(1:s%nl,iz), 1, x(1:s%nl,iz), 1)
     s%pi_old(iz) = s%pi(iz)
     s%pi(iz) = pi_new
     !
     IF(s%itermax > 0) s%pi_save(iz,s%iter) = pi_new
     !
  END DO
  !
END SUBROUTINE komega_BICG_shiftedeqn
!>
!! Seed Switching
!!
SUBROUTINE komega_BICG_seed_switch(s, v2, v4, status)
  !
  USE komega_math, ONLY : dscal, zscal
  !
  IMPLICIT NONE
  !
  TYPE(komega_bicg_solver),INTENT(INOUT) :: s
  !
  COMPLEX(8),INTENT(INOUT) :: v2(s%ndim), v4(s%ndim)
  INTEGER,INTENT(INOUT) :: status(3)
  !
  INTEGER :: iz, jter, new_seed
  COMPLEX(8) :: scale, alpha_new, rho_new
  !
  IF(ALL(s%lz_conv(1:s%nz))) THEN
     status(3) = s%iz_seed
     RETURN
  END IF
  !
  DO iz = 1, s%nz
     IF(s%lz_conv(iz)) cycle
     IF(.NOT. komega_BICG_isfinite_c(s%pi(iz)) .OR. &
     &  .NOT. komega_BICG_isfinite_c(s%pi_old(iz))) THEN
        status(3) = iz
        CALL komega_BICG_set_failure(s, status, 5)
        RETURN
     END IF
  END DO
  !
  new_seed = MINLOC(ABS(s%pi(1:s%nz)), 1, .NOT. s%lz_conv(1:s%nz))
  status(3) = new_seed
  !
  IF(ABS(s%pi(new_seed)) < almost0) THEN
     CALL komega_BICG_set_failure(s, status, 3)
     RETURN
  END IF
  !
  IF(new_seed /= s%iz_seed) THEN
     !
     IF(.NOT. komega_BICG_isfinite_c(s%alpha) .OR. &
     &  .NOT. komega_BICG_isfinite_c(s%rho)) THEN
        CALL komega_BICG_set_failure(s, status, 5)
        RETURN
     END IF
     IF(ABS(s%pi_old(new_seed)) < almost0) THEN
        CALL komega_BICG_set_failure(s, status, 3)
        RETURN
     END IF
     alpha_new = s%alpha * s%pi_old(new_seed) / s%pi(new_seed)
     rho_new = s%rho / s%pi_old(new_seed)**2
     IF(.NOT. komega_BICG_isfinite_c(alpha_new) .OR. &
     &  .NOT. komega_BICG_isfinite_c(rho_new)) THEN
        CALL komega_BICG_set_failure(s, status, 5)
        RETURN
     END IF
     !
     ! For restarting
     !
     IF(s%itermax > 0) THEN
        DO jter = 1, s%iter
           IF(.NOT. komega_BICG_isfinite_c(s%pi_save(new_seed, jter - 2)) .OR. &
           &  .NOT. komega_BICG_isfinite_c(s%pi_save(new_seed, jter - 1)) .OR. &
           &  .NOT. komega_BICG_isfinite_c(s%pi_save(new_seed, jter))) THEN
              CALL komega_BICG_set_failure(s, status, 5)
              RETURN
           END IF
           IF(ABS(s%pi_save(new_seed, jter - 1)) < almost0 .OR. &
           &  ABS(s%pi_save(new_seed, jter)) < almost0) THEN
              CALL komega_BICG_set_failure(s, status, 3)
              RETURN
           END IF
        END DO
     END IF
     !
     s%iz_seed = new_seed
     s%z_seed = s%z(s%iz_seed)
     !
     s%alpha = alpha_new
     s%rho = rho_new
     !
     scale = 1d0 / s%pi(s%iz_seed)
     CALL zscal(s%ndim, scale, v2, 1)
     scale = 1d0 / CONJG(s%pi(s%iz_seed))
     CALL zscal(s%ndim, scale, v4, 1)
     !
     ! The converged shifts are frozen: pi_seed is usually small, so that
     ! scaling them at every seed switch would end in an overflow.
     !
     scale = 1d0 / s%pi(s%iz_seed)
     WHERE(.NOT. s%lz_conv(1:s%nz)) s%pi(1:s%nz) = scale * s%pi(1:s%nz)
     !
     scale = 1d0 / s%pi_old(s%iz_seed)
     CALL zscal(s%ndim, scale, s%v3, 1)
     scale = 1d0 / CONJG(s%pi_old(s%iz_seed))
     CALL zscal(s%ndim, scale, s%v5, 1)
     !
     scale = 1d0 / s%pi_old(s%iz_seed)
     WHERE(.NOT. s%lz_conv(1:s%nz)) s%pi_old(1:s%nz) = scale * s%pi_old(1:s%nz)
     !
     ! For restarting
     !
     IF(s%itermax > 0) THEN
        !
        DO jter = 1, s%iter
           !
           s%alpha_save(jter) = s%alpha_save(jter) &
           &                * s%pi_save(s%iz_seed, jter - 1) / s%pi_save(s%iz_seed,jter) 
           s%beta_save(jter) = s%beta_save(jter) &
           &               * (s%pi_save(s%iz_seed, jter - 2) / s%pi_save(s%iz_seed,jter - 1))**2 
           !
           scale = 1d0 / s%pi_save(s%iz_seed, jter - 1)
           CALL zscal(s%nl, scale, s%r_l_save(1:s%nl,jter), 1)
           !
        END DO
        !
        DO jter = 1, s%iter
           scale = 1d0 / s%pi_save(s%iz_seed, jter)
           WHERE(.NOT. s%lz_conv(1:s%nz)) s%pi_save(1:s%nz,jter) = scale * s%pi_save(1:s%nz,jter)
        END DO
        !
     END IF
     !
  END IF
  !
END SUBROUTINE komega_BICG_seed_switch
!>
!! |code| as a default integer. The smallest integer has no absolute value:
!! it gives the largest one (a code must never be taken for 0).
!!
PURE FUNCTION komega_BICG_abs_code(code) RESULT(acode)
  !
  IMPLICIT NONE
  !
  INTEGER,INTENT(IN) :: code
  INTEGER :: acode
  !
  IF(code < - HUGE(code)) THEN
     acode = HUGE(code)
  ELSE
     acode = ABS(code)
  END IF
  !
END FUNCTION komega_BICG_abs_code
!>
!! The largest absolute value of an integer code over the processes of the
!! communicator (the value itself without MPI). Every process leaves a
!! routine with the same decision through this.
!!
FUNCTION komega_BICG_agree_code(code, lmpi0, comm0) RESULT(code_all)
  !
  USE komega_math, ONLY : komega_dmax_comm
  !
  IMPLICIT NONE
  !
  INTEGER,INTENT(IN) :: code, comm0
  LOGICAL,INTENT(IN) :: lmpi0
  INTEGER :: code_all
  !
  REAL(8) :: x(1)
  !
  x(1) = DBLE(komega_BICG_abs_code(code))
  CALL komega_dmax_comm(1, x, lmpi0, comm0)
  code_all = NINT(x(1))
  !
END FUNCTION komega_BICG_agree_code
!>
!! The communicator of a solver object. The reductions would silently be
!! local otherwise, so that
!! - a library built without MPI refuses a communicator,
!! - a library built with MPI requires one as soon as MPI is initialized
!!   (MPI_COMM_SELF for a calculation local to the process).
!!
SUBROUTINE komega_BICG_comm_rule(lmpi0, comm1, info, comm0)
  !
#if defined(__MPI)
  USE mpi, ONLY : MPI_Initialized
#endif
  !
  IMPLICIT NONE
  !
  LOGICAL,INTENT(OUT) :: lmpi0
  INTEGER,INTENT(OUT) :: comm1, info
  INTEGER(C_INT),INTENT(IN),OPTIONAL :: comm0
  !
#if defined(__MPI)
  LOGICAL :: linit
  INTEGER :: ierr
#endif
  !
  lmpi0 = .FALSE.
  comm1 = 0
  info = 0
  !
#if defined(__MPI)
  IF(PRESENT(comm0)) THEN
     lmpi0 = .TRUE.
     comm1 = comm0
  ELSE
     CALL MPI_Initialized(linit, ierr)
     IF(linit) info = KOMEGA_SOLVER_ERR_ARG
  END IF
#else
  IF(PRESENT(comm0)) info = KOMEGA_SOLVER_ERR_ARG
#endif
  !
END SUBROUTINE komega_BICG_comm_rule
!>
!! The agreement of the processes when an object is created: the largest
!! |code| among them, and a comparison of the arguments which must be the
!! same on all of them (vals: nl, nz, itermax, threshold, iter_old; the
!! arrays are compared afterwards by komega_BICG_agree_values, once their
!! sizes are known to be the same). info = minus the
!! largest |code|, or -1 if the codes are 0 and vals differ.
!! It is the only reduction before the solve, and every path of a creation
!! makes it exactly once with the same number of elements (a process which
!! has found an error gives vals = 0: its code decides).
!!
SUBROUTINE komega_BICG_agree_init(code, vals, lmpi0, comm0, info)
  !
  USE komega_math, ONLY : komega_dmax_comm
  !
  IMPLICIT NONE
  !
  INTEGER,INTENT(IN) :: code, comm0
  REAL(8),INTENT(IN) :: vals(BICG_AGREE_COUNT)
  LOGICAL,INTENT(IN) :: lmpi0
  INTEGER,INTENT(OUT) :: info
  !
  REAL(8) :: x(1+2*BICG_AGREE_COUNT)
  !
  ! max(v) and max(-v) = -min(v): the values are the same on all the
  ! processes if and only if max(v) = min(v)
  !
  x(1) = DBLE(komega_BICG_abs_code(code))
  x(2:1+BICG_AGREE_COUNT) = vals(1:BICG_AGREE_COUNT)
  x(2+BICG_AGREE_COUNT:1+2*BICG_AGREE_COUNT) = - vals(1:BICG_AGREE_COUNT)
  CALL komega_dmax_comm(1+2*BICG_AGREE_COUNT, x, lmpi0, comm0)
  info = - NINT(x(1))
  IF(info == 0) THEN
     IF(ANY(x(2:1+BICG_AGREE_COUNT) /= - x(2+BICG_AGREE_COUNT:1+2*BICG_AGREE_COUNT))) &
     &  info = KOMEGA_SOLVER_ERR_ARG
  END IF
  !
END SUBROUTINE komega_BICG_agree_init
!>
!! Are n complex numbers the same on all the processes? Collective: called
!! by all of them with the same n, which komega_BICG_agree_init has
!! established. A number which is not finite counts as 0 (NaN must not
!! enter the reduction); it is found later as code 5.
!!
FUNCTION komega_BICG_agree_values(n, c, lmpi0, comm0) RESULT(lsame)
  !
  USE komega_math, ONLY : komega_dmax_comm
  !
  IMPLICIT NONE
  !
  INTEGER,INTENT(IN) :: n, comm0
  COMPLEX(8),INTENT(IN) :: c(*)
  LOGICAL,INTENT(IN) :: lmpi0
  LOGICAL :: lsame
  !
  ! In pieces of nchunk numbers, in a buffer of fixed size: nothing is
  ! allocated (a process which can not allocate would leave the others in
  ! the reduction) and no product of n is formed. The number of reductions
  ! depends on n only.
  !
  INTEGER,PARAMETER :: nchunk = 64
  REAL(8) :: x(4*nchunk)
  INTEGER :: ii, jj, i0, nn
  !
  lsame = .TRUE.
  IF(.NOT. lmpi0 .OR. n < 1) RETURN
  !
  i0 = 0
  DO WHILE(i0 < n)
     nn = MIN(nchunk, n - i0)
     DO jj = 1, nn
        ii = i0 + jj
        IF(komega_BICG_isfinite_c(c(ii))) THEN
           x(4*jj-3) = DBLE(c(ii))
           x(4*jj-2) = AIMAG(c(ii))
        ELSE
           x(4*jj-3) = 0d0
           x(4*jj-2) = 0d0
        END IF
        x(4*jj-1) = - x(4*jj-3)
        x(4*jj) = - x(4*jj-2)
     END DO
     CALL komega_dmax_comm(4*nn, x, lmpi0, comm0)
     DO jj = 1, nn
        IF(x(4*jj-3) /= - x(4*jj-1) .OR. x(4*jj-2) /= - x(4*jj)) lsame = .FALSE.
     END DO
     i0 = i0 + nn
  END DO
  !
END FUNCTION komega_BICG_agree_values
!>
!! A call which this process refuses before the object is touched (code =
!! -1: object already created, function missing, ...; -2: the object could
!! not be allocated). What it found may be particular to this process, and
!! the others are then in the agreement of komega_BICG_init_core: this
!! process takes part in it, so that none of them waits and all of them
!! obtain an error.
!!
SUBROUTINE komega_BICG_refuse(info, code, comm0)
  !
  IMPLICIT NONE
  !
  INTEGER,INTENT(OUT) :: info
  INTEGER,INTENT(IN) :: code
  INTEGER(C_INT),INTENT(IN),OPTIONAL :: comm0
  !
  INTEGER :: comm1
  LOGICAL :: lmpi1
  REAL(8) :: vals(BICG_AGREE_COUNT)
  !
  CALL komega_BICG_comm_rule(lmpi1, comm1, info, comm0)
  IF(info /= 0) RETURN
  vals(1:BICG_AGREE_COUNT) = 0d0
  CALL komega_BICG_agree_init(code, vals, lmpi1, comm1, info)
  !
END SUBROUTINE komega_BICG_refuse
!>
!! Release everything an object holds. Valid in every state.
!! The diagnostics of the last iteration are kept.
!!
SUBROUTINE komega_BICG_free(s)
  !
  IMPLICIT NONE
  !
  TYPE(komega_bicg_solver),INTENT(INOUT) :: s
  !
  IF(ALLOCATED(s%z)) DEALLOCATE(s%z)
  IF(ALLOCATED(s%pi)) DEALLOCATE(s%pi)
  IF(ALLOCATED(s%pi_old)) DEALLOCATE(s%pi_old)
  IF(ALLOCATED(s%pi_save)) DEALLOCATE(s%pi_save)
  IF(ALLOCATED(s%alpha_save)) DEALLOCATE(s%alpha_save)
  IF(ALLOCATED(s%beta_save)) DEALLOCATE(s%beta_save)
  IF(ALLOCATED(s%v3)) DEALLOCATE(s%v3)
  IF(ALLOCATED(s%v5)) DEALLOCATE(s%v5)
  IF(ALLOCATED(s%p)) DEALLOCATE(s%p)
  IF(ALLOCATED(s%r_l_save)) DEALLOCATE(s%r_l_save)
  IF(ALLOCATED(s%lz_conv)) DEALLOCATE(s%lz_conv)
  IF(ALLOCATED(s%res_conv)) DEALLOCATE(s%res_conv)
  !
  s%ndim = 0
  s%nl = 0
  s%nz = 0
  s%itermax = 0
  s%iter = 0
  s%lmpi = .FALSE.
  s%comm = 0
  s%last_status(1:3) = 0
  s%state = KOMEGA_SOLVER_NONE
  !
END SUBROUTINE komega_BICG_free
!>
!! Allocate & initialize the variables of an object.
!!
!! lcheck = .FALSE. (routines of 3.0.0): the arguments are not examined and a
!! failed allocation ends the program in the run-time library, as before.
!! lcheck = .TRUE. (solver objects): invalid arguments (info = -1; info0 is a
!! code found by the caller) and a failed allocation (-2) are reported. The
!! code is reduced over the processes, and nothing is left allocated
!! unless it is 0 on all of them.
!!
SUBROUTINE komega_BICG_init_core(s, ndim0, nl0, nz0, x, z0, itermax0, threshold0, &
&                                lmpi0, comm0, lcheck, lclearx, info0, rvals, info)
  !
  USE komega_math, ONLY : zcopy, komega_finite_c
  !
  IMPLICIT NONE
  !
  TYPE(komega_bicg_solver),INTENT(INOUT) :: s
  INTEGER,INTENT(IN) :: ndim0, nl0, nz0, itermax0, comm0, info0
  REAL(8),INTENT(IN) :: threshold0
  COMPLEX(8),INTENT(IN) :: z0(*)
  COMPLEX(8),INTENT(INOUT) :: x(*)
  LOGICAL,INTENT(IN) :: lmpi0, lcheck
  REAL(8),INTENT(IN) :: rvals(2)
  LOGICAL,INTENT(IN) :: lclearx
  INTEGER,INTENT(OUT) :: info
  !
  INTEGER :: ierr
  INTEGER(8) :: i8
  REAL(8) :: vals(BICG_AGREE_COUNT)
  !
  info = info0
  !
  IF(lcheck) THEN
     !
     IF(info == 0 .AND. (ndim0 < 0 .OR. nl0 < 0 .OR. nz0 < 1 .OR. itermax0 < 0)) &
     &  info = KOMEGA_SOLVER_ERR_ARG
     !
     ! The shifts and the threshold must be finite numbers
     !
     IF(info == 0) THEN
        IF(.NOT. komega_BICG_isfinite_r(threshold0) .OR. &
        &  .NOT. komega_finite_c(nz0, z0)) info = KOMEGA_SOLVER_ERR_ARG
     END IF
     !
     ! The sizes must fit a default integer where they are multiplied
     !
     IF(info == 0) THEN
        IF(INT(nl0, 8) * INT(nz0, 8) > INT(HUGE(nl0), 8) .OR. &
        &  INT(nl0, 8) * INT(MAX(itermax0, 1), 8) > INT(HUGE(nl0), 8)) info = KOMEGA_SOLVER_ERR_ARG
     END IF
     !
     ! What must be the same on all the processes (komega_BICG_agree_init):
     ! nl, nz, itermax (as given by the caller: rvals(2)), threshold and
     ! iter_old of a restart (rvals(1))
     !
     vals(1:BICG_AGREE_COUNT) = 0d0
     IF(info == 0) THEN
        vals(1) = DBLE(nl0)
        vals(2) = DBLE(nz0)
        vals(3) = rvals(2)
        vals(4) = threshold0
        vals(5) = rvals(1)
     END IF
     !
     IF(info == 0) THEN
        ALLOCATE(s%z(nz0), s%v3(ndim0), s%v5(ndim0), s%pi(nz0), s%pi_old(nz0), &
        &        s%p(nl0,nz0), s%lz_conv(nz0), s%res_conv(nz0), STAT = ierr)
        IF(ierr == 0 .AND. itermax0 > 0) &
        &  ALLOCATE(s%alpha_save(itermax0), s%beta_save(itermax0), &
        &           s%r_l_save(nl0,itermax0), s%pi_save(nz0,-1:itermax0), STAT = ierr)
        IF(ierr /= 0) info = KOMEGA_SOLVER_ERR_MEMORY
     END IF
     !
     ! A process which failed must not leave while the others go on to the
     ! reductions of the solve.
     !
     IF(info /= 0) vals(1:BICG_AGREE_COUNT) = 0d0
     ierr = info
     CALL komega_BICG_agree_init(ierr, vals, lmpi0, comm0, info)
     !
     ! nz is now the same everywhere: the shifts themselves
     !
     IF(info == 0) THEN
        IF(.NOT. komega_BICG_agree_values(nz0, z0, lmpi0, comm0)) info = KOMEGA_SOLVER_ERR_ARG
     END IF
     IF(info /= 0) THEN
        CALL komega_BICG_free(s)
        RETURN
     END IF
     !
  ELSE
     !
     ALLOCATE(s%z(nz0), s%v3(ndim0), s%v5(ndim0), s%pi(nz0), s%pi_old(nz0), &
     &        s%p(nl0,nz0), s%lz_conv(nz0), s%res_conv(nz0))
     IF(itermax0 > 0) &
     &  ALLOCATE(s%alpha_save(itermax0), s%beta_save(itermax0), &
     &           s%r_l_save(nl0,itermax0), s%pi_save(nz0,-1:itermax0))
     !
  END IF
  !
  s%ndim = ndim0
  s%nl = nl0
  s%nz = nz0
  s%itermax = itermax0
  s%threshold = threshold0
  s%comm = comm0
  s%lmpi = lmpi0
  !
  CALL zcopy(s%nz,z0,1,s%z,1)
  s%v3(1:s%ndim) = CMPLX(0d0, 0d0, KIND(0d0))
  s%v5(1:s%ndim) = CMPLX(0d0, 0d0, KIND(0d0))
  s%p(1:s%nl,1:s%nz) = CMPLX(0d0, 0d0, KIND(0d0))
  IF(lclearx) THEN
     DO i8 = 1_8, INT(s%nl, 8) * INT(s%nz, 8)
        x(i8) = CMPLX(0d0, 0d0, KIND(0d0))
     END DO
  END IF
  s%pi(1:s%nz) = CMPLX(1d0, 0d0, KIND(0d0))
  s%pi_old(1:s%nz) = CMPLX(1d0, 0d0, KIND(0d0))
  s%rho = CMPLX(1d0, 0d0, KIND(0d0))
  s%alpha = CMPLX(1d0, 0d0, KIND(0d0))
  s%alpha_old = CMPLX(1d0, 0d0, KIND(0d0))
  s%beta = CMPLX(0d0, 0d0, KIND(0d0))
  s%iz_seed = 1
  s%z_seed = s%z(s%iz_seed)
  s%iter = 0
  s%lz_conv(1:s%nz) = .FALSE.
  s%res_conv(1:s%nz) = 0d0
  !
  ! No residual is known before the first iteration has finished
  ! (*_getresidual returns this value then, also after a first iteration
  ! which failed).
  !
  s%resnorm = HUGE(1d0)
  s%diag_stage = 0
  s%diag_iter = 0
  s%diag_seed = s%iz_seed
  s%diag_values(1:BICG_DIAG_VALUE_COUNT) = CMPLX(0d0, 0d0, KIND(0d0))
  !
  IF(s%itermax > 0) s%pi_save(1:s%nz,-1:0) = CMPLX(1d0, 0d0, KIND(0d0))
  !
  s%last_status(1:3) = 0
  s%state = KOMEGA_SOLVER_READY
  !
END SUBROUTINE komega_BICG_init_core
!>
!! Restart by input: komega_BICG_init_core, then the saved iterations are
!! replayed (see komega_BICG_init_core for lcheck, info0 and info).
!!
SUBROUTINE komega_BICG_restart_core(s, ndim0, nl0, nz0, x, z0, itermax0, threshold0, status, &
& iter_old, v2, v12, v4, v14, alpha_save0, beta_save0, z_seed0, r_l_save0, &
& lmpi0, comm0, lcheck, info0, info)
  !
  USE komega_math, ONLY : zcopy, komega_zdotc_comm, komega_finite_c, komega_all_comm
  !
  IMPLICIT NONE
  !
  TYPE(komega_bicg_solver),INTENT(INOUT) :: s
  INTEGER,INTENT(IN) :: ndim0, nl0, nz0, itermax0, comm0, info0
  REAL(8),INTENT(IN) :: threshold0
  COMPLEX(8),INTENT(IN) :: z0(*)
  COMPLEX(8),INTENT(INOUT) :: x(*)
  INTEGER,INTENT(INOUT) :: status(3)
  LOGICAL,INTENT(IN) :: lmpi0, lcheck
  INTEGER,INTENT(OUT) :: info
  !
  ! For Restarting
  !
  INTEGER,INTENT(IN) :: iter_old
  COMPLEX(8),INTENT(IN) :: alpha_save0(*), beta_save0(*), z_seed0
  COMPLEX(8),INTENT(IN) :: r_l_save0(MAX(nl0,1),*)
  COMPLEX(8),INTENT(INOUT) :: v2(*), v12(*)
  COMPLEX(8),INTENT(INOUT) :: v4(*), v14(*)
  !
  INTEGER :: iz, jter, info1, istop
  INTEGER :: itermax_alloc
  REAL(8) :: rvals(2)
  INTEGER(8) :: i8
  LOGICAL :: lfinite
  REAL(8) :: pi_min
  REAL(8),PARAMETER :: pi_ratio_max = 1d150
  !
  ! The arrays for the restart data must hold the iter_old replayed
  ! iterations: a positive itermax0 below iter_old is regarded as iter_old.
  !
  itermax_alloc = itermax0
  IF(itermax0 > 0 .AND. itermax0 < iter_old) itermax_alloc = iter_old
  !
  info1 = info0
  !
  ! Objects: at least one iteration to replay (komega_bicg_solver_create
  ! starts a solve). With iter_old = 0 a stop would be status(1) = -0, which
  ! can not be told from "go on".
  !
  IF(lcheck .AND. info1 == 0 .AND. iter_old < 1) info1 = KOMEGA_SOLVER_ERR_ARG
  !
  ! nl * iter_old (the size of r_l_save0) must fit a default integer, also
  ! with itermax0 = 0. The error goes into the agreement of init_core.
  !
  IF(lcheck .AND. info1 == 0) THEN
     IF(INT(nl0, 8) * INT(iter_old, 8) > INT(HUGE(nl0), 8)) info1 = KOMEGA_SOLVER_ERR_ARG
  END IF
  !
  ! iter_old is compared between the processes at the creation of an object
  !
  rvals(1) = 0d0
  IF(lcheck .AND. info1 == 0) rvals(1) = DBLE(iter_old)
  rvals(2) = DBLE(itermax0)
  !
  CALL komega_BICG_init_core(s, ndim0, nl0, nz0, x, z0, itermax_alloc, threshold0, &
  &                          lmpi0, comm0, lcheck, .FALSE., info1, rvals, info)
  IF(info /= 0) RETURN
  !
  ! Objects: the scalars of the restart data must be the same on all the
  ! processes (iter_old is, by now). All the processes make the three
  ! comparisons, whatever the result of the first ones.
  !
  IF(lcheck) THEN
     lfinite = komega_BICG_agree_values(iter_old, alpha_save0, lmpi0, comm0)
     lfinite = komega_BICG_agree_values(iter_old, beta_save0, lmpi0, comm0) .AND. lfinite
     lfinite = komega_BICG_agree_values(1, (/z_seed0/), lmpi0, comm0) .AND. lfinite
     IF(.NOT. lfinite) THEN
        CALL komega_BICG_free(s)
        info = KOMEGA_SOLVER_ERR_ARG
        RETURN
     END IF
  END IF
  !
  ! x is cleared only now: a refused restart leaves it as it was
  !
  DO i8 = 1_8, INT(s%nl, 8) * INT(s%nz, 8)
     x(i8) = CMPLX(0d0, 0d0, KIND(0d0))
  END DO
  !
  s%z_seed = z_seed0
  s%iz_seed = 0
  !
  status(1:3) = 0
  !
  DO jter = 1, iter_old
     !
     s%iter = jter
     !
     s%beta = beta_save0(s%iter)
     s%alpha_old = s%alpha
     s%alpha = alpha_save0(s%iter)
     !
     ! For restarting
     !
     IF(s%itermax > 0) THEN
        s%alpha_save(s%iter) = s%alpha
        s%beta_save(s%iter) = s%beta
        CALL zcopy(s%nl,r_l_save0(1:s%nl,s%iter),1,s%r_l_save(1:s%nl,s%iter),1)
     END IF
     !
     ! Shifted equation
     !
     CALL komega_BICG_shiftedeqn(s, r_l_save0(1:s%nl,s%iter), x)
     !
     ! The residual norms of the replayed iterations are not saved, so that the
     ! convergence cannot be checked against the threshold here. Without any
     ! freezing, however, pi of the fast shifts overflows. Freeze the shifts
     ! whose residual (proportional to 1/|pi|) is negligible compared with the
     ! largest one. The shift of the largest residual itself is never frozen.
     !
     pi_min = MINVAL(ABS(s%pi(1:s%nz)), MASK=.NOT. s%lz_conv(1:s%nz))
     WHERE(ABS(s%pi(1:s%nz)) / pi_ratio_max > pi_min) s%lz_conv(1:s%nz) = .TRUE.
     !
  END DO
  !
  ! Rewind
  !
  s%iter = iter_old 
  !
  CALL zcopy(s%ndim,v12,1,s%v3,1)
  CALL zcopy(s%ndim,v14,1,s%v5,1)
  s%rho = komega_zdotc_comm(s%ndim,s%v5,s%v3,s%lmpi,s%comm)
  !
  ! Seed Switching
  !
  CALL komega_BICG_seed_switch(s, v2,v4,status)
  !
  ! Convergence check
  !
  s%resnorm = SQRT(DBLE(komega_zdotc_comm(s%ndim,v2,v2,s%lmpi,s%comm)))
  !
  ! The seed switch stopped (pi_seed = 0, or NaN/Inf). The failure must not
  ! be replaced by "converged" or "itermax reached" below. Its scalars come
  ! from the restart data, which are the same on all processes in a correct
  ! program; the code is reduced nevertheless, so that a process whose data
  ! are damaged does not return alone while the others wait below.
  !
  istop = komega_BICG_agree_code(status(2), s%lmpi, s%comm)
  IF(istop /= 0) THEN
     IF(status(2) == 0) CALL komega_BICG_set_failure(s, status, istop)
     status(1) = - s%iter
     status(2) = istop
     status(3) = komega_BICG_agree_code(status(3), s%lmpi, s%comm)
     IF(s%ndim > 0) v12(1) = s%resnorm
     RETURN
  END IF
  !
  DO iz = 1, s%nz
     IF(s%lz_conv(iz)) cycle
     IF(ABS(s%resnorm/s%pi(iz)) < s%threshold) THEN
        s%lz_conv(iz) = .TRUE.
        s%res_conv(iz) = ABS(s%resnorm/s%pi(iz))
     END IF
  END DO
  !
  ! NaN or Inf in the saved data, or produced while they are replayed.
  ! The vectors, r_l_save0 and x may differ between the processes, so the
  ! decision is reduced over them. The scalars are the same everywhere in a
  ! correct program, and are part of the reduced decision all the same.
  ! (The shadow residual v4 enters none of the scalars.)
  !
  lfinite = komega_BICG_isfinite_r(s%resnorm) .AND. &
  &         komega_BICG_isfinite_c(s%rho) .AND. komega_finite_c(s%nz, s%pi) .AND. &
  &         komega_finite_c(iter_old, alpha_save0) .AND. &
  &         komega_finite_c(iter_old, beta_save0)
  lfinite = komega_all_comm(lfinite .AND. &
  &                         komega_finite_c(s%nl*iter_old, r_l_save0) .AND. &
  &                         komega_finite_c(s%nl*s%nz, x) .AND. &
  &                         komega_finite_c(s%ndim, v4), s%lmpi, s%comm)
  !
  IF(.NOT. lfinite) THEN
     !
     ! Non-finite data
     !
     CALL komega_BICG_set_failure(s, status, 5)
  ELSE IF(s%resnorm < s%threshold) THEN
     !
     ! Converged
     !
     status(1) = - s%iter
     status(2) = 0
  ELSE IF(s%iter == s%itermax) THEN
     !
     ! NOT Converged in itermax
     !
     status(1) = - s%iter
     status(2) = 1
  ELSE IF(status(2) == 3) THEN
     !
     ! pi_seed becomes zero
     !
     status(1) = - s%iter
  ELSE
     !
     ! Continue
     !
     status(1) = s%iter
     status(2) = 0
  END IF
  !
  IF(s%ndim > 0) v12(1) = s%resnorm
  !
END SUBROUTINE komega_BICG_restart_core
!>
!! Update x, p, r: one iteration on the object s
!!
SUBROUTINE komega_BICG_update_core(s, v12, v2, v14, v4, x, r_l, status)
  !
  USE komega_math, ONLY : komega_zdotc_comm_loc, zcopy, &
  &                       komega_finite_c, komega_all_comm
  !
  IMPLICIT NONE
  !
  TYPE(komega_bicg_solver),INTENT(INOUT) :: s
  !
  COMPLEX(C_DOUBLE_COMPLEX),INTENT(INOUT) :: v12(s%ndim), v2(s%ndim), v14(s%ndim), v4(s%ndim), x(s%nl,s%nz)
  COMPLEX(C_DOUBLE_COMPLEX),INTENT(IN) :: r_l(s%nl)
  INTEGER(C_INT),INTENT(INOUT) :: status(3)
  !
  INTEGER :: iz
  REAL(8) :: res_shift
  COMPLEX(8) :: rho_old, alpha_inner, alpha_denom, resdot, rayleigh
  LOGICAL :: centered_first_step
  LOGICAL :: lfinite
  !
  s%iter = s%iter + 1
  status(1:3) = 0
  status(3) = s%iz_seed
  s%diag_stage = 1
  s%diag_iter = s%iter
  s%diag_seed = s%iz_seed
  s%diag_values(1:BICG_DIAG_VALUE_COUNT) = CMPLX(0d0, 0d0, KIND(0d0))
  s%diag_values(13) = s%z_seed
  IF(s%iz_seed >= 1 .AND. s%iz_seed <= s%nz) s%diag_values(14) = s%pi(s%iz_seed)
  !
  rho_old = s%rho
  s%rho = komega_zdotc_comm_loc(s%ndim,v4,v2,s%lmpi,s%comm,s%diag_values(1))
  s%diag_values(2) = s%rho
  s%diag_stage = 2
  IF(.NOT. komega_BICG_isfinite_c(s%rho)) THEN
     CALL komega_BICG_set_failure(s, status, 5)
     RETURN
  END IF
  IF(s%iter == 1) THEN
     s%beta = CMPLX(0d0, 0d0, KIND(0d0))
  ELSE
     IF(.NOT. komega_BICG_isfinite_c(rho_old)) THEN
        CALL komega_BICG_set_failure(s, status, 5)
        RETURN
     END IF
     IF(ABS(rho_old) < almost0) THEN
        CALL komega_BICG_set_failure(s, status, 4)
        RETURN
     END IF
     s%beta = s%rho / rho_old
     IF(.NOT. komega_BICG_isfinite_c(s%beta)) THEN
        CALL komega_BICG_set_failure(s, status, 5)
        RETURN
     END IF
  END IF
  s%diag_values(3) = s%beta
  s%diag_stage = 3
  s%alpha_old = s%alpha
  s%diag_values(7) = s%alpha_old
  s%diag_stage = 4
  IF(.NOT. komega_BICG_isfinite_c(s%alpha)) THEN
     CALL komega_BICG_set_failure(s, status, 5)
     RETURN
  END IF
  ! (only an exact zero: alpha scales with 1/H and may be small)
  IF(ABS(s%alpha) == 0d0) THEN
     CALL komega_BICG_set_failure(s, status, 2)
     RETURN
  END IF
  centered_first_step = .FALSE.
  IF(s%iter == 1 .AND. ABS(s%rho) >= almost0) THEN
     alpha_inner = komega_zdotc_comm_loc(s%ndim,v4,v12,s%lmpi,s%comm,s%diag_values(4))
     rayleigh = alpha_inner / s%rho
     ! Near a pole the detuning can be lost in the quotient or the first
     ! shift factor. Retain the direct shifted product for such grids.
     IF(komega_BICG_isfinite_c(rayleigh)) THEN
        centered_first_step = ALL(ABS(s%z - rayleigh) > SQRT(EPSILON(1d0)) * &
        & MAX(ABS(s%z_seed), ABS(rayleigh), ABS(s%z_seed - rayleigh)))
     END IF
  END IF
  IF(centered_first_step) THEN
     ! beta_1 = 0. Form (H - rayleigh) r before the seed switch amplifies
     ! roundoff in the subtraction r - alpha * (z_seed - H) r.
     s%diag_values(4) = s%z_seed * s%diag_values(1) - s%diag_values(4)
     alpha_inner = (s%z_seed - rayleigh) * s%rho
     v12(1:s%ndim) = rayleigh * v2(1:s%ndim) - v12(1:s%ndim)
     v14(1:s%ndim) = CONJG(rayleigh) * v4(1:s%ndim) - v14(1:s%ndim)
  ELSE
     v12(1:s%ndim) = s%z_seed * v2(1:s%ndim) - v12(1:s%ndim)
     v14(1:s%ndim) = CONJG(s%z_seed) * v4(1:s%ndim) - v14(1:s%ndim)
     alpha_inner = komega_zdotc_comm_loc(s%ndim,v4,v12,s%lmpi,s%comm,s%diag_values(4))
  END IF
  s%diag_values(5) = alpha_inner
  alpha_denom = alpha_inner - s%beta * s%rho / s%alpha
  s%diag_values(6) = alpha_denom
  s%diag_stage = 5
  !
  IF(.NOT. komega_BICG_isfinite_c(alpha_denom)) THEN
     CALL komega_BICG_set_failure(s, status, 5)
     RETURN
  END IF
  IF(ABS(alpha_denom) < almost0) THEN
     CALL komega_BICG_set_failure(s, status, 2)
     RETURN
  ELSE IF(ABS(s%rho) < almost0) THEN
     CALL komega_BICG_set_failure(s, status, 4)
     RETURN
  END IF
  s%alpha = s%rho / alpha_denom
  s%diag_values(8) = s%alpha
  s%diag_stage = 6
  IF(.NOT. komega_BICG_isfinite_c(s%alpha)) THEN
     CALL komega_BICG_set_failure(s, status, 5)
     RETURN
  END IF
  !
  s%diag_stage = 7
  CALL komega_BICG_check_projection(s, r_l, status)
  IF(status(2) /= 0) RETURN
  CALL komega_BICG_check_shiftedeqn(s, status)
  IF(status(2) /= 0) RETURN
  s%diag_stage = 8
  !
  ! For restarting
  !
  IF(s%itermax > 0) THEN
     s%alpha_save(s%iter) = s%alpha
     s%beta_save(s%iter) = s%beta
     CALL zcopy(s%nl,r_l,1,s%r_l_save(1:s%nl,s%iter),1)
  END IF
  !
  ! Shifted equation
  !
  CALL komega_BICG_shiftedeqn(s, r_l, x)
  s%diag_stage = 9
  !
  ! Update residual
  !
  IF(centered_first_step) THEN
     v12(1:s%ndim) = -s%alpha * v12(1:s%ndim)
     v14(1:s%ndim) = -CONJG(s%alpha) * v14(1:s%ndim)
  ELSE
     v12(1:s%ndim) = (1d0 + s%alpha * s%beta / s%alpha_old) * v2(1:s%ndim) &
     &           - s%alpha * v12(1:s%ndim) &
     &           - s%alpha * s%beta / s%alpha_old * s%v3(1:s%ndim)
     v14(1:s%ndim) = (1d0 + CONJG(s%alpha * s%beta / s%alpha_old)) * v4(1:s%ndim) &
     &           - CONJG(s%alpha) * v14(1:s%ndim) &
     &           - CONJG(s%alpha * s%beta / s%alpha_old) * s%v5(1:s%ndim)
  END IF
  CALL zcopy(s%ndim,v2,1,s%v3,1)
  CALL zcopy(s%ndim,v12,1,v2,1)
  CALL zcopy(s%ndim,v4,1,s%v5,1)
  CALL zcopy(s%ndim,v14,1,v4,1)
  IF(s%ndim > 0) THEN
     s%diag_values(9) = v2(1)
     s%diag_values(10) = v4(1)
  END IF
  s%diag_stage = 10
  !
  ! Seed Switching
  !
  s%diag_stage = 11
  CALL komega_BICG_seed_switch(s, v2,v4,status)
  IF(status(2) /= 0) RETURN
  s%diag_seed = s%iz_seed
  s%diag_values(13) = s%z_seed
  IF(s%iz_seed >= 1 .AND. s%iz_seed <= s%nz) s%diag_values(14) = s%pi(s%iz_seed)
  s%diag_stage = 12
  !
  ! Convergence check
  !
  resdot = komega_zdotc_comm_loc(s%ndim,v2,v2,s%lmpi,s%comm,s%diag_values(11))
  s%diag_values(12) = resdot
  s%diag_stage = 13
  IF(.NOT. komega_BICG_isfinite_c(resdot) .OR. DBLE(resdot) < 0d0) THEN
     CALL komega_BICG_set_failure(s, status, 5)
     RETURN
  END IF
  s%resnorm = SQRT(DBLE(resdot))
  IF(.NOT. komega_BICG_isfinite_r(s%resnorm)) THEN
     CALL komega_BICG_set_failure(s, status, 5)
     RETURN
  END IF
  s%diag_stage = 14
  !
  DO iz = 1, s%nz
     IF(s%lz_conv(iz)) cycle
     IF(.NOT. komega_BICG_isfinite_c(s%pi(iz))) THEN
        status(3) = iz
        CALL komega_BICG_set_failure(s, status, 5)
        RETURN
     END IF
     IF(ABS(s%pi(iz)) < almost0) THEN
        status(3) = iz
        CALL komega_BICG_set_failure(s, status, 3)
        RETURN
     END IF
     res_shift = ABS(s%resnorm/s%pi(iz))
     IF(.NOT. komega_BICG_isfinite_r(res_shift)) THEN
        status(3) = iz
        CALL komega_BICG_set_failure(s, status, 5)
        RETURN
     END IF
     IF(res_shift < s%threshold) THEN
        s%lz_conv(iz) = .TRUE.
        s%res_conv(iz) = res_shift
     END IF
  END DO
  !
  ! The projected solution can overflow while every scalar above is finite,
  ! and the shadow residual of the last iteration is not used again (NaN from
  ! the H^dagger product would go unnoticed). Both are local data: the
  ! decision is reduced over the processes.
  !
  lfinite = komega_finite_c(s%nl*s%nz, x)
  IF(s%resnorm < s%threshold .OR. s%iter == s%itermax) &
  &  lfinite = lfinite .AND. komega_finite_c(s%ndim, v4)
  IF(.NOT. komega_all_comm(lfinite, s%lmpi, s%comm)) THEN
     CALL komega_BICG_set_failure(s, status, 5)
     RETURN
  END IF
  !
  IF(s%resnorm < s%threshold) THEN
     !
     ! Converged
     !
     status(1) = - s%iter
     status(2) = 0
  ELSE IF(s%iter == s%itermax) THEN
     !
     ! NOT Converged in itermax
     !
     status(1) = - s%iter
     status(2) = 1
  ELSE IF(status(2) == 2) THEN
     !
     ! alpha becomes infinite
     !
     status(1) = - s%iter
  ELSE IF(status(2) == 3) THEN
     !
     ! pi_seed becomes zero
     !
     status(1) = - s%iter
  ELSE IF(status(2) == 4) THEN
     !
     ! rho becomes zero
     !
     status(1) = - s%iter
  ELSE
     !
     ! Continue
     !
     status(1) = s%iter
     status(2) = 0
  END IF
  !
  IF(s%ndim > 0) v12(1) = s%resnorm
  s%diag_stage = 15
  !
END SUBROUTINE komega_BICG_update_core
!>
!! Return saved alpha, beta, r_l
!!
SUBROUTINE komega_BICG_getcoef_core(s, alpha_save0, beta_save0, z_seed0, r_l_save0)
  !
  USE komega_math, ONLY : zcopy
  !
  IMPLICIT NONE
  !
  TYPE(komega_bicg_solver),INTENT(INOUT) :: s
  COMPLEX(8),INTENT(INOUT) :: alpha_save0(*), beta_save0(*), z_seed0
  COMPLEX(8),INTENT(INOUT) :: r_l_save0(*)
  !
  z_seed0 = s%z_seed
  CALL zcopy(s%iter,s%alpha_save,1,alpha_save0,1)
  CALL zcopy(s%iter,s%beta_save,1,beta_save0,1)
  CALL zcopy(s%nl*s%iter,s%r_l_save,1,r_l_save0,1)
  !
END SUBROUTINE komega_BICG_getcoef_core
!>
!! Return r_old
!!
SUBROUTINE komega_BICG_getvec_core(s, r_old, r_tilde_old)
  !
  USE komega_math, ONLY : zcopy
  !
  IMPLICIT NONE
  !
  TYPE(komega_bicg_solver),INTENT(INOUT) :: s
  COMPLEX(8),INTENT(INOUT) :: r_old(*), r_tilde_old(*)
  !
  CALL zcopy(s%ndim,s%v3,1,r_old,1)
  CALL zcopy(s%ndim,s%v5,1,r_tilde_old,1)
  !
END SUBROUTINE komega_BICG_getvec_core
!>
!! Return Residual Norm
!!
SUBROUTINE komega_BICG_getresidual_core(s, res)
  !
  IMPLICIT NONE
  !
  TYPE(komega_bicg_solver),INTENT(INOUT) :: s
  REAL(8),INTENT(INOUT) :: res(s%nz)
  !
  IF(s%resnorm >= HUGE(1d0)) THEN
     !
     ! No iteration has finished since *_init
     !
     res(1:s%nz) = HUGE(1d0)
     RETURN
  END IF
  !
  WHERE(s%lz_conv(1:s%nz))
     res(1:s%nz) = s%res_conv(1:s%nz)
  ELSEWHERE
     res(1:s%nz) = s%resnorm / ABS(s%pi(1:s%nz))
  END WHERE
  !
END SUBROUTINE komega_BICG_getresidual_core
!
! ---------------------------------------------------------------------
! Routines of 3.0.0. Names, arguments, status and results are unchanged;
! they act on the state kept by this module (bicg_default).
!
! lz_conv of komega_parameter is allocated during the solve, as it was in
! 3.0.0: it is what tells the other solvers of that module (and the block
! solver) that a solve is in progress, so that the behaviour of a second
! *_init before *_finalize is the one of 3.0.0.
! ---------------------------------------------------------------------
!>
!! Allocate & initialize variables
!!
SUBROUTINE komega_BICG_init(ndim0, nl0, nz0, x, z0, itermax0, threshold0, comm0) BIND(C)
  !
  USE komega_parameter, ONLY : lz_conv
  !
  IMPLICIT NONE
  !
  INTEGER(C_INT),INTENT(IN) :: ndim0, nl0, nz0, itermax0
  REAL(C_DOUBLE),INTENT(IN) :: threshold0
  COMPLEX(C_DOUBLE_COMPLEX),INTENT(IN) :: z0(nz0)
  COMPLEX(C_DOUBLE_COMPLEX),INTENT(OUT) :: x(nl0,nz0)
  INTEGER(C_INT),INTENT(IN),OPTIONAL :: comm0
  !
  INTEGER :: comm1, info
  LOGICAL :: lmpi1
  !
  comm1 = 0
  IF(PRESENT(comm0)) comm1 = comm0
  lmpi1 = .FALSE.
#if defined(__MPI)
  IF(PRESENT(comm0)) lmpi1 = .TRUE.
#endif
  !
  ALLOCATE(lz_conv(nz0))
  lz_conv(1:nz0) = .FALSE.
  !
  CALL komega_BICG_init_core(bicg_default, ndim0, nl0, nz0, x, z0, itermax0, threshold0, &
  &                          lmpi1, comm1, .FALSE., .TRUE., 0, (/0d0, DBLE(itermax0)/), info)
  !
END SUBROUTINE komega_BICG_init
!
! Restart by input
!
SUBROUTINE komega_BICG_restart(ndim0, nl0, nz0, x, z0, itermax0, threshold0, status, &
& iter_old, v2, v12, v4, v14, alpha_save0, beta_save0, z_seed0, r_l_save0, comm0) BIND(C)
  !
  USE komega_parameter, ONLY : lz_conv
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
  COMPLEX(C_DOUBLE_COMPLEX),INTENT(INOUT) :: v4(ndim0), v14(ndim0)
  !
  INTEGER :: comm1, info
  LOGICAL :: lmpi1
  !
  comm1 = 0
  IF(PRESENT(comm0)) comm1 = comm0
  lmpi1 = .FALSE.
#if defined(__MPI)
  IF(PRESENT(comm0)) lmpi1 = .TRUE.
#endif
  !
  ALLOCATE(lz_conv(nz0))
  lz_conv(1:nz0) = .FALSE.
  !
  CALL komega_BICG_restart_core(bicg_default, ndim0, nl0, nz0, x, z0, itermax0, threshold0, &
  & status, iter_old, v2, v12, v4, v14, alpha_save0, beta_save0, z_seed0, r_l_save0, &
  & lmpi1, comm1, .FALSE., 0, info)
  !
END SUBROUTINE komega_BICG_restart
!>
!! Update x, p, r
!!
SUBROUTINE komega_BICG_update(v12, v2, v14, v4, x, r_l, status) BIND(C)
  !
  IMPLICIT NONE
  !
  COMPLEX(C_DOUBLE_COMPLEX),INTENT(INOUT) :: v12(bicg_default%ndim), v2(bicg_default%ndim), &
  &                                          v14(bicg_default%ndim), v4(bicg_default%ndim), &
  &                                          x(bicg_default%nl,bicg_default%nz)
  COMPLEX(C_DOUBLE_COMPLEX),INTENT(IN) :: r_l(bicg_default%nl)
  INTEGER(C_INT),INTENT(INOUT) :: status(3)
  !
  CALL komega_BICG_update_core(bicg_default, v12, v2, v14, v4, x, r_l, status)
  !
END SUBROUTINE komega_BICG_update
!>
!! Return saved alpha, beta, r_l
!!
SUBROUTINE komega_BICG_getcoef(alpha_save0, beta_save0, z_seed0, r_l_save0) BIND(C)
  !
  IMPLICIT NONE
  !
  COMPLEX(C_DOUBLE_COMPLEX),INTENT(OUT) :: alpha_save0(bicg_default%iter), &
  &                                        beta_save0(bicg_default%iter), z_seed0
  COMPLEX(C_DOUBLE_COMPLEX),INTENT(OUT) :: r_l_save0(bicg_default%nl,bicg_default%iter)
  !
  CALL komega_BICG_getcoef_core(bicg_default, alpha_save0, beta_save0, z_seed0, r_l_save0)
  !
END SUBROUTINE komega_BICG_getcoef
!>
!! Return r_old
!!
SUBROUTINE komega_BICG_getvec(r_old, r_tilde_old) BIND(C)
  !
  IMPLICIT NONE
  !
  COMPLEX(C_DOUBLE_COMPLEX),INTENT(OUT) :: r_old(bicg_default%ndim), &
  &                                        r_tilde_old(bicg_default%ndim)
  !
  CALL komega_BICG_getvec_core(bicg_default, r_old, r_tilde_old)
  !
END SUBROUTINE komega_BICG_getvec
!>
!! Return Residual Norm
!!
!! For a converged shift, that of the iteration where it converged (its
!! solution has not been updated since).
!!
SUBROUTINE komega_BICG_getresidual(res) BIND(C)
  !
  IMPLICIT NONE
  !
  REAL(C_DOUBLE),INTENT(OUT) :: res(bicg_default%nz)
  !
  CALL komega_BICG_getresidual_core(bicg_default, res)
  !
END SUBROUTINE komega_BICG_getresidual
!>
!! Return the most recent BiCG scalar-stage diagnostic without communication.
!!
SUBROUTINE komega_BICG_getdiag(stage0, iter0, seed0, values0) BIND(C)
  !
  IMPLICIT NONE
  !
  INTEGER(C_INT),INTENT(OUT) :: stage0, iter0, seed0
  COMPLEX(C_DOUBLE_COMPLEX),INTENT(OUT) :: values0(BICG_DIAG_VALUE_COUNT)
  !
  stage0 = bicg_default%diag_stage
  iter0 = bicg_default%diag_iter
  seed0 = bicg_default%diag_seed
  values0(1:BICG_DIAG_VALUE_COUNT) = bicg_default%diag_values(1:BICG_DIAG_VALUE_COUNT)
  !
END SUBROUTINE komega_BICG_getdiag
!>
!! Deallocate private arrays
!!
SUBROUTINE komega_BICG_finalize() BIND(C)
  !
  USE komega_parameter, ONLY : lz_conv
  !
  IMPLICIT NONE
  !
  ! (without a solve in progress this ends the program, as in 3.0.0)
  !
  DEALLOCATE(lz_conv)
  !
  CALL komega_BICG_free(bicg_default)
  !
END SUBROUTINE komega_BICG_finalize
!
! ---------------------------------------------------------------------
! Solver objects (experimental; names and arguments may change before the
! next release). The same recurrences on an object of the caller: several
! solves can be in progress in one process, and no call ends the program.
!
! Codes (info): 0 success, KOMEGA_SOLVER_ERR_ARG (-1) invalid argument or
! call not allowed in the state of the object, KOMEGA_SOLVER_ERR_MEMORY (-2).
! status(3) has the meaning of komega_BICG_update.
! ---------------------------------------------------------------------
!>
!! State after a restart or an iteration which returned status
!!
SUBROUTINE komega_BICG_set_state(s, status, state_continue)
  !
  IMPLICIT NONE
  !
  TYPE(komega_bicg_solver),INTENT(INOUT) :: s
  INTEGER,INTENT(IN) :: status(3), state_continue
  !
  s%last_status(1:3) = status(1:3)
  IF(status(1) >= 0) THEN
     s%state = state_continue
  ELSE IF(status(2) == 0 .OR. status(2) == 1) THEN
     s%state = KOMEGA_SOLVER_STOPPED
  ELSE
     s%state = KOMEGA_SOLVER_FAILED
  END IF
  !
END SUBROUTINE komega_BICG_set_state
!>
!! Create an object: the counterpart of komega_BICG_init.
!! s must be in the state "none" (never created, or destroyed). On an error
!! nothing is left allocated, and x is not touched.
!! comm0: see komega_BICG_comm_rule. All the processes of the communicator
!! call this routine together and obtain the same info.
!! ndim0 is a 64-bit integer (INT(ndim, C_INT64_T)), as in the C interface;
!! at present it must not exceed HUGE of the default integer.
!!
SUBROUTINE komega_bicg_solver_create(s, ndim0, nl0, nz0, x, z0, itermax0, threshold0, info, comm)
  !
  IMPLICIT NONE
  !
  TYPE(komega_bicg_solver),INTENT(INOUT) :: s
  INTEGER(C_INT64_T),INTENT(IN) :: ndim0
  INTEGER(C_INT),INTENT(IN) :: nl0, nz0, itermax0
  REAL(8),INTENT(IN) :: threshold0
  COMPLEX(8),INTENT(INOUT) :: x(*)
  COMPLEX(8),INTENT(IN) :: z0(*)
  INTEGER,INTENT(OUT) :: info
  INTEGER(C_INT),INTENT(IN),OPTIONAL :: comm
  !
  INTEGER :: comm1, ndim1, info1
  LOGICAL :: lmpi1
  !
  IF(s%state /= KOMEGA_SOLVER_NONE) THEN
     CALL komega_BICG_refuse(info, KOMEGA_SOLVER_ERR_ARG, comm)
     RETURN
  END IF
  CALL komega_BICG_comm_rule(lmpi1, comm1, info, comm)
  IF(info /= 0) RETURN
  !
  ! The local dimension is limited by the 32-bit sizes of BLAS for now
  !
  info1 = 0
  ndim1 = 0
  IF(ndim0 < 0_C_INT64_T .OR. ndim0 > INT(HUGE(ndim1), C_INT64_T)) THEN
     info1 = KOMEGA_SOLVER_ERR_ARG
  ELSE
     ndim1 = INT(ndim0)
  END IF
  !
  CALL komega_BICG_init_core(s, ndim1, nl0, nz0, x, z0, itermax0, threshold0, &
  &                          lmpi1, comm1, .TRUE., .TRUE., info1, (/0d0, DBLE(itermax0)/), info)
  !
END SUBROUTINE komega_bicg_solver_create
!>
!! Create an object from restart data: the counterpart of komega_BICG_restart
!! (same arrays, same status; iter_old >= 1). On an error (info /= 0) nothing is left
!! allocated and status = (-1, info, 0).
!! After a normal return the object exists also when the replay stopped
!! (status(1) < 0): destroy it.
!!
SUBROUTINE komega_bicg_solver_restart(s, ndim0, nl0, nz0, x, z0, itermax0, threshold0, status, &
& iter_old, v2, v12, v4, v14, alpha_save0, beta_save0, z_seed0, r_l_save0, info, comm)
  !
  IMPLICIT NONE
  !
  TYPE(komega_bicg_solver),INTENT(INOUT) :: s
  INTEGER(C_INT64_T),INTENT(IN) :: ndim0
  INTEGER(C_INT),INTENT(IN) :: nl0, nz0, itermax0
  REAL(8),INTENT(IN) :: threshold0
  COMPLEX(8),INTENT(INOUT) :: x(*)
  COMPLEX(8),INTENT(IN) :: z0(*)
  INTEGER,INTENT(OUT) :: status(3)
  INTEGER(C_INT),INTENT(IN) :: iter_old
  COMPLEX(8),INTENT(INOUT) :: v2(*), v12(*), v4(*), v14(*)
  COMPLEX(8),INTENT(IN) :: alpha_save0(*), beta_save0(*), z_seed0, r_l_save0(*)
  INTEGER,INTENT(OUT) :: info
  INTEGER(C_INT),INTENT(IN),OPTIONAL :: comm
  !
  INTEGER :: comm1, ndim1, info1
  LOGICAL :: lmpi1
  !
  status(1:3) = (/-1, KOMEGA_SOLVER_ERR_ARG, 0/)
  IF(s%state /= KOMEGA_SOLVER_NONE) THEN
     CALL komega_BICG_refuse(info, KOMEGA_SOLVER_ERR_ARG, comm)
     status(2) = info
     RETURN
  END IF
  CALL komega_BICG_comm_rule(lmpi1, comm1, info, comm)
  IF(info /= 0) RETURN
  !
  info1 = 0
  ndim1 = 0
  IF(ndim0 < 0_C_INT64_T .OR. ndim0 > INT(HUGE(ndim1), C_INT64_T)) THEN
     info1 = KOMEGA_SOLVER_ERR_ARG
  ELSE
     ndim1 = INT(ndim0)
  END IF
  !
  CALL komega_BICG_restart_core(s, ndim1, nl0, nz0, x, z0, itermax0, threshold0, status, &
  & iter_old, v2, v12, v4, v14, alpha_save0, beta_save0, z_seed0, r_l_save0, &
  & lmpi1, comm1, .TRUE., info1, info)
  IF(info /= 0) THEN
     status(1:3) = (/-1, info, 0/)
     RETURN
  END IF
  !
  CALL komega_BICG_set_state(s, status, KOMEGA_SOLVER_READY)
  !
END SUBROUTINE komega_bicg_solver_restart
!>
!! One iteration: the counterpart of komega_BICG_update (same arguments and
!! status). After a stop (status(1) < 0) every further call returns the
!! status of the stop again and changes nothing. On an object which was not
!! created the status is (-1, -1, 0).
!!
SUBROUTINE komega_bicg_solver_step(s, v12, v2, v14, v4, x, r_l, status)
  !
  IMPLICIT NONE
  !
  TYPE(komega_bicg_solver),INTENT(INOUT) :: s
  COMPLEX(8),INTENT(INOUT) :: v12(*), v2(*), v14(*), v4(*), x(*)
  COMPLEX(8),INTENT(IN) :: r_l(*)
  INTEGER,INTENT(OUT) :: status(3)
  !
  SELECT CASE(s%state)
  CASE(KOMEGA_SOLVER_READY, KOMEGA_SOLVER_RUNNING)
     CALL komega_BICG_update_core(s, v12, v2, v14, v4, x, r_l, status)
     CALL komega_BICG_set_state(s, status, KOMEGA_SOLVER_RUNNING)
  CASE(KOMEGA_SOLVER_STOPPED, KOMEGA_SOLVER_FAILED)
     status(1:3) = s%last_status(1:3)
  CASE DEFAULT
     status(1:3) = (/-1, KOMEGA_SOLVER_ERR_ARG, 0/)
  END SELECT
  !
END SUBROUTINE komega_bicg_solver_step
!>
!! Saved alpha, beta, r_l of the iter iterations done (komega_BICG_getcoef).
!! info = -1, and nothing is written, if the object was not created or was
!! created with itermax = 0. The number of iterations is given by
!! komega_bicg_solver_getstate.
!!
SUBROUTINE komega_bicg_solver_getcoef(s, alpha_save0, beta_save0, z_seed0, r_l_save0, info)
  !
  IMPLICIT NONE
  !
  TYPE(komega_bicg_solver),INTENT(INOUT) :: s
  COMPLEX(8),INTENT(INOUT) :: alpha_save0(*), beta_save0(*), z_seed0, r_l_save0(*)
  INTEGER,INTENT(OUT) :: info
  !
  info = KOMEGA_SOLVER_ERR_ARG
  IF(s%state == KOMEGA_SOLVER_NONE .OR. s%itermax <= 0) RETURN
  info = 0
  CALL komega_BICG_getcoef_core(s, alpha_save0, beta_save0, z_seed0, r_l_save0)
  !
END SUBROUTINE komega_bicg_solver_getcoef
!>
!! Residual and shadow residual of the previous iteration (komega_BICG_getvec)
!!
SUBROUTINE komega_bicg_solver_getvec(s, r_old, r_tilde_old, info)
  !
  IMPLICIT NONE
  !
  TYPE(komega_bicg_solver),INTENT(INOUT) :: s
  COMPLEX(8),INTENT(INOUT) :: r_old(*), r_tilde_old(*)
  INTEGER,INTENT(OUT) :: info
  !
  info = KOMEGA_SOLVER_ERR_ARG
  IF(s%state == KOMEGA_SOLVER_NONE) RETURN
  info = 0
  CALL komega_BICG_getvec_core(s, r_old, r_tilde_old)
  !
END SUBROUTINE komega_bicg_solver_getvec
!>
!! Residual norm of every shift (komega_BICG_getresidual)
!!
SUBROUTINE komega_bicg_solver_getresidual(s, res, info)
  !
  IMPLICIT NONE
  !
  TYPE(komega_bicg_solver),INTENT(INOUT) :: s
  REAL(8),INTENT(INOUT) :: res(*)
  INTEGER,INTENT(OUT) :: info
  !
  info = KOMEGA_SOLVER_ERR_ARG
  IF(s%state == KOMEGA_SOLVER_NONE) RETURN
  info = 0
  CALL komega_BICG_getresidual_core(s, res)
  !
END SUBROUTINE komega_bicg_solver_getresidual
!>
!! Diagnostics of the last iteration of this object (komega_BICG_getdiag).
!! They are kept until the object is created again.
!!
SUBROUTINE komega_bicg_solver_getdiag(s, stage0, iter0, seed0, values0)
  !
  IMPLICIT NONE
  !
  TYPE(komega_bicg_solver),INTENT(IN) :: s
  INTEGER,INTENT(OUT) :: stage0, iter0, seed0
  COMPLEX(8),INTENT(OUT) :: values0(BICG_DIAG_VALUE_COUNT)
  !
  stage0 = s%diag_stage
  iter0 = s%diag_iter
  seed0 = s%diag_seed
  values0(1:BICG_DIAG_VALUE_COUNT) = s%diag_values(1:BICG_DIAG_VALUE_COUNT)
  !
END SUBROUTINE komega_bicg_solver_getdiag
!>
!! State of the object (KOMEGA_SOLVER_NONE, ...), the number of iterations
!! done, and the status of the last restart or iteration.
!!
SUBROUTINE komega_bicg_solver_getstate(s, state0, iter0, status)
  !
  IMPLICIT NONE
  !
  TYPE(komega_bicg_solver),INTENT(IN) :: s
  INTEGER,INTENT(OUT) :: state0, iter0, status(3)
  !
  state0 = s%state
  iter0 = s%iter
  status(1:3) = s%last_status(1:3)
  !
END SUBROUTINE komega_bicg_solver_getstate
!>
!! Agreement on a code of the caller: 0 if code is 0 on all the processes of
!! the communicator of the object, otherwise the largest |code| among them.
!! With it, a failure of the caller on one process (for example in its
!! matrix-vector product) makes all the processes leave their loops
!! together. Without MPI, and for an object which was not created, |code|.
!!
FUNCTION komega_bicg_solver_agree(s, code) RESULT(code_all)
  !
  IMPLICIT NONE
  !
  TYPE(komega_bicg_solver),INTENT(IN) :: s
  INTEGER,INTENT(IN) :: code
  INTEGER :: code_all
  !
  IF(s%state == KOMEGA_SOLVER_NONE) THEN
     code_all = komega_BICG_abs_code(code)
  ELSE
     code_all = komega_BICG_agree_code(code, s%lmpi, s%comm)
  END IF
  !
END FUNCTION komega_bicg_solver_agree
!>
!! Release the object. Valid in every state, also twice; afterwards the
!! same variable can be created again. It makes no MPI call.
!!
SUBROUTINE komega_bicg_solver_destroy(s)
  !
  IMPLICIT NONE
  !
  TYPE(komega_bicg_solver),INTENT(INOUT) :: s
  !
  CALL komega_BICG_free(s)
  !
END SUBROUTINE komega_bicg_solver_destroy
!
! ---------------------------------------------------------------------
! Whole solve with the products given by the caller (experimental).
! ---------------------------------------------------------------------
!>
!! Projected solutions x(1:nl,1:nz) of (z_k - H) x_k = rhs for all the
!! shifts: the loop of komega_bicg_solver_step on an object of its own, so
!! that it can be called while other solves are in progress (also from
!! inside matvec).
!!
!! matvec, matvec_adj : hv = H v and hv = H^dagger v (komega_matvec_cb)
!! project  : r_l = projection of v (komega_project_cb). Absent: the first nl
!!            components, which is allowed only without a communicator.
!! ctx      : given to the three routines as it is (absent: C_NULL_PTR)
!! itermax  : largest number of iterations (>= 1)
!! status   : as komega_BICG_update: (iterations, negative at a stop; code;
!!            seed). Code 0 to 5 of the solver, KOMEGA_SOLVER_CALLBACK_FAILED
!!            (8), or with status(1) = -1 and no iteration done
!!            KOMEGA_SOLVER_ERR_ARG (-1), KOMEGA_SOLVER_ERR_MEMORY (-2).
!! res      : residual norm of every shift (komega_BICG_getresidual)
!! cb_code  : the largest absolute value returned by the routines of the
!!            caller over the processes (0 unless the code is 8)
!! comm     : communicator (see komega_bicg_solver_create)
!!
!! The three routines are called on every process in every iteration, also
!! when one of them failed on this process: what they return is reduced over
!! the communicator once per iteration, and all the processes stop together.
!! x is then the result of the last completed iteration. Nothing is left
!! allocated at the return, whatever the code.
!!
SUBROUTINE komega_BICG_green_core(ndim0, nl0, nz0, z0, rhs, x, itermax0, threshold0, &
&                                 matvec, matvec_adj, status, lproject, project, ctx, &
&                                 lres, res, cb_code, comm0)
  !
  IMPLICIT NONE
  !
  INTEGER(C_INT64_T),INTENT(IN) :: ndim0
  INTEGER(C_INT),INTENT(IN) :: nl0, nz0, itermax0
  COMPLEX(8),INTENT(IN) :: z0(*), rhs(*)
  COMPLEX(8),INTENT(INOUT) :: x(*)
  REAL(8),INTENT(IN) :: threshold0
  PROCEDURE(komega_matvec_cb) :: matvec, matvec_adj
  INTEGER,INTENT(OUT) :: status(3)
  LOGICAL,INTENT(IN) :: lproject, lres
  PROCEDURE(komega_project_cb) :: project
  TYPE(C_PTR),INTENT(IN) :: ctx
  REAL(8),INTENT(INOUT) :: res(*)
  INTEGER,INTENT(OUT) :: cb_code
  INTEGER(C_INT),INTENT(IN),OPTIONAL :: comm0
  !
  TYPE(komega_bicg_solver) :: s
  COMPLEX(8),ALLOCATABLE :: v2(:), v12(:), v4(:), v14(:), r_l(:)
  INTEGER :: info, ierr, ierr_cb, comm1, ndim1, niter
  LOGICAL :: lmpi1
  !
  cb_code = 0
  status(1:3) = (/-1, KOMEGA_SOLVER_ERR_ARG, 0/)
  !
  ! Without a usable communicator nothing can be agreed on
  !
  CALL komega_BICG_comm_rule(lmpi1, comm1, info, comm0)
  IF(info /= 0) RETURN
  !
  ! All the other checks and the allocations are collected in info, and the
  ! processes agree on it before the solve: no process returns alone, also
  ! when an argument is wrong on that process only.
  !
  IF(nl0 < 0 .OR. nz0 < 1 .OR. itermax0 < 1) info = KOMEGA_SOLVER_ERR_ARG
  IF(lmpi1 .AND. .NOT. lproject) info = KOMEGA_SOLVER_ERR_ARG
  ndim1 = 0
  IF(ndim0 < 0_C_INT64_T .OR. ndim0 > INT(HUGE(ndim1), C_INT64_T)) THEN
     info = KOMEGA_SOLVER_ERR_ARG
  ELSE
     ndim1 = INT(ndim0)
     IF(.NOT. lproject .AND. nl0 > ndim1) info = KOMEGA_SOLVER_ERR_ARG
  END IF
  IF(info == 0) THEN
     ALLOCATE(v2(ndim1), v12(ndim1), v4(ndim1), v14(ndim1), r_l(nl0), STAT = ierr)
     IF(ierr /= 0) info = KOMEGA_SOLVER_ERR_MEMORY
  END IF
  !
  ! (komega_bicg_solver_create reduces the code which it is given with its
  ! own, so that this is the only reduction before the solve)
  !
  CALL komega_BICG_init_core(s, ndim1, nl0, nz0, x, z0, itermax0, threshold0, &
  &                          lmpi1, comm1, .TRUE., .TRUE., info, (/0d0, DBLE(itermax0)/), ierr)
  IF(ierr /= 0) THEN
     status(2) = ierr
     RETURN
  END IF
  !
  ! Shadow residual = rhs, so that rho = <rhs|rhs> is not zero
  !
  v2(1:ndim1) = rhs(1:ndim1)
  v4(1:ndim1) = rhs(1:ndim1)
  status(1:3) = 0
  niter = 0
  !
  DO
     !
     ierr_cb = 0
     IF(lproject) THEN
        ierr = project(ctx, ndim0, nl0, v2, r_l)
        ierr_cb = MAX(ierr_cb, komega_BICG_abs_code(ierr))
     ELSE
        r_l(1:nl0) = v2(1:nl0)
     END IF
     ierr = matvec(ctx, ndim0, v2, v12)
     ierr_cb = MAX(ierr_cb, komega_BICG_abs_code(ierr))
     ierr = matvec_adj(ctx, ndim0, v4, v14)
     ierr_cb = MAX(ierr_cb, komega_BICG_abs_code(ierr))
     !
     ierr_cb = komega_BICG_agree_code(ierr_cb, lmpi1, comm1)
     IF(ierr_cb /= 0) THEN
        cb_code = ierr_cb
        status(1) = - niter
        IF(niter == 0) status(1) = -1
        status(2) = KOMEGA_SOLVER_CALLBACK_FAILED
        status(3) = s%iz_seed
        EXIT
     END IF
     !
     CALL komega_BICG_update_core(s, v12, v2, v14, v4, x, r_l, status)
     niter = ABS(status(1))
     IF(status(1) < 0) EXIT
     !
  END DO
  !
  IF(lres) CALL komega_BICG_getresidual_core(s, res)
  !
  CALL komega_BICG_free(s)
  !
END SUBROUTINE komega_BICG_green_core
!>
!! komega_BICG_green_core with optional arguments (Fortran interface)
!!
SUBROUTINE komega_bicg_green(ndim0, nl0, nz0, z0, rhs, x, itermax0, threshold0, &
&                               matvec, matvec_adj, status, project, ctx, res, cb_code, comm)
  !
  IMPLICIT NONE
  !
  INTEGER(C_INT64_T),INTENT(IN) :: ndim0
  INTEGER(C_INT),INTENT(IN) :: nl0, nz0, itermax0
  COMPLEX(8),INTENT(IN) :: z0(*), rhs(*)
  COMPLEX(8),INTENT(INOUT) :: x(*)
  REAL(8),INTENT(IN) :: threshold0
  PROCEDURE(komega_matvec_cb) :: matvec, matvec_adj
  INTEGER,INTENT(OUT) :: status(3)
  PROCEDURE(komega_project_cb),OPTIONAL :: project
  TYPE(C_PTR),INTENT(IN),OPTIONAL :: ctx
  REAL(8),INTENT(INOUT),OPTIONAL :: res(*)
  INTEGER,INTENT(OUT),OPTIONAL :: cb_code
  INTEGER(C_INT),INTENT(IN),OPTIONAL :: comm
  !
  TYPE(C_PTR) :: ctx1
  REAL(8) :: res_dummy(1)
  INTEGER :: cb_code1
  !
  ctx1 = C_NULL_PTR
  IF(PRESENT(ctx)) ctx1 = ctx
  !
  ! (an absent project or comm is passed on as absent; matvec stands in
  ! for the projection, which is not called then)
  !
  IF(PRESENT(project)) THEN
     IF(PRESENT(res)) THEN
        CALL komega_BICG_green_core(ndim0, nl0, nz0, z0, rhs, x, itermax0, threshold0, &
        &  matvec, matvec_adj, status, .TRUE., project, ctx1, .TRUE., res, cb_code1, comm)
     ELSE
        CALL komega_BICG_green_core(ndim0, nl0, nz0, z0, rhs, x, itermax0, threshold0, &
        &  matvec, matvec_adj, status, .TRUE., project, ctx1, .FALSE., res_dummy, cb_code1, comm)
     END IF
  ELSE
     IF(PRESENT(res)) THEN
        CALL komega_BICG_green_core(ndim0, nl0, nz0, z0, rhs, x, itermax0, threshold0, &
        &  matvec, matvec_adj, status, .FALSE., komega_BICG_noproject, ctx1, .TRUE., res, &
        &  cb_code1, comm)
     ELSE
        CALL komega_BICG_green_core(ndim0, nl0, nz0, z0, rhs, x, itermax0, threshold0, &
        &  matvec, matvec_adj, status, .FALSE., komega_BICG_noproject, ctx1, .FALSE., res_dummy, &
        &  cb_code1, comm)
     END IF
  END IF
  IF(PRESENT(cb_code)) cb_code = cb_code1
  !
END SUBROUTINE komega_bicg_green
!>
!! Stands in for an absent projection (never called)
!!
FUNCTION komega_BICG_noproject(ctx, ndim, nl, v, r_l) RESULT(ierr) BIND(C, NAME = "")
  !
  IMPLICIT NONE
  !
  TYPE(C_PTR),VALUE :: ctx
  INTEGER(C_INT64_T),VALUE :: ndim
  INTEGER(C_INT),VALUE :: nl
  COMPLEX(C_DOUBLE_COMPLEX),INTENT(IN) :: v(*)
  COMPLEX(C_DOUBLE_COMPLEX),INTENT(INOUT) :: r_l(*)
  INTEGER(C_INT) :: ierr
  !
  ierr = 1
  !
END FUNCTION komega_BICG_noproject
!>
!! C interface of komega_bicg_green: returns status[1]. project, ctx, res,
!! cb_code, status and comm may be NULL.
!!
FUNCTION komega_BICG_c_green(ndim0, nl0, nz0, z0, rhs, x, itermax0, threshold0, &
&                            matvec, matvec_adj, project, ctx, res, status, cb_code, comm0) &
& RESULT(code) BIND(C, NAME = "komega_bicg_green")
  !
  IMPLICIT NONE
  !
  INTEGER(C_INT64_T),VALUE :: ndim0
  INTEGER(C_INT),VALUE :: nl0, nz0, itermax0
  COMPLEX(C_DOUBLE_COMPLEX),INTENT(IN) :: z0(*), rhs(*)
  COMPLEX(C_DOUBLE_COMPLEX),INTENT(INOUT) :: x(*)
  REAL(C_DOUBLE),VALUE :: threshold0
  TYPE(C_FUNPTR),VALUE :: matvec, matvec_adj, project
  TYPE(C_PTR),VALUE :: ctx
  REAL(C_DOUBLE),INTENT(INOUT),OPTIONAL :: res(*)
  INTEGER(C_INT),INTENT(INOUT),OPTIONAL :: status(3)
  INTEGER(C_INT),INTENT(INOUT),OPTIONAL :: cb_code
  INTEGER(C_INT),INTENT(IN),OPTIONAL :: comm0
  INTEGER(C_INT) :: code
  !
  PROCEDURE(komega_matvec_cb),POINTER :: f_matvec, f_matvec_adj
  PROCEDURE(komega_project_cb),POINTER :: f_project
  INTEGER :: status1(3), cb_code1
  !
  code = KOMEGA_SOLVER_ERR_ARG
  IF(PRESENT(status)) status(1:3) = (/-1, KOMEGA_SOLVER_ERR_ARG, 0/)
  IF(PRESENT(cb_code)) cb_code = 0
  IF(.NOT. C_ASSOCIATED(matvec) .OR. .NOT. C_ASSOCIATED(matvec_adj)) THEN
     CALL komega_BICG_refuse(status1(2), KOMEGA_SOLVER_ERR_ARG, comm0)
     code = status1(2)
     IF(PRESENT(status)) status(2) = status1(2)
     RETURN
  END IF
  !
  CALL C_F_PROCPOINTER(matvec, f_matvec)
  CALL C_F_PROCPOINTER(matvec_adj, f_matvec_adj)
  IF(C_ASSOCIATED(project)) THEN
     CALL C_F_PROCPOINTER(project, f_project)
     CALL komega_bicg_green(ndim0, nl0, nz0, z0, rhs, x, itermax0, threshold0, &
     &  f_matvec, f_matvec_adj, status1, project = f_project, ctx = ctx, res = res, &
     &  cb_code = cb_code1, comm = comm0)
  ELSE
     CALL komega_bicg_green(ndim0, nl0, nz0, z0, rhs, x, itermax0, threshold0, &
     &  f_matvec, f_matvec_adj, status1, ctx = ctx, res = res, &
     &  cb_code = cb_code1, comm = comm0)
  END IF
  code = status1(2)
  IF(PRESENT(status)) status(1:3) = status1(1:3)
  IF(PRESENT(cb_code)) cb_code = cb_code1
  !
END FUNCTION komega_BICG_c_green
!
! ---------------------------------------------------------------------
! C interface of the solver objects: an opaque handle (the address of an
! object allocated here), scalars by value. See komega.h.
! ---------------------------------------------------------------------
!
FUNCTION komega_BICG_c_create(handle, ndim0, nl0, nz0, x, z0, itermax0, threshold0, comm0) &
& RESULT(info) BIND(C, NAME = "komega_bicg_solver_create")
  !
  IMPLICIT NONE
  !
  TYPE(C_PTR),INTENT(INOUT) :: handle
  INTEGER(C_INT64_T),VALUE :: ndim0
  INTEGER(C_INT),VALUE :: nl0, nz0, itermax0
  REAL(C_DOUBLE),VALUE :: threshold0
  COMPLEX(C_DOUBLE_COMPLEX),INTENT(INOUT) :: x(*)
  COMPLEX(C_DOUBLE_COMPLEX),INTENT(IN) :: z0(*)
  INTEGER(C_INT),INTENT(IN),OPTIONAL :: comm0
  INTEGER(C_INT) :: info
  !
  TYPE(komega_bicg_solver),POINTER :: s
  INTEGER :: ierr, comm1, info1
  LOGICAL :: lmpi1
  !
  IF(C_ASSOCIATED(handle)) THEN
     CALL komega_BICG_refuse(info1, KOMEGA_SOLVER_ERR_ARG, comm0)
     info = info1
     RETURN
  END IF
  !
  ALLOCATE(s, STAT = ierr)
  IF(ierr /= 0) THEN
     !
     ! The other processes are in the agreement of komega_BICG_init_core
     !
     CALL komega_BICG_refuse(info1, KOMEGA_SOLVER_ERR_MEMORY, comm0)
     info = info1
     RETURN
  END IF
  !
  CALL komega_bicg_solver_create(s, ndim0, nl0, nz0, x, z0, itermax0, threshold0, info1, comm0)
  info = info1
  IF(info1 /= 0) THEN
     DEALLOCATE(s)
  ELSE
     handle = C_LOC(s)
  END IF
  !
END FUNCTION komega_BICG_c_create
!
FUNCTION komega_BICG_c_restart(handle, ndim0, nl0, nz0, x, z0, itermax0, threshold0, status, &
& iter_old, v2, v12, v4, v14, alpha_save0, beta_save0, z_seed0, r_l_save0, comm0) &
& RESULT(info) BIND(C, NAME = "komega_bicg_solver_restart")
  !
  IMPLICIT NONE
  !
  TYPE(C_PTR),INTENT(INOUT) :: handle
  INTEGER(C_INT64_T),VALUE :: ndim0
  INTEGER(C_INT),VALUE :: nl0, nz0, itermax0, iter_old
  REAL(C_DOUBLE),VALUE :: threshold0
  COMPLEX(C_DOUBLE_COMPLEX),INTENT(INOUT) :: x(*)
  COMPLEX(C_DOUBLE_COMPLEX),INTENT(IN) :: z0(*)
  INTEGER(C_INT),INTENT(OUT) :: status(3)
  COMPLEX(C_DOUBLE_COMPLEX),INTENT(INOUT) :: v2(*), v12(*), v4(*), v14(*)
  COMPLEX(C_DOUBLE_COMPLEX),INTENT(IN) :: alpha_save0(*), beta_save0(*), r_l_save0(*)
  COMPLEX(C_DOUBLE_COMPLEX),INTENT(IN) :: z_seed0
  INTEGER(C_INT),INTENT(IN),OPTIONAL :: comm0
  INTEGER(C_INT) :: info
  !
  TYPE(komega_bicg_solver),POINTER :: s
  INTEGER :: ierr, comm1, info1, status1(3)
  LOGICAL :: lmpi1
  !
  status(1:3) = (/-1, KOMEGA_SOLVER_ERR_ARG, 0/)
  IF(C_ASSOCIATED(handle)) THEN
     CALL komega_BICG_refuse(info1, KOMEGA_SOLVER_ERR_ARG, comm0)
     info = info1
     status(2) = info1
     RETURN
  END IF
  !
  ALLOCATE(s, STAT = ierr)
  IF(ierr /= 0) THEN
     CALL komega_BICG_refuse(info1, KOMEGA_SOLVER_ERR_MEMORY, comm0)
     info = info1
     status(2) = info1
     RETURN
  END IF
  !
  CALL komega_bicg_solver_restart(s, ndim0, nl0, nz0, x, z0, itermax0, threshold0, status1, &
  & iter_old, v2, v12, v4, v14, alpha_save0, beta_save0, z_seed0, r_l_save0, info1, comm0)
  info = info1
  status(1:3) = status1(1:3)
  IF(info1 /= 0) THEN
     DEALLOCATE(s)
  ELSE
     handle = C_LOC(s)
  END IF
  !
END FUNCTION komega_BICG_c_restart
!
SUBROUTINE komega_BICG_c_step(handle, v12, v2, v14, v4, x, r_l, status) &
& BIND(C, NAME = "komega_bicg_solver_step")
  !
  IMPLICIT NONE
  !
  TYPE(C_PTR),VALUE :: handle
  COMPLEX(C_DOUBLE_COMPLEX),INTENT(INOUT) :: v12(*), v2(*), v14(*), v4(*), x(*)
  COMPLEX(C_DOUBLE_COMPLEX),INTENT(IN) :: r_l(*)
  INTEGER(C_INT),INTENT(OUT) :: status(3)
  !
  TYPE(komega_bicg_solver),POINTER :: s
  INTEGER :: status1(3)
  !
  IF(.NOT. C_ASSOCIATED(handle)) THEN
     status(1:3) = (/-1, KOMEGA_SOLVER_ERR_ARG, 0/)
     RETURN
  END IF
  CALL C_F_POINTER(handle, s)
  CALL komega_bicg_solver_step(s, v12, v2, v14, v4, x, r_l, status1)
  status(1:3) = status1(1:3)
  !
END SUBROUTINE komega_BICG_c_step
!
FUNCTION komega_BICG_c_getcoef(handle, alpha_save0, beta_save0, z_seed0, r_l_save0) &
& RESULT(info) BIND(C, NAME = "komega_bicg_solver_getcoef")
  !
  IMPLICIT NONE
  !
  TYPE(C_PTR),VALUE :: handle
  COMPLEX(C_DOUBLE_COMPLEX),INTENT(INOUT) :: alpha_save0(*), beta_save0(*), z_seed0, r_l_save0(*)
  INTEGER(C_INT) :: info
  !
  TYPE(komega_bicg_solver),POINTER :: s
  INTEGER :: info1
  !
  info = KOMEGA_SOLVER_ERR_ARG
  IF(.NOT. C_ASSOCIATED(handle)) RETURN
  CALL C_F_POINTER(handle, s)
  CALL komega_bicg_solver_getcoef(s, alpha_save0, beta_save0, z_seed0, r_l_save0, info1)
  info = info1
  !
END FUNCTION komega_BICG_c_getcoef
!
FUNCTION komega_BICG_c_getvec(handle, r_old, r_tilde_old) &
& RESULT(info) BIND(C, NAME = "komega_bicg_solver_getvec")
  !
  IMPLICIT NONE
  !
  TYPE(C_PTR),VALUE :: handle
  COMPLEX(C_DOUBLE_COMPLEX),INTENT(INOUT) :: r_old(*), r_tilde_old(*)
  INTEGER(C_INT) :: info
  !
  TYPE(komega_bicg_solver),POINTER :: s
  INTEGER :: info1
  !
  info = KOMEGA_SOLVER_ERR_ARG
  IF(.NOT. C_ASSOCIATED(handle)) RETURN
  CALL C_F_POINTER(handle, s)
  CALL komega_bicg_solver_getvec(s, r_old, r_tilde_old, info1)
  info = info1
  !
END FUNCTION komega_BICG_c_getvec
!
FUNCTION komega_BICG_c_getresidual(handle, res) &
& RESULT(info) BIND(C, NAME = "komega_bicg_solver_getresidual")
  !
  IMPLICIT NONE
  !
  TYPE(C_PTR),VALUE :: handle
  REAL(C_DOUBLE),INTENT(INOUT) :: res(*)
  INTEGER(C_INT) :: info
  !
  TYPE(komega_bicg_solver),POINTER :: s
  INTEGER :: info1
  !
  info = KOMEGA_SOLVER_ERR_ARG
  IF(.NOT. C_ASSOCIATED(handle)) RETURN
  CALL C_F_POINTER(handle, s)
  CALL komega_bicg_solver_getresidual(s, res, info1)
  info = info1
  !
END FUNCTION komega_BICG_c_getresidual
!
FUNCTION komega_BICG_c_getdiag(handle, stage0, iter0, seed0, values0) &
& RESULT(info) BIND(C, NAME = "komega_bicg_solver_getdiag")
  !
  IMPLICIT NONE
  !
  TYPE(C_PTR),VALUE :: handle
  INTEGER(C_INT),INTENT(INOUT) :: stage0, iter0, seed0
  COMPLEX(C_DOUBLE_COMPLEX),INTENT(INOUT) :: values0(BICG_DIAG_VALUE_COUNT)
  INTEGER(C_INT) :: info
  !
  TYPE(komega_bicg_solver),POINTER :: s
  INTEGER :: stage1, iter1, seed1
  !
  info = KOMEGA_SOLVER_ERR_ARG
  IF(.NOT. C_ASSOCIATED(handle)) RETURN
  CALL C_F_POINTER(handle, s)
  CALL komega_bicg_solver_getdiag(s, stage1, iter1, seed1, values0)
  stage0 = stage1
  iter0 = iter1
  seed0 = seed1
  info = 0
  !
END FUNCTION komega_BICG_c_getdiag
!
FUNCTION komega_BICG_c_getstate(handle, iter0, status) &
& RESULT(state0) BIND(C, NAME = "komega_bicg_solver_getstate")
  !
  IMPLICIT NONE
  !
  TYPE(C_PTR),VALUE :: handle
  INTEGER(C_INT),INTENT(OUT) :: iter0, status(3)
  INTEGER(C_INT) :: state0
  !
  TYPE(komega_bicg_solver),POINTER :: s
  INTEGER :: state1, iter1, status1(3)
  !
  state0 = KOMEGA_SOLVER_NONE
  iter0 = 0
  status(1:3) = 0
  IF(.NOT. C_ASSOCIATED(handle)) RETURN
  CALL C_F_POINTER(handle, s)
  CALL komega_bicg_solver_getstate(s, state1, iter1, status1)
  state0 = state1
  iter0 = iter1
  status(1:3) = status1(1:3)
  !
END FUNCTION komega_BICG_c_getstate
!
FUNCTION komega_BICG_c_agree(handle, code) &
& RESULT(code_all) BIND(C, NAME = "komega_bicg_solver_agree")
  !
  IMPLICIT NONE
  !
  TYPE(C_PTR),VALUE :: handle
  INTEGER(C_INT),VALUE :: code
  INTEGER(C_INT) :: code_all
  !
  TYPE(komega_bicg_solver),POINTER :: s
  !
  code_all = komega_BICG_abs_code(INT(code))
  IF(.NOT. C_ASSOCIATED(handle)) RETURN
  CALL C_F_POINTER(handle, s)
  code_all = komega_bicg_solver_agree(s, INT(code))
  !
END FUNCTION komega_BICG_c_agree
!
SUBROUTINE komega_BICG_c_destroy(handle) BIND(C, NAME = "komega_bicg_solver_destroy")
  !
  IMPLICIT NONE
  !
  TYPE(C_PTR),INTENT(INOUT) :: handle
  !
  TYPE(komega_bicg_solver),POINTER :: s
  !
  IF(.NOT. C_ASSOCIATED(handle)) RETURN
  CALL C_F_POINTER(handle, s)
  CALL komega_BICG_free(s)
  DEALLOCATE(s)
  handle = C_NULL_PTR
  !
END SUBROUTINE komega_BICG_c_destroy
!
END MODULE komega_bicg
