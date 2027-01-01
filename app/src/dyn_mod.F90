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
! Modules for the calculation of the spectrum
!
MODULE dyn_mod
  !
  IMPLICIT NONE
  !
CONTAINS
!
! Main routine for the spectrum
!
SUBROUTINE dyn()
  !
  USE shiftk_vals, ONLY : ierr_shiftk
  !
  IMPLICIT NONE
  !
  INTEGER :: status(3)
  !
  CALL dyn_solve(status)
  IF(ierr_shiftk /= 0) THEN
     CALL dyn_free()
     RETURN
  END IF
  CALL dyn_output()
  !
END SUBROUTINE dyn
!
!> Solve the shifted equations at the frequencies z(1:nomega) of shiftk_vals.
!! The projected solution is left in x_l; dyn_output or dyn_free releases it.
!
SUBROUTINE dyn_solve(status)
  !
  USE shiftk_vals, ONLY : ios_msg
  USE shiftk_io, ONLY : input_restart_parameter, input_restart_vector, &
  &                     output_restart_parameter, output_restart_vector, make_output_dir, &
  &                     input_restart_rhs, output_restart_rhs, open_output, put_line, close_output
  USE shiftk_vals, ONLY : alpha, beta, calctype, ndim, nomega, maxloops, iter_old, lBiCG, nl, myrank, &
  &                       outrestart, v12, v2, v14, v4, rhs, r_l, r_l_save, stdout, threshold, x_l, z, z_seed, &
  &                       ierr_shiftk, lfiles, lrhsgen, shiftk_fail, shiftk_alloc_fail
#if defined(__MPI)
  USE shiftk_vals, ONLY : lmpi
#endif
  !
  USE komega_cocg, ONLY : komega_COCG_init, komega_COCG_restart, komega_COCG_update, komega_COCG_getcoef, &
  &                       komega_COCG_getresidual, komega_COCG_getvec, komega_COCG_finalize
  USE komega_bicg, ONLY : komega_BiCG_init, komega_BiCG_restart, komega_BiCG_update, komega_BiCG_getcoef, &
  &                       komega_BiCG_getresidual, komega_BiCG_getvec, komega_BiCG_finalize
  USE lobpcg_mod, ONLY : zdotcMPI
#if defined(__MPI)
  USE mpi, ONLY : MPI_COMM_WORLD
#endif
  !
  USE ham_prod_mod, ONLY : ham_prod
  !
  IMPLICIT NONE
  !
  INTEGER,INTENT(OUT) :: status(3) !< [out] Status of the last update of Komega
  !
  INTEGER :: &
  & iter, & ! Counter for Iteration
  & itermax_k, & ! itermax of Komega: 0 does not keep the restart variables
  & iter0, & ! Iterations of the saved run which is continued ("restart")
  & nloop, & ! Iterations left in this run
  & ndone, & ! Iterations done in this run
  & fres = 30, &
  & iomega, &
  & ierr, &
  & ios_res ! IOSTAT of residual.dat
  !
  INTEGER(8) :: nbytes ! Bytes written to residual.dat
  CHARACTER(256) :: line
  LOGICAL :: lres ! residual.dat is opened
  !
  REAL(8),ALLOCATABLE :: res2norm(:) ! (nomega)
  COMPLEX(8),ALLOCATABLE :: probe(:)
  !
#if defined(NO_PROJ)
  INTEGER :: jter
  COMPLEX(8),allocatable :: test_r(:,:,:) 
#endif
  !
  status(1:3) = 0
  ios_res = 0
  lres = .FALSE.
  iter0 = 0
  nloop = 0
  ndone = 0
  !
  IF(TRIM(calctype) /= "recalc" .AND. TRIM(calctype) /= "restart" &
  &  .AND. TRIM(calctype) /= "normal") THEN
     !
     WRITE(stdout,*,IOSTAT=ios_msg) "ERROR ! calctype = ", TRIM(calctype)
     CALL shiftk_fail(5)
     RETURN
     !
  END IF
  !
  nl = 1
#if defined(NO_PROJ)
  nl = ndim
#endif
  !lBiCG = .TRUE.
  !
  IF(outrestart .EQV. .TRUE.) CALL make_output_dir()
  !
  ALLOCATE(v12(ndim), v2(ndim), r_l(nl), x_l(nl,nomega), res2norm(nomega), STAT = ierr)
  IF(ierr == 0 .AND. lBiCG) ALLOCATE(v14(ndim), v4(ndim), STAT = ierr)
  IF(ierr /= 0) THEN
     CALL shiftk_alloc_fail("the vectors of the iteration")
     CALL dyn_free()
     RETURN
  END IF
#if defined(DEBUG)
  ALLOCATE(test_r(ndim,maxloops,2))
#endif
  !
  ! Restart or frm scratch
  !
  IF(TRIM(calctype) == "recalc" .OR. TRIM(calctype) == "restart") THEN
     !
     ! For restarting with the previous result
     !
     CALL input_restart_parameter()
     IF(ierr_shiftk /= 0) THEN
        CALL dyn_free()
        RETURN
     END IF
     IF(TRIM(calctype) == "restart") CALL input_restart_vector()
     !
     ! A generated right hand side vector is not reproducible:
     ! the iteration continues with that of the saved run.
     !
     IF(TRIM(calctype) == "restart" .AND. lrhsgen .AND. ierr_shiftk == 0) &
     &  CALL input_restart_rhs()
     IF(ierr_shiftk /= 0) THEN
        DEALLOCATE(alpha, beta, r_l_save)
        CALL dyn_free()
        RETURN
     END IF
     !
     ! maxloops counts the iterations of all the runs together. Komega
     ! keeps the saved iterations even if this limit is below them.
     !
     iter0 = iter_old
     itermax_k = 0
     IF(outrestart .EQV. .TRUE.) itermax_k = MAX(maxloops, iter_old)
     CALL probe_komega()
     IF(ierr_shiftk /= 0) THEN
        DEALLOCATE(alpha, beta, r_l_save)
        CALL dyn_free()
        RETURN
     END IF
     !
     WRITE(stdout,*,IOSTAT=ios_msg)
     WRITE(stdout,*,IOSTAT=ios_msg) "##########  CG Restart  ##########"
     WRITE(stdout,*,IOSTAT=ios_msg)
     !
     IF(lBiCG) THEN
#if defined(__MPI)
        IF(lmpi) THEN
           CALL komega_BiCG_restart(ndim, nl, nomega, x_l, z, itermax_k, threshold, status, &
           &                 iter_old, v2, v12, v4, v14, alpha, beta, z_seed, r_l_save, MPI_COMM_WORLD)
        ELSE
#endif
           CALL komega_BiCG_restart(ndim, nl, nomega, x_l, z, itermax_k, threshold, status, &
           &                 iter_old, v2, v12, v4, v14, alpha, beta, z_seed, r_l_save)
#if defined(__MPI)
        END IF
#endif
     ELSE
#if defined(__MPI)
        IF(lmpi) THEN
           CALL komega_COCG_restart(ndim, nl, nomega, x_l, z, itermax_k, threshold, status, &
           &                 iter_old, v2, v12,          alpha, beta, z_seed, r_l_save, MPI_COMM_WORLD)
        ELSE
#endif
           CALL komega_COCG_restart(ndim, nl, nomega, x_l, z, itermax_k, threshold, status, &
           &                 iter_old, v2, v12,          alpha, beta, z_seed, r_l_save)
#if defined(__MPI)
        END IF
#endif
     END IF
     DEALLOCATE(alpha, beta, r_l_save)
     !
     IF(TRIM(calctype) == "recalc") GOTO 10
     !
  ELSE IF(TRIM(calctype) == "normal") THEN
     !
     ! Compute from scratch
     !
     WRITE(stdout,*,IOSTAT=ios_msg)
     WRITE(stdout,*,IOSTAT=ios_msg) "##########  CG Initialization  ##########"
     WRITE(stdout,*,IOSTAT=ios_msg)
     !
     v2(1:ndim) = rhs(1:ndim)
     IF(lBiCG) v4(1:ndim) = rhs(1:ndim)
     !
     itermax_k = 0
     IF(outrestart .EQV. .TRUE.) itermax_k = maxloops
     CALL probe_komega()
     IF(ierr_shiftk /= 0) THEN
        CALL dyn_free()
        RETURN
     END IF
     !
     IF(lBiCG) THEN
#if defined(__MPI)
        IF(lmpi) THEN
           CALL komega_BiCG_init(ndim, nl, nomega, x_l, z, itermax_k, threshold, MPI_COMM_WORLD)
        ELSE
#endif
           CALL komega_BiCG_init(ndim, nl, nomega, x_l, z, itermax_k, threshold)
#if defined(__MPI)
        END IF
#endif
     ELSE
#if defined(__MPI)
        IF(lmpi) THEN
           CALL komega_COCG_init(ndim, nl, nomega, x_l, z, itermax_k, threshold, MPI_COMM_WORLD)
        ELSE
#endif
           CALL komega_COCG_init(ndim, nl, nomega, x_l, z, itermax_k, threshold)
#if defined(__MPI)
        END IF
#endif
     END IF
     !
  END IF
  !
  ! Iterations left. None if Komega has stopped at the restart: the saved
  ! run had converged or reached the limit already, or its data are broken
  ! (status(1) < 0). Without the restart variables (itermax_k = 0) Komega
  ! does not know the limit: it is kept here.
  !
  nloop = MAX(maxloops - iter0, 0)
  IF(status(1) < 0) nloop = 0
  IF(nloop == 0) GOTO 5
  !
  ! COCG/BiCG Loop
  !
  WRITE(stdout,*,IOSTAT=ios_msg)
  WRITE(stdout,*,IOSTAT=ios_msg) "#####  BiCG Iteration  #####"
  WRITE(stdout,*,IOSTAT=ios_msg)
  !
  ! An error of residual.dat ends the calculation with the code 8,
  ! after the iteration has been left in order (below).
  !
  ios_res = 0
  lres = (myrank == 0 .AND. lfiles)
  IF(lres) CALL open_output(fres, "residual.dat", nbytes, ios_res)
  IF(ios_res /= 0) THEN
     WRITE(*,*,IOSTAT=ios_msg) "ERROR ! Cannot open residual.dat"
     lres = .FALSE.
     GOTO 20
  END IF
  !
  WRITE(stdout,'(a)',IOSTAT=ios_msg) "    iter status1 status2 status3      Residual       Proj. Res."
  !
  DO iter = 1, nloop
     !
     ! Projection of Residual vector into the space
     ! spaned by left vectors
     !
     ndone = iter
     r_l(1) = zdotcMPI(ndim, rhs, v2)
     !
#if defined(DEBUG)
     test_r(1:ndim,iter,1) = v2(1:ndim)
     IF(lBiCG) THEN
        test_r(1:ndim,iter,2) = v4(1:ndim)
     ELSE
        test_r(1:ndim,iter,2) = v2(1:ndim)
     END IF
#endif
     !
#if defined(NO_PROJ)
     r_l(1:ndim) = v2(1:ndim)
#endif
     !
     ! Matrix-vector product
     !
     CALL ham_prod(v2, v12)
     IF(lBiCG) CALL ham_prod(v4, v14)
     !
     ! Update result x with COCG
     !
     IF(lBiCG) THEN
        CALL komega_BiCG_update(v12, v2, v14, v4, x_l, r_l, status)
     ELSE
        CALL komega_COCG_update(v12, v2,          x_l, r_l, status)
     END IF
     !
     IF(lBiCG) THEN
        CALL komega_BiCG_getresidual(res2norm)
     ELSE
        CALL komega_COCG_getresidual(res2norm)
     END IF
     !
     IF(lres) THEN
        DO iomega = 1, nomega
           WRITE(line, '(2i8,5e25.15)', IOSTAT = ios_res) &
           &  iter, iomega, z(iomega), x_l(1,iomega), res2norm(iomega)
           CALL put_line(fres, line, nbytes, ios_res)
           IF(ios_res /= 0) EXIT
        END DO
        line = ""
        CALL put_line(fres, line, nbytes, ios_res)
     END IF
     !
     WRITE(stdout,'(i8,3i8,2e15.5)',IOSTAT=ios_msg) iter, status, DBLE(v12(1)), ABS(r_l(1))
     IF(status(1) < 0 .OR. ios_res /= 0) EXIT
     !
  END DO
  !
  IF(lres) THEN
     CALL close_output(fres, "residual.dat", nbytes, line, ios_res)
     lres = .FALSE.
     ios_res = 0
     IF(ierr_shiftk /= 0) GOTO 20
  END IF
  !
5 CONTINUE
  !
  ! The limit was reached while Komega asks for the next iteration
  ! (status(1) >= 0: it stops at the limit by itself only when it keeps
  ! the restart variables): not converged, as with the restart variables.
  !
  IF(status(1) >= 0) THEN
     status(1) = - MAX(ABS(status(1)), iter0)
     status(2) = 1
  END IF
  !
  IF(status(2) == 0) THEN
     WRITE(stdout,*,IOSTAT=ios_msg) "  Converged in iteration ", ABS(status(1))
  ELSE IF(status(2) == 1) THEN
     WRITE(stdout,*,IOSTAT=ios_msg) "  Not Converged in iteration ", ABS(status(1))
  ELSE IF(status(2) == 2) THEN
     WRITE(stdout,*,IOSTAT=ios_msg) "  Alpha becomes infinity", ABS(status(1))
  ELSE IF(status(2) == 3) THEN
     WRITE(stdout,*,IOSTAT=ios_msg) "  Pi_seed becomes zero", ABS(status(1))
  ELSE IF(status(2) == 4) THEN
     WRITE(stdout,*,IOSTAT=ios_msg) "  Residual & Shadow residual are orthogonal", ABS(status(1))
  ELSE IF(status(2) == 5) THEN
     WRITE(stdout,*,IOSTAT=ios_msg) "  NaN or Inf appeared", ABS(status(1))
  END IF
  iter_old = ABS(status(1))
  !
10 CONTINUE
  !
#if defined(DEBUG)
  !
  ! Check othogonality of residual vectors
  !
  ! test_r has the residual vectors of the iterations of this run only
  ! (none after "recalc" or a "restart" without any iteration).
  !
  DO iter = 1, ndone
     DO jter = 1, ndone
        WRITE(stdout,'(e15.5)',advance="no",IOSTAT=ios_msg) &
        & ABS(zdotcMPI(ndim, test_r(1:ndim,jter,2), test_r(1:ndim,iter,1)) )
     END DO
     WRITE(stdout,*,IOSTAT=ios_msg)
  END DO
#endif
  !
  ! Get these vectors for restart in the Next run.
  ! "recalc" does not iterate and has not read the residual vectors:
  ! it leaves the restart files as they are. So does a "restart" without
  ! any iteration (the saved run had converged or reached maxloops).
  !
  IF((outrestart .EQV. .TRUE.) .AND. TRIM(calctype) /= "recalc" .AND. &
  &  (TRIM(calctype) == "normal" .OR. nloop > 0)) THEN
     !
     ! An ALLOCATE of several arrays which fails leaves those allocated
     ! which came first: release each of them.
     !
     IF(ALLOCATED(alpha)) DEALLOCATE(alpha)
     IF(ALLOCATED(beta)) DEALLOCATE(beta)
     IF(ALLOCATED(r_l_save)) DEALLOCATE(r_l_save)
     ALLOCATE(alpha(iter_old), beta(iter_old), r_l_save(nl, iter_old), STAT = ierr)
     IF(ierr /= 0) THEN
        IF(ALLOCATED(alpha)) DEALLOCATE(alpha)
        IF(ALLOCATED(beta)) DEALLOCATE(beta)
        IF(ALLOCATED(r_l_save)) DEALLOCATE(r_l_save)
        CALL shiftk_alloc_fail("the restart variables")
        GOTO 20
     END IF
     !
     IF(lBiCG) THEN
        CALL komega_BiCG_getcoef(alpha, beta, z_seed, r_l_save)
        CALL komega_BiCG_getvec(v12,v14)
     ELSE
        CALL komega_COCG_getcoef(alpha, beta, z_seed, r_l_save)
        CALL komega_COCG_getvec(v12)
     END IF
     !
     CALL output_restart_parameter()
     IF(ierr_shiftk == 0) CALL output_restart_vector()
     IF(ierr_shiftk == 0 .AND. lrhsgen) CALL output_restart_rhs()
     !
     DEALLOCATE(alpha, beta, r_l_save)
     !     
  END IF
  !
20 CONTINUE
  !
  ! Deallocate all intrinsic vectors
  !
  IF(lBiCG) THEN
     CALL komega_BiCG_finalize()
  ELSE
     CALL komega_COCG_finalize()
  END IF
  !
  IF(ios_res /= 0) CALL shiftk_fail(8)
  !
CONTAINS
  !
  !> The library Komega allocates its vectors and, with itermax_k > 0, the
  !! restart variables of itermax_k iterations WITHOUT a status: if one of
  !! these fails, the program ends there, and this can not be caught here.
  !! As a best effort the same amount is tried first in one piece, which
  !! turns a size that is plainly impossible (e.g. a huge maxloops with
  !! outrestart) into the error code 9. It only reduces the chance: the
  !! memory can run out between this test and the allocations of Komega.
  !!
  !! Sizes in units of COMPLEX(8), from komega_bicg_init / komega_cocg_init:
  !! v3 (and v5 for BiCG) (ndim), p(nl,nz), z, pi, pi_old (nz), lz_conv and
  !! res_conv (together not more than nz); with itermax: alpha_save,
  !! beta_save (itermax), r_l_save(nl,itermax), pi_save(nz,-1:itermax).
  !! All the factors are default integers, so that the sum is far below
  !! the range of INTEGER(8).
  !
  SUBROUTINE probe_komega()
    !
    INTEGER :: ierr0
    INTEGER(8) :: nprobe, nvec
    !
    nvec = 1_8
    IF(lBiCG) nvec = 2_8
    nprobe = INT(ndim, 8) * nvec + INT(nl, 8) * INT(nomega, 8) + INT(nomega, 8) * 4_8
    IF(itermax_k > 0) nprobe = nprobe + INT(itermax_k, 8) * (2_8 + INT(nl, 8)) &
    &                        + INT(nomega, 8) * (INT(itermax_k, 8) + 2_8)
    ALLOCATE(probe(nprobe), STAT = ierr0)
    IF(ierr0 /= 0) THEN
       CALL shiftk_alloc_fail("the shifted Krylov solver")
    ELSE
       DEALLOCATE(probe)
    END IF
    !
  END SUBROUTINE probe_komega
  !
END SUBROUTINE dyn_solve
!
!> Write the Green's function to output/dynamicalG.dat and release the vectors
!
SUBROUTINE dyn_output()
  !
  USE shiftk_io, ONLY : output_result, output_result_debug, make_output_dir
  !
  IMPLICIT NONE
  !
  CALL make_output_dir()
  !
#if defined(NO_PROJ)
  CALL output_result_debug()
#else
  CALL output_result()
#endif
  !
  CALL dyn_free()
  !
END SUBROUTINE dyn_output
!
!> Release the vectors and the frequencies of dyn_solve
!
SUBROUTINE dyn_free()
  !
  USE shiftk_vals, ONLY : v12, v2, v14, v4, r_l, x_l, z, alpha, beta, r_l_save
  !
  IMPLICIT NONE
  !
  IF(ALLOCATED(v12)) DEALLOCATE(v12)
  IF(ALLOCATED(v2)) DEALLOCATE(v2)
  IF(ALLOCATED(r_l)) DEALLOCATE(r_l)
  IF(ALLOCATED(x_l)) DEALLOCATE(x_l)
  IF(ALLOCATED(z)) DEALLOCATE(z)
  IF(ALLOCATED(v14)) DEALLOCATE(v14)
  IF(ALLOCATED(v4)) DEALLOCATE(v4)
  IF(ALLOCATED(alpha)) DEALLOCATE(alpha)
  IF(ALLOCATED(beta)) DEALLOCATE(beta)
  IF(ALLOCATED(r_l_save)) DEALLOCATE(r_l_save)
  !
END SUBROUTINE dyn_free
!
END MODULE dyn_mod
