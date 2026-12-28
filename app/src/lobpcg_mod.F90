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
! This Module contains subroutines for LOBPCG calculation
!
MODULE lobpcg_mod
  !
  IMPLICIT NONE
  !
  PRIVATE
  PUBLIC lobpcg_driver, lobpcg_range, zdotcMPI
  !
  INTERFACE
     COMPLEX(8) FUNCTION zdotc(n,zx,incx,zy,incy)
       COMPLEX(8) zx(*),zy(*)
       INTEGER        incx,incy,n
     END FUNCTION zdotc
  END INTERFACE
  !
CONTAINS
!
! Driver routine for the LOBPCG
!
SUBROUTINE lobpcg_driver()
  !
  USE shiftk_vals, ONLY : ios_msg
  USE shiftk_vals, ONLY : ndim, rhs, stdout, lrhsgen, shiftk_alloc_fail
#if defined(DEBUG)
  USE shiftk_vals, ONLY : nproc
#endif  
  !
  IMPLICIT NONE
  !
  INTEGER :: idim, ierr
  COMPLEX(8),ALLOCATABLE :: rhs0(:)
#if defined(DEBUG)
  INTEGER :: fo = 20
#endif
  COMPLEX(8),allocatable :: x(:,:), hx(:,:) ! x(:,1) = w, x(:,2) = x, x(:,3) = p
  REAL(8),allocatable :: x_r(:), x_i(:)
  !
  WRITE(stdout,*,IOSTAT=ios_msg) 
  WRITE(stdout,*,IOSTAT=ios_msg) "##########  Calculation of the Ground State ##########"
  WRITE(stdout,*,IOSTAT=ios_msg)
  !
  ! The right hand side vector is replaced only when everything is allocated
  !
  ALLOCATE(x(ndim,3), hx(ndim,3), x_r(ndim), x_i(ndim), rhs0(ndim), STAT = ierr)
  IF(ierr /= 0) THEN
     CALL shiftk_alloc_fail("the LOBPCG method")
     RETURN
  END IF
  CALL lobpcg_minmax(x,hx,x_r,x_i)
  !
  WRITE(stdout,*,IOSTAT=ios_msg) 
  WRITE(stdout,*,IOSTAT=ios_msg) "##########  Generate Right Hand Side Vector ##########"
  WRITE(stdout,*,IOSTAT=ios_msg)
  !
  CALL MOVE_ALLOC(rhs0, rhs)
  !
  DO idim = 1, ndim
     IF(MOD(idim, 2) == 1) THEN
        rhs(idim) = - 0.5d0 * x(idim,2)
     ELSE 
        rhs(idim) =   0.5d0 * x(idim,2)
     END IF
  END DO
  !
#if defined(DEBUG)
  IF(nproc == 1) THEN
     !
     OPEN(fo, file = "zvo_Excited.dat")
     WRITE(fo,*) ndim
     !
     DO idim = 1, ndim
        WRITE(fo,'(2e25.16)') DBLE(rhs(idim)), AIMAG(rhs(idim))
     END DO
     !
     CLOSE(fo)
     !
  END IF
#endif
  !
  DEALLOCATE(x, hx, x_r, x_i)
  !
  !
  ! Generated from random numbers: a restart needs this very vector
  !
  lrhsgen = .TRUE.
  !
END SUBROUTINE lobpcg_driver
!
!> The largest and the smallest eigenvalue (e_max, e_min of shiftk_vals).
!! x(:,2) is the eigenvector of the smallest one at the end.
!
SUBROUTINE lobpcg_minmax(x,hx,x_r,x_i)
  !
  USE shiftk_vals, ONLY : ios_msg
  USE shiftk_vals, ONLY : ndim, e_min, e_max, e_res, stdout
  !
  IMPLICIT NONE
  !
  COMPLEX(8),INTENT(OUT) :: x(ndim,3), hx(ndim,3) !< Work: x(:,1) = w, x(:,2) = x, x(:,3) = p
  REAL(8),INTENT(OUT) :: x_r(ndim), x_i(ndim) !< Work: random numbers
  !
  WRITE(stdout,*,IOSTAT=ios_msg)
  WRITE(stdout,*,IOSTAT=ios_msg) "  Compute Maximum energy"
  WRITE(stdout,*,IOSTAT=ios_msg)
  CALL lobpcg(-1,x,hx,x_r,x_i,e_max,e_res(2))
  WRITE(stdout,*,IOSTAT=ios_msg) "    E_max = ", e_max
  WRITE(stdout,*,IOSTAT=ios_msg)
  WRITE(stdout,*,IOSTAT=ios_msg) "  Compute Minimum energy"
  WRITE(stdout,*,IOSTAT=ios_msg)
  CALL lobpcg(1,x,hx,x_r,x_i,e_min,e_res(1))
  WRITE(stdout,*,IOSTAT=ios_msg) "    E_min = ", e_min
  !
END SUBROUTINE lobpcg_minmax
!
!> The largest and the smallest eigenvalue only (the right hand side
!! vector is not changed)
!
SUBROUTINE lobpcg_range()
  !
  USE shiftk_vals, ONLY : ios_msg
  USE shiftk_vals, ONLY : ndim, stdout, shiftk_alloc_fail
  !
  IMPLICIT NONE
  !
  INTEGER :: ierr
  COMPLEX(8),allocatable :: x(:,:), hx(:,:)
  REAL(8),allocatable :: x_r(:), x_i(:)
  !
  WRITE(stdout,*,IOSTAT=ios_msg) 
  WRITE(stdout,*,IOSTAT=ios_msg) "##########  Calculation of the Ground State ##########"
  WRITE(stdout,*,IOSTAT=ios_msg)
  !
  ALLOCATE(x(ndim,3), hx(ndim,3), x_r(ndim), x_i(ndim), STAT = ierr)
  IF(ierr /= 0) THEN
     CALL shiftk_alloc_fail("the LOBPCG method")
     RETURN
  END IF
  CALL lobpcg_minmax(x,hx,x_r,x_i)
  DEALLOCATE(x, hx, x_r, x_i)
  !
END SUBROUTINE lobpcg_range
!
! Core routine for the LOBPCG method
!
SUBROUTINE lobpcg(itarget,x,hx,x_r,x_i,eig,res)
  !
  USE shiftk_vals, ONLY : ios_msg
  USE shiftk_vals, ONLY : ndim, maxloops, threshold, stdout
  USE ham_prod_mod, ONLY : ham_prod
  !  
  IMPLICIT NONE
  !
  INTEGER,INTENT(IN) :: itarget
  COMPLEX(8),INTENT(OUT) :: x(ndim,3), hx(ndim,3) ! x(:,1) = w, x(:,2) = x, x(:,3) = p
  REAL(8),INTENT(OUT) :: x_r(ndim), x_i(ndim)
  REAL(8),INTENT(OUT) :: eig
  REAL(8),INTENT(OUT) :: res !< [out] Norm of the residual vector H x - eig x of the result
  !
  LOGICAL :: lconv
  INTEGER :: lwork = 5, info, iter, ii, jj, jtarget
  REAL(8) :: dnorm, rwork(7), eig3(3)
  COMPLEX(8) :: hsub(3,3), ovrp(3,3), work(5)
  !
  ! Initial guess of re
  !
  CALL RANDOM_NUMBER(x_r(1:ndim))
  CALL RANDOM_NUMBER(x_i(1:ndim))
  x(1:ndim,2) = CMPLX(x_r(1:ndim), x_i(1:ndim), KIND(0d0))
  dnorm = SQRT(DBLE(zdotcMPI(ndim, x(1:ndim,2), x(1:ndim,2))))
  x(1:ndim,2) = x(1:ndim,2) / dnorm
  CALL ham_prod(x(1:ndim,2), hx(1:ndim,2))
  x( 1:ndim,3) = CMPLX(0d0, 0d0, KIND(0d0))
  hx(1:ndim,3) = CMPLX(0d0, 0d0, KIND(0d0))
  eig = DBLE(zdotcMPI(ndim, x(1:ndim,2), hx(1:ndim,2)))
  !
  WRITE(stdout,'(a)',IOSTAT=ios_msg) "    Iter      Residual      Energy" 
  !
  lconv = .FALSE.
  res = HUGE(0d0)
  !
  DO iter = 1, maxloops
     !
     x(1:ndim, 1) = hx(1:ndim, 2) - eig * x(1:ndim, 2)
     !
     dnorm = SQRT(DBLE(zdotcMPI(ndim, x(1:ndim, 1), x(1:ndim, 1))))
     WRITE(stdout,'(i8,2e15.5)',IOSTAT=ios_msg) iter, dnorm, eig
     res = dnorm
     IF(dnorm < threshold) THEN
        lconv = .TRUE.
        exit
     END IF
     !
     IF(iter /= 1) THEN
        x(1:ndim, 1) = x(1:ndim, 1) / dnorm
     END IF
     !
     CALL ham_prod(x(1:ndim,1), hx(1:ndim, 1))
     !
     DO ii = 1, 3
        DO jj = 1, 3
           hsub(jj,ii) = zdotcMPI(ndim, x(1:ndim,jj), hx(1:ndim,ii)) 
           ovrp(jj,ii) = zdotcMPI(ndim, x(1:ndim,jj),  x(1:ndim,ii))
        END DO
     END DO
     eig = DBLE(hsub(2,2))
     !
     IF(iter == 1) THEN
        CALL zhegv(1, 'V', 'U', 2, hsub, 3, ovrp, 3, eig3, work, lwork, rwork, info)
        eig3(3) = 0d0
        !
        IF(itarget == 1) THEN
           jtarget = 1
        ELSE
           jtarget = 2
        END IF
        !
     ELSE
        CALL zhegv(1, 'V', 'U', 3, hsub, 3, ovrp, 3, eig3, work, lwork, rwork, info)
        !
        IF(itarget == 1) THEN
           jtarget = 1
        ELSE
           jtarget = 3
        END IF
        !
     END IF
     !
     eig = 0.5d0 * (eig + eig3(jtarget))
     !
     x( 1:ndim,2) = MATMUL( x(1:ndim,1:3), hsub(1:3,jtarget))
     hx(1:ndim,2) = MATMUL(hx(1:ndim,1:3), hsub(1:3,jtarget))
     x( 1:ndim,3) = hsub(1,jtarget) *  x(1:ndim,1) + hsub(3,jtarget) *  x(1:ndim,3)
     hx(1:ndim,3) = hsub(1,jtarget) * hx(1:ndim,1) + hsub(3,jtarget) * hx(1:ndim,3)
     !
     DO ii = 2, 3
        dnorm = SQRT(DBLE(zdotcMPI(ndim, x(1:ndim,ii), x(1:ndim,ii))))
        x( 1:ndim, ii) =  x(1:ndim, ii) / dnorm
        hx(1:ndim, ii) = hx(1:ndim, ii) / dnorm
     END DO
     !
  END DO
  !
  ! The iteration ended at maxloops: the residual of the last vector.
  ! The eigenvalue is then only an estimate (inside the spectrum), and the
  ! vector is not an eigenvector.
  !
  IF(.NOT. lconv) THEN
     x(1:ndim, 1) = hx(1:ndim, 2) - eig * x(1:ndim, 2)
     res = SQRT(DBLE(zdotcMPI(ndim, x(1:ndim, 1), x(1:ndim, 1))))
     IF(.NOT. res < threshold) WRITE(stdout,'(a,e15.5)',IOSTAT=ios_msg) &
     &  "  WARNING ! LOBPCG did not converge within maxloops. Residual : ", res
  END IF
  !
END SUBROUTINE lobpcg
!
! zdotc with MPI allreduce
!
FUNCTION zdotcMPI(n,zx,zy) RESULT(prod)
  !
#if defined(__MPI)
  use mpi, only : MPI_IN_PLACE, MPI_DOUBLE_COMPLEX, MPI_SUM, MPI_COMM_WORLD
  USE shiftk_vals, ONLY : lmpi
#endif
  !
  IMPLICIT NONE
  !
  INTEGER,INTENT(IN) :: n
  COMPLEX(8),INTENT(IN) :: zx(n), zy(n)
  COMPLEX(8) prod
  !
#if defined(__MPI)
  INTEGER :: ierr
#endif
  !
#if defined(__NO_ZDOT)
  prod = DOT_PRODUCT(zx,zy)
#else
  prod = zdotc(n,zx,1,zy,1)
#endif
  !
#if defined(__MPI)
  IF(lmpi) call MPI_allREDUCE(MPI_IN_PLACE, prod, 1, &
  &                  MPI_DOUBLE_COMPLEX, MPI_SUM, MPI_COMM_WORLD, ierr)
#endif
  !
END FUNCTION zdotcMPI
!
END MODULE lobpcg_mod
