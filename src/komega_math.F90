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
MODULE komega_math
  !
  IMPLICIT NONE
  !
  INTERFACE
     !
     REAL(8) FUNCTION ddot(n,dx,incx,dy,incy)
       REAL(8) dx(*),dy(*)
       INTEGER          incx,incy,n
     END FUNCTION ddot
     !
     COMPLEX(8) FUNCTION zdotc(n,zx,incx,zy,incy)
       COMPLEX(8) zx(*),zy(*)
       INTEGER        incx,incy,n
     END FUNCTION zdotc
     !
     COMPLEX(8) FUNCTION zdotu(n,zx,incx,zy,incy)
       COMPLEX(8) zx(*),zy(*)
       INTEGER        incx,incy,n
     END FUNCTION zdotu
     !
     SUBROUTINE  dscal(n,da,dx,incx)
       REAL(8) da,dx(*)
       INTEGER          incx,n
     END SUBROUTINE dscal
     !
     SUBROUTINE  zscal(n,za,zx,incx)
       COMPLEX(8) za,zx(*)
       INTEGER        incx,n
     END SUBROUTINE zscal
     !
     SUBROUTINE  zdscal(n,da,zx,incx)
       REAL(8) da
       COMPLEX(8) zx(*)
       INTEGER incx,n
     END SUBROUTINE zdscal
     !
     SUBROUTINE  dcopy(n,dx,incx,dy,incy)
       REAL(8) dx(*),dy(*)
       INTEGER          incx,incy,n
     END SUBROUTINE dcopy
     !
     SUBROUTINE  zcopy(n,zx,incx,zy,incy)
       COMPLEX(8) zx(*),zy(*)
       INTEGER        incx,incy,n
     END SUBROUTINE zcopy
     !
     SUBROUTINE daxpy(n,da,dx,incx,dy,incy)
       REAL(8) dx(*),dy(*),da
       INTEGER          incx,incy,n
     END SUBROUTINE daxpy
     !
     SUBROUTINE zaxpy(n,za,zx,incx,zy,incy)
       COMPLEX(8) zx(*),zy(*),za
       INTEGER        incx,incy,n
     END SUBROUTINE zaxpy
     !
  END INTERFACE
  !
  !> .TRUE. if a scalar is finite
  INTERFACE komega_isfinite
     MODULE PROCEDURE komega_isfinite_r, komega_isfinite_c
  END INTERFACE komega_isfinite
  !
CONTAINS
!
! ddot with MPI allreduce
!
FUNCTION ddotMPI(n,dx,dy) RESULT(prod)
  !
#if defined(__MPI)
  USE mpi
  USE komega_parameter, ONLY : comm, lmpi
#endif
  !
  IMPLICIT NONE
  !
  INTEGER,INTENT(IN) :: n
  REAL(8),INTENT(IN) :: dx(n), dy(n)
  REAL(8) prod
  !
#if defined(__MPI)
  INTEGER :: ierr
  REAL(8) :: local_prod
#endif
  !
  prod = ddot(n,dx,1,dy,1)
  !
#if defined(__MPI)
  IF(lmpi) THEN
     local_prod = prod
     CALL MPI_Allreduce(local_prod, prod, 1, &
     &                  MPI_DOUBLE_PRECISION, MPI_SUM, comm, ierr)
  END IF
#endif
  !
END FUNCTION ddotMPI
!
! zdotc with MPI allreduce
!
!
! local_prod_out (optional): the contribution of this process, before the
! reduction (for diagnostics).
!
FUNCTION zdotcMPI(n,zx,zy,local_prod_out) RESULT(prod)
  !
#if defined(__MPI)
  USE mpi
  USE komega_parameter, ONLY : comm, lmpi
#endif
  !
  IMPLICIT NONE
  !
  INTEGER,INTENT(IN) :: n
  COMPLEX(8),INTENT(IN) :: zx(n), zy(n)
  COMPLEX(8),INTENT(OUT),OPTIONAL :: local_prod_out
  COMPLEX(8) prod
  COMPLEX(8) :: local_prod
  !
#if defined(__MPI)
  INTEGER :: ierr
#endif
  !
#if defined(__NO_ZDOT)
  local_prod = DOT_PRODUCT(zx,zy)
#else
  local_prod = zdotc(n,zx,1,zy,1)
#endif
  IF(PRESENT(local_prod_out)) local_prod_out = local_prod
  prod = local_prod
  !
#if defined(__MPI)
  IF(lmpi) THEN
     CALL MPI_Allreduce(local_prod, prod, 1, &
     &                  MPI_DOUBLE_COMPLEX, MPI_SUM, comm, ierr)
  END IF
#endif
  !
END FUNCTION zdotcMPI
!
! zdotu with MPI allreduce
!
FUNCTION zdotuMPI(n,zx,zy) RESULT(prod)
  !
#if defined(__MPI)
  USE mpi
  USE komega_parameter, ONLY : comm, lmpi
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
  COMPLEX(8) :: local_prod
#endif
  !
#if defined(__NO_ZDOT)
  prod = SUM(zx(1:n) * zy(1:n))
#else
  prod = zdotu(n,zx,1,zy,1)
#endif
  !
#if defined(__MPI)
  IF(lmpi) THEN
     local_prod = prod
     CALL MPI_Allreduce(local_prod, prod, 1, &
     &                  MPI_DOUBLE_COMPLEX, MPI_SUM, comm, ierr)
  END IF
#endif
  !
END FUNCTION zdotuMPI
!
! MAXVAL with MPI allreduce (for real(8))
!
FUNCTION dabsmax(array, n) RESULT(maxarray)
  !
#if defined(__MPI)
  USE mpi
  USE komega_parameter, ONLY : comm, lmpi
#endif
  !
  IMPLICIT NONE
  !
  INTEGER,INTENT(IN) :: n
  REAL(8),INTENT(IN) :: array(n)
  REAL(8) maxarray
  !
#if defined(__MPI)
  INTEGER :: ierr
  REAL(8) :: local_maxarray
#endif
  !
  maxarray = MAXVAL(ABS(array))
  !
#if defined(__MPI)
  IF(lmpi) THEN
     local_maxarray = maxarray
     CALL MPI_Allreduce(local_maxarray, maxarray, 1, &
     &                  MPI_DOUBLE_PRECISION, MPI_MAX, comm, ierr)
  END IF
#endif
  !
END FUNCTION dabsmax
!>
!! Logical AND of a flag over all processes (the flag itself without MPI).
!! A decision to stop the iteration must be the same on every process;
!! otherwise the remaining processes wait forever in the next reduction.
!! Use this for a test on data which may differ between processes
!! (e.g. the projected vectors r_l and x when they are distributed).
!!
FUNCTION komega_finite_all(lfinite0) RESULT(lfinite)
  !
#if defined(__MPI)
  USE mpi
  USE komega_parameter, ONLY : comm, lmpi
#endif
  !
  IMPLICIT NONE
  !
  LOGICAL,INTENT(IN) :: lfinite0
  LOGICAL :: lfinite
  !
#if defined(__MPI)
  INTEGER :: iflag, iflag_all, ierr
  !
  iflag = 0
  IF(lfinite0) iflag = 1
  iflag_all = iflag
  IF(lmpi) &
  &  CALL MPI_Allreduce(iflag, iflag_all, 1, &
  &                     MPI_INTEGER, MPI_MIN, comm, ierr)
  lfinite = (iflag_all == 1)
#else
  lfinite = lfinite0
#endif
  !
END FUNCTION komega_finite_all
!>
!! .TRUE. if all the elements are finite (neither NaN nor Inf).
!! This is a local test: on data which may differ between processes,
!! combine it with komega_finite_all.
!!
FUNCTION komega_finite_r(n, array) RESULT(lfinite)
  !
  IMPLICIT NONE
  !
  INTEGER,INTENT(IN) :: n
  REAL(8),INTENT(IN) :: array(n)
  LOGICAL :: lfinite
  !
  INTEGER :: ii
  !
  lfinite = .TRUE.
  DO ii = 1, n
     ! A comparison with NaN is false
     IF(.NOT. (ABS(array(ii)) <= HUGE(0d0))) lfinite = .FALSE.
  END DO
  !
END FUNCTION komega_finite_r
!>
!! Complex version of komega_finite_r
!!
FUNCTION komega_finite_c(n, array) RESULT(lfinite)
  !
  IMPLICIT NONE
  !
  INTEGER,INTENT(IN) :: n
  COMPLEX(8),INTENT(IN) :: array(n)
  LOGICAL :: lfinite
  !
  INTEGER :: ii
  !
  lfinite = .TRUE.
  DO ii = 1, n
     IF(.NOT. (ABS(DBLE(array(ii))) <= HUGE(0d0) .AND. &
     &         ABS(AIMAG(array(ii))) <= HUGE(0d0))) lfinite = .FALSE.
  END DO
  !
END FUNCTION komega_finite_c
!>
!! .TRUE. if a scalar is finite (neither NaN nor Inf). A comparison is used
!! instead of the IEEE modules, whose support depends on the compiler.
!!
FUNCTION komega_isfinite_r(val) RESULT(lfinite)
  !
  IMPLICIT NONE
  !
  REAL(8),INTENT(IN) :: val
  LOGICAL :: lfinite
  !
  lfinite = ABS(val) <= HUGE(0d0)
  !
END FUNCTION komega_isfinite_r
!>
!! Complex version of komega_isfinite_r
!!
FUNCTION komega_isfinite_c(val) RESULT(lfinite)
  !
  IMPLICIT NONE
  !
  COMPLEX(8),INTENT(IN) :: val
  LOGICAL :: lfinite
  !
  lfinite = ABS(DBLE(val)) <= HUGE(0d0) .AND. ABS(AIMAG(val)) <= HUGE(0d0)
  !
END FUNCTION komega_isfinite_c
!>
!! The following three reductions take the communicator as an argument
!! instead of the one of the solvers (komega_parameter): they are for the
!! routines which keep their state in arrays of the caller (komega_expm)
!! and can therefore be used while a solver is active.
!! lmpi0 = .FALSE. (or a build without MPI): no communication.
!!
!! zdotc: sum_i CONJG(zx(i)) * zy(i)
!!
FUNCTION komega_zdotc_comm(n, zx, zy, lmpi0, comm0) RESULT(prod)
  !
#if defined(__MPI)
  USE mpi
#endif
  !
  IMPLICIT NONE
  !
  INTEGER,INTENT(IN) :: n, comm0
  LOGICAL,INTENT(IN) :: lmpi0
  COMPLEX(8),INTENT(IN) :: zx(n), zy(n)
  COMPLEX(8) :: prod
  !
#if defined(__MPI)
  INTEGER :: ierr
  COMPLEX(8) :: local_prod
#endif
  !
#if defined(__NO_ZDOT)
  prod = DOT_PRODUCT(zx,zy)
#else
  prod = zdotc(n,zx,1,zy,1)
#endif
  !
#if defined(__MPI)
  IF(lmpi0) THEN
     local_prod = prod
     CALL MPI_Allreduce(local_prod, prod, 1, &
     &                  MPI_DOUBLE_COMPLEX, MPI_SUM, comm0, ierr)
  END IF
#endif
  !
END FUNCTION komega_zdotc_comm
!>
!! Largest |Re| or |Im| of the elements of a complex vector over all the
!! processes. If any element is NaN or Inf, the result is larger than
!! HUGE(0d0) (MAXVAL would skip a NaN).
!!
FUNCTION komega_zabsmax_comm(n, zx, lmpi0, comm0) RESULT(maxabs)
  !
#if defined(__MPI)
  USE mpi
#endif
  !
  IMPLICIT NONE
  !
  INTEGER,INTENT(IN) :: n, comm0
  LOGICAL,INTENT(IN) :: lmpi0
  COMPLEX(8),INTENT(IN) :: zx(n)
  REAL(8) :: maxabs
  !
  INTEGER :: ii
  LOGICAL :: lbad
  REAL(8) :: a, b
#if defined(__MPI)
  INTEGER :: ierr
  REAL(8) :: local_max
#endif
  !
  ! (the two parts are tested one by one: MAX of a NaN and a number can be
  !  the number)
  !
  maxabs = 0d0
  lbad = .FALSE.
  DO ii = 1, n
     a = ABS(DBLE(zx(ii)))
     b = ABS(AIMAG(zx(ii)))
     IF(a <= HUGE(0d0) .AND. b <= HUGE(0d0)) THEN
        IF(a > maxabs) maxabs = a
        IF(b > maxabs) maxabs = b
     ELSE
        lbad = .TRUE.
     END IF
  END DO
  IF(lbad) THEN
     maxabs = HUGE(0d0)
     maxabs = maxabs * 2d0
  END IF
  !
#if defined(__MPI)
  IF(lmpi0) THEN
     local_max = maxabs
     CALL MPI_Allreduce(local_max, maxabs, 1, &
     &                  MPI_DOUBLE_PRECISION, MPI_MAX, comm0, ierr)
  END IF
#endif
  !
END FUNCTION komega_zabsmax_comm
!>
!! Logical AND of a flag over all the processes (as komega_finite_all, with
!! the communicator as an argument).
!!
FUNCTION komega_all_comm(lflag0, lmpi0, comm0) RESULT(lflag)
  !
#if defined(__MPI)
  USE mpi
#endif
  !
  IMPLICIT NONE
  !
  LOGICAL,INTENT(IN) :: lflag0, lmpi0
  INTEGER,INTENT(IN) :: comm0
  LOGICAL :: lflag
  !
#if defined(__MPI)
  INTEGER :: iflag, iflag_all, ierr
  !
  iflag = 0
  IF(lflag0) iflag = 1
  iflag_all = iflag
  IF(lmpi0) &
  &  CALL MPI_Allreduce(iflag, iflag_all, 1, &
  &                     MPI_INTEGER, MPI_MIN, comm0, ierr)
  lflag = (iflag_all == 1)
#else
  lflag = lflag0
#endif
  !
END FUNCTION komega_all_comm
!>
!! Element-wise maximum of a real array over all the processes, in place.
!! (With x and - x in the array this gives the largest and the smallest
!! value, i.e. whether a parameter is the same on all the processes.)
!! The elements must not be NaN.
!!
SUBROUTINE komega_dmax_comm(n, x, lmpi0, comm0)
  !
#if defined(__MPI)
  USE mpi
#endif
  !
  IMPLICIT NONE
  !
  INTEGER,INTENT(IN) :: n, comm0
  REAL(8),INTENT(INOUT) :: x(n)
  LOGICAL,INTENT(IN) :: lmpi0
  !
#if defined(__MPI)
  INTEGER :: ierr
  REAL(8) :: xloc(n)
  !
  IF(lmpi0) THEN
     xloc(1:n) = x(1:n)
     CALL MPI_Allreduce(xloc, x, n, &
     &                  MPI_DOUBLE_PRECISION, MPI_MAX, comm0, ierr)
  END IF
#endif
  !
END SUBROUTINE komega_dmax_comm
!
end MODULE komega_math
