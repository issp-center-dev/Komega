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
!>
!! \mainpage komega
!!
!! \section sec_def Definisions
!!
!! - \f${\bf r}\f$: Residual vector
!!
!! \section Important routine
!!
!
!>
!! Main routine of Sample program
!!
PROGRAM shiftk
  !
  USE shiftk_vals, ONLY : stdout
  USE shiftk_lib, ONLY : shiftk_run_file
  !
  IMPLICIT NONE
  !
  CHARACTER(256) :: fname
  INTEGER :: ierr
  !
  if(iargc() == 0) then
     write(*,*) "ERROR ! Input file is absent."
     CALL EXIT(1)
  end if
  !
#if defined(__MPI)
  call MPI_INIT(ierr)
#endif
  !
  call getarg(1, fname)
  !
  ! The whole calculation is in the library libshiftk
  ! (on several processes an error aborts the job there)
  !
  ierr = shiftk_run_file(TRIM(fname))
  IF(ierr /= 0) CALL EXIT(1)
  !
#if defined(__MPI)
  call MPI_FINALIZE(ierr)
#endif
  !
  WRITE(stdout,*)
  WRITE(stdout,*) "#####  Done  #####"
  WRITE(stdout,*)
  !
END PROGRAM shiftk
