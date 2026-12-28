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
MODULE shiftk_vals
  !
  IMPLICIT NONE
  !
  REAL(8),PARAMETER :: &
  & almost0 = 1d-15
  !
  INTEGER,SAVE :: &
  & inpunit,  &
  & stdout,   &
  & nproc,    &
  & myrank,  &
  & ndim,     & ! Size of Hilvert space
  & nl,       & ! Dimention of x
  & nomega,   & ! Number of frequencies
  & maxloops, & ! Max. number of iteraction
  & iter_old   ! Number of iteraction of previous run
  !
  INTEGER,SAVE :: &
  & ios_msg = 0 !< IOSTAT of the messages: a message which can not be
  !               written (full disk) must not stop the calling program
  !
  REAL(8),SAVE :: &
  & e_min,  & ! Minimum energy
  & e_max,  & ! Maximum energy
  & e_res(2) = 0d0, & !< Residual norms of the LOBPCG vectors of e_min and e_max
  & threshold ! Convergence Threshold
  !
  COMPLEX(8),SAVE :: &
  & z_seed ! Seed frequency
  !
  COMPLEX(8),ALLOCATABLE,SAVE :: &
  & z(:) ! (nomega): Frequency
  !
  COMPLEX(8),ALLOCATABLE,SAVE :: &
  & rhs(:),        &
  & v12(:), v2(:), & ! (ndim): Working vector
  & v14(:), v4(:), & ! (ndim): Working vector
  & r_l(:),        & ! (nl) : Projeccted residual vector 
  & x_l(:,:)         ! (nl,nomega) : Projected result 
  !
  CHARACTER(256),SAVE :: &
  & inham, & ! File name for Hamiltonian
  & invec, & ! File name for RHS vector
  & calctype ! Restart type
  !
  LOGICAL,SAVE :: &
  lBiCG, &   ! BiCG is used for Complex-Hermitian case
  outrestart ! Flag for output restart parameters
  !
  ! State of the library (libshiftk). Only one calculation at a time.
  !
  INTEGER,SAVE :: &
  & ierr_shiftk = 0 !< Status of the last call (0: no error; see shiftk.h)
  !
  LOGICAL,SAVE :: &
  & lmpi   = .FALSE., & !< MPI is initialized: MPI_COMM_WORLD is used
  & lactive = .FALSE., & !< Between shiftk_init and shiftk_finalize
  & lham   = .FALSE., & !< The Hamiltonian is set
  & lcg    = .FALSE., & !< maxloops and threshold are set
  & lrhs   = .FALSE., & !< The right hand side vector is set
  & ldyn   = .FALSE., & !< The frequencies (namelist DYN) are set
  & lerange = .FALSE., & !< e_min and e_max are those of the Hamiltonian
  & lrhsgen = .FALSE., & !< rhs was generated (LOBPCG): it is saved with the restart files
  & lfiles = .TRUE.     !< dyn_solve writes residual.dat
  !
  ! Variables for Restart
  !
  COMPLEX(8),ALLOCATABLE,SAVE :: &
  & alpha(:), & ! (iter_old) CG alpha
  & beta(:)     ! (iter_old) CG beta
  !
  COMPLEX(8),ALLOCATABLE,SAVE :: &
  & r_l_save(:,:) ! (nl,iter_old) Projected residual vectors
  !
CONTAINS
!
!> Unit for an error message about a file of this process.
!! The standard output of the processes other than the first one is
!! /dev/null (shiftk_io), so that they write to the standard error.
!
FUNCTION shiftk_errunit() RESULT(iunit)
  !
  USE, INTRINSIC :: ISO_FORTRAN_ENV, ONLY : ERROR_UNIT, OUTPUT_UNIT
  !
  IMPLICIT NONE
  !
  INTEGER :: iunit
  !
  iunit = OUTPUT_UNIT
  IF(myrank /= 0) iunit = ERROR_UNIT
  !
END FUNCTION shiftk_errunit
!
!> An allocation failed: message and the error code 9.
!
SUBROUTINE shiftk_alloc_fail(what)
  !
  IMPLICIT NONE
  !
  CHARACTER(*),INTENT(IN) :: what !< [in] What could not be allocated
  !
  WRITE(shiftk_errunit(),*,IOSTAT=ios_msg) "ERROR ! Cannot allocate the memory for ", what
  CALL shiftk_fail(9)
  !
END SUBROUTINE shiftk_alloc_fail
!
!> Record an error of the library.
!! In a run on several processes (MPI is initialized) the job is aborted here,
!! as the program always did; otherwise the status is kept and the caller returns.
!
SUBROUTINE shiftk_fail(code)
  !
#if defined(__MPI)
  USE mpi, ONLY : MPI_COMM_WORLD
#endif
  !
  IMPLICIT NONE
  !
  INTEGER,INTENT(IN) :: code !< [in] Status (see shiftk.h)
  !
#if defined(__MPI)
  INTEGER :: ierr
#endif
  !
  ierr_shiftk = code
  !
#if defined(__MPI)
  IF(lmpi) THEN
     !
     ! The message of the error is in the buffer of the standard output,
     ! which MPI_ABORT does not write.
     !
     FLUSH(6, IOSTAT = ios_msg)
     FLUSH(shiftk_errunit(), IOSTAT = ios_msg)
     CALL MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
  END IF
#endif
  !
END SUBROUTINE shiftk_fail
!
END MODULE shiftk_vals
