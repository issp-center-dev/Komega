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
! Input/Output ROUTINES
!
MODULE shiftk_io
  !
  IMPLICIT NONE
  !
CONTAINS
!
!> Number of processes, rank and the unit of the standard output.
!! MPI is used (lmpi) only when the calling program has initialized it;
!! the library itself never calls MPI_INIT.
!
SUBROUTINE shiftk_env()
  !
#if defined(__MPI)
  USE mpi, only : MPI_COMM_WORLD
#endif
  USE shiftk_vals, ONLY : myrank, nproc, stdout, inpunit, lmpi, ios_msg
  !
  IMPLICIT NONE
  !
#if defined(__MPI)
  INTEGER ierr
#endif
  !
  nproc = 1
  myrank = 0
  lmpi = .FALSE.
#if defined(__MPI)
  CALL MPI_INITIALIZED(lmpi, ierr)
  IF(lmpi) THEN
     call MPI_COMM_SIZE (MPI_COMM_WORLD, nproc, ierr)
     call MPI_COMM_RANK (MPI_COMM_WORLD, myrank, ierr)
  END IF
#endif
  !
  inpunit = 50
  stdout = 6
  IF(myrank /= 0) OPEN(stdout, file='/dev/null', status='unknown', IOSTAT = ios_msg)
  !
END SUBROUTINE shiftk_env
!
!> Make the directory of the output files (first process)
!
SUBROUTINE make_output_dir()
  !
  USE shiftk_vals, ONLY : myrank
  !
  IMPLICIT NONE
  !
  IF(myrank == 0) CALL system("mkdir -p output")
  !
END SUBROUTINE make_output_dir
!
!> Open the input file (namelists) on the first process
!
SUBROUTINE open_input(fname)
  !
  USE shiftk_vals, ONLY : ios_msg
  USE shiftk_vals, ONLY : myrank, inpunit, shiftk_fail
  !
  IMPLICIT NONE
  !
  CHARACTER(*),INTENT(IN) :: fname !< [in] Name of the input file
  !
  INTEGER ierr
  !
  IF(myrank == 0) THEN
     !
     OPEN(inpunit, file = TRIM(fname), status = "OLD", action = "READ", iostat = ierr)
     !
     IF(ierr /= 0) THEN
        WRITE(*,*,IOSTAT=ios_msg) "Cannot open input file ", TRIM(fname)
        CALL shiftk_fail(1)
        RETURN
     ELSE
        WRITE(*,*,IOSTAT=ios_msg) "  Open input file ", TRIM(fname)
     END IF
     !
  END IF
  !
END SUBROUTINE open_input
!
!> Print the number of processes and threads
!
SUBROUTINE print_env()
  !
  USE shiftk_vals, ONLY : ios_msg
  !$ USE omp_lib, only : OMP_GET_NUM_THREADS
  USE shiftk_vals, ONLY : nproc, stdout
  !
  IMPLICIT NONE
  !
  WRITE(stdout,*,IOSTAT=ios_msg)
  WRITE(stdout,*,IOSTAT=ios_msg) "  Number of processes : ", nproc
  !$OMP PARALLEL
  !$OMP MASTER
  !$ WRITE(stdout,*,IOSTAT=ios_msg) "  Number of threads : ", OMP_GET_NUM_THREADS()
  !$OMP END MASTER
  !$OMP END PARALLEL
  WRITE(stdout,*,IOSTAT=ios_msg)
  !
END SUBROUTINE print_env
!
! Filname for Hamiltonian and RHS vector
!
SUBROUTINE input_filename()
  !
  USE shiftk_vals, ONLY : ios_msg
#if defined(__MPI)
  USE mpi, only : MPI_COMM_WORLD, MPI_CHARACTER
#endif
  USE shiftk_vals, ONLY : inham, invec, stdout, myrank, inpunit, shiftk_fail
#if defined(__MPI)
  USE shiftk_vals, ONLY : lmpi
#endif
  !
  IMPLICIT NONE
  !
#if defined(__MPI)
  INTEGER ierr
#endif
  INTEGER :: ios
  NAMELIST /filename/ inham, invec
  !
  inham = ""
  invec = ""
  !
  ios = 0
  IF(myrank == 0) READ(inpunit,filename,iostat=ios)
  IF(ios /= 0) GOTO 100
  !
#if defined(__MPI)
  IF(lmpi) THEN
     call MPI_BCAST(inham, 256, MPI_CHARACTER, 0, MPI_COMM_WORLD, ierr)
     call MPI_BCAST(invec, 256, MPI_CHARACTER, 0, MPI_COMM_WORLD, ierr)
  END IF
#endif
  !
  WRITE(stdout,*,IOSTAT=ios_msg)
  WRITE(stdout,*,IOSTAT=ios_msg) "##########  Input FileName  ##########"
  WRITE(stdout,*,IOSTAT=ios_msg)
  WRITE(stdout,*,IOSTAT=ios_msg) "  Hamiltonian file : ", TRIM(inham)
  WRITE(stdout,*,IOSTAT=ios_msg) "  Excited state file : ", TRIM(invec)
  !
  return
  !
100 write(*,*,IOSTAT=ios_msg) "Stop in INPUT_FILENAME. reading namelist FILENAME"
  !
  CALL shiftk_fail(1)
  !
END SUBROUTINE input_filename
!
! Read parameter for the On-The-Fly Hamiltonian generation
!
SUBROUTINE input_parameter_ham()
  !
  USE shiftk_vals, ONLY : ios_msg
#if defined(__MPI)
  USE mpi, only : MPI_COMM_WORLD, MPI_INTEGER, MPI_DOUBLE_PRECISION
#endif
  USE shiftk_vals, ONLY : myrank, inpunit, shiftk_fail
#if defined(__MPI)
  USE shiftk_vals, ONLY : lmpi
#endif
  USE ham_vals, ONLY : Jx, Jy, Jz, Dz, nsite
  !
  IMPLICIT NONE
  !
#if defined(__MPI)
  INTEGER ierr
#endif
  INTEGER :: ios
  NAMELIST /ham/ Jx, Jy, Jz, Dz, nsite
  !
  Jx = 1d0
  Jy = 1d0
  Jz = 1d0
  Dz = 0d0
  nsite = 4
  !
  ios = 0
  IF(myrank == 0) READ(inpunit,ham,iostat=ios)
  IF(ios /= 0) GOTO 100
  !
#if defined(__MPI)
  IF(lmpi) THEN
     call MPI_BCAST(nsite, 1, MPI_INTEGER,       0, MPI_COMM_WORLD, ierr)
     call MPI_BCAST(Jx, 1, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, ierr)
     call MPI_BCAST(Jy, 1, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, ierr)
     call MPI_BCAST(Jz, 1, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, ierr)
     call MPI_BCAST(Dz, 1, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, ierr)
  END IF
#endif
  !
  CALL setup_parameter_ham()
  !
  return
  !
100 write(*,*,IOSTAT=ios_msg) "Stop in INPUT_PARAMETER for Hamiltonian. reading namelist HAM"
  !
  CALL shiftk_fail(1)
  !
END SUBROUTINE input_parameter_ham
!
!> Dimension and solver of the On-The-Fly Hamiltonian
!! from Jx, Jy, Jz, Dz and nsite of ham_vals
!
SUBROUTINE setup_parameter_ham()
  !
  USE shiftk_vals, ONLY : ios_msg
  USE shiftk_vals, ONLY : ndim, almost0, lBiCG, stdout, nproc, shiftk_fail
  USE ham_vals, ONLY : Jx, Jy, Jz, Dz, nsite, nsitep
  !
  IMPLICIT NONE
  !
  WRITE(stdout,*,IOSTAT=ios_msg)
  WRITE(stdout,*,IOSTAT=ios_msg) "##########  Input Parameter for Hamiltonian ##########"
  WRITE(stdout,*,IOSTAT=ios_msg)
  WRITE(stdout,*,IOSTAT=ios_msg) "    TOTAL Number of sites : ", nsite
  !
  nsitep = NINT(LOG(DBLE(nproc)) / LOG(2d0))
  IF(2**nsitep /= nproc) THEN
     WRITE(*,*,IOSTAT=ios_msg) "ERROR ! Number of processes is not 2-exponent."
     CALL shiftk_fail(7)
     RETURN
  END IF
  WRITE(stdout,*,IOSTAT=ios_msg) "    LOCAL Number of sites : ", nsite - nsitep
  !
  ! The states of a process are numbered with the bits of a default integer
  !
  IF(nsite - nsitep < 1 .OR. nsite - nsitep > 30) THEN
     WRITE(*,*,IOSTAT=ios_msg) "ERROR ! LOCAL Number of sites must be from 1 to 30."
     CALL shiftk_fail(5)
     RETURN
  END IF
  !
  WRITE(stdout,*,IOSTAT=ios_msg) "                       Jx : ", Jx
  WRITE(stdout,*,IOSTAT=ios_msg) "                       Jy : ", Jy
  WRITE(stdout,*,IOSTAT=ios_msg) "                       Jz : ", Jz
  WRITE(stdout,*,IOSTAT=ios_msg) "                       Dz : ", Dz
  ndim = 2**(nsite - nsitep)
  WRITE(stdout,*,IOSTAT=ios_msg) "  Dim. of Hamiltonian : ", ndim
  !
  ! Hermitian(BiCG) or Real-Symmetric(COCG)
  !
  IF(ABS(Dz) > almost0) THEN
     WRITE(stdout,*,IOSTAT=ios_msg) "  BiCG mathod is used."
     lBiCG = .TRUE.
  ELSE
     WRITE(stdout,*,IOSTAT=ios_msg) "  COCG mathod is used."
     lBiCG = .FALSE.
  END IF
  !
END SUBROUTINE setup_parameter_ham
!
! Parameter for All CG calculations
!
SUBROUTINE input_parameter_cg()
  !
  USE shiftk_vals, ONLY : ios_msg
#if defined(__MPI)
  USE mpi, only : MPI_COMM_WORLD, MPI_INTEGER
#endif
  USE shiftk_vals, ONLY : maxloops, ndim, myrank, inpunit, shiftk_fail
#if defined(__MPI)
  USE shiftk_vals, ONLY : lmpi
#endif
  !
  IMPLICIT NONE
  !
  INTEGER :: convfactor
#if defined(__MPI)
  INTEGER ierr
#endif
  INTEGER :: ios
  NAMELIST /cg/ maxloops, convfactor
  !
  maxloops = ndim
  convfactor = 8
  !
  ios = 0
  IF(myrank == 0) READ(inpunit,cg,iostat=ios)
  IF(ios /= 0) GOTO 100
  !
#if defined(__MPI)
  IF(lmpi) THEN
     call MPI_BCAST(maxloops,   1, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)
     call MPI_BCAST(convfactor, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)
  END IF
#endif
  !
  ! As in shiftk_set_cg: maxloops <= 0 is the dimension (zero iterations
  ! would leave G = 0).
  !
  IF(maxloops <= 0) maxloops = ndim
  !
  CALL setup_parameter_cg(convfactor)
  !
  return
  !
100 write(*,*,IOSTAT=ios_msg) "Stop in INPUT_PARAMETER for CG. reading namelist CG"
  !
  CALL shiftk_fail(1)
  !
END SUBROUTINE input_parameter_cg
!
!> Threshold from convfactor; maxloops of shiftk_vals is already set
!
SUBROUTINE setup_parameter_cg(convfactor)
  !
  USE shiftk_vals, ONLY : ios_msg
  USE shiftk_vals, ONLY : maxloops, threshold, stdout
  !
  IMPLICIT NONE
  !
  INTEGER,INTENT(IN) :: convfactor !< [in] Threshold is 10^{-convfactor}
  !
  threshold = 10d0**(-convfactor)
  !
  WRITE(stdout,*,IOSTAT=ios_msg)
  WRITE(stdout,*,IOSTAT=ios_msg) "##########  Input Parameter for CG Iteration ##########"
  WRITE(stdout,*,IOSTAT=ios_msg)
  WRITE(stdout,*,IOSTAT=ios_msg) "  Maximum number of loop : ", maxloops
  WRITE(stdout,*,IOSTAT=ios_msg) "   Convergence Threshold : ", threshold
  !
END SUBROUTINE setup_parameter_cg
!
! Read Parameter for the Spectrum calculation
!
SUBROUTINE input_parameter_dyn()
  !
  USE shiftk_vals, ONLY : ios_msg
#if defined(__MPI)
  USE mpi, only : MPI_COMM_WORLD, MPI_INTEGER, MPI_DOUBLE_COMPLEX, &
  &               MPI_CHARACTER, MPI_LOGICAL
#endif
  USE shiftk_vals, ONLY : nomega, outrestart, calctype, z, e_max, e_min, stdout, myrank, inpunit, &
  &                       shiftk_fail, shiftk_alloc_fail
#if defined(__MPI)
  USE shiftk_vals, ONLY : lmpi
#endif
  !
  IMPLICIT NONE
  !
  INTEGER :: iomega, ierr_alloc
#if defined(__MPI)
  INTEGER ierr
#endif
  COMPLEX(8) :: omegamax, omegamin
  INTEGER :: ios
  NAMELIST /dyn/ omegamax, omegamin, nomega, calctype, outrestart
  !
  calctype = "normal"
  nomega = 10
  omegamin = CMPLX(e_min, 0.01d0*(e_max - e_min), KIND(0d0))
  omegamax = CMPLX(e_max, 0.01d0*(e_max - e_min), KIND(0d0))
  outrestart = .FALSE.
  !
  ios = 0
  IF(myrank == 0) READ(inpunit,dyn,iostat=ios)
  IF(ios /= 0) GOTO 100
  !
#if defined(__MPI)
  IF(lmpi) THEN
     call MPI_BCAST(nomega,   1, MPI_INTEGER,        0, MPI_COMM_WORLD, ierr)
     call MPI_BCAST(omegamin, 1, MPI_DOUBLE_COMPLEX, 0, MPI_COMM_WORLD, ierr)
     call MPI_BCAST(omegamax, 1, MPI_DOUBLE_COMPLEX, 0, MPI_COMM_WORLD, ierr)
     call MPI_BCAST(calctype, 256, MPI_CHARACTER,    0, MPI_COMM_WORLD, ierr)
     call MPI_BCAST(outrestart, 1, MPI_LOGICAL,      0, MPI_COMM_WORLD, ierr)
  END IF
#endif
  !
  WRITE(stdout,*,IOSTAT=ios_msg)
  WRITE(stdout,*,IOSTAT=ios_msg) "##########  Input Parameter for Spectrum  ##########"
  WRITE(stdout,*,IOSTAT=ios_msg)
  WRITE(stdout,*,IOSTAT=ios_msg) "           Max. of Omega : ", omegamax
  WRITE(stdout,*,IOSTAT=ios_msg) "           Min. of Omega : ", omegamin
  WRITE(stdout,*,IOSTAT=ios_msg) "           Num. of Omega : ", nomega
  WRITE(stdout,'(a,a)',IOSTAT=ios_msg) "         Calculation type : ", calctype
  !
  IF(nomega < 1) THEN
     WRITE(*,*,IOSTAT=ios_msg) "ERROR ! nomega must be positive."
     CALL shiftk_fail(5)
     RETURN
  END IF
  !
  IF(ALLOCATED(z)) DEALLOCATE(z)
  ALLOCATE(z(nomega), STAT = ierr_alloc)
  IF(ierr_alloc /= 0) THEN
     CALL shiftk_alloc_fail("the frequencies (nomega)")
     RETURN
  END IF
  z(1) = omegamin
  DO iomega = 2, nomega
     z(iomega) = omegamin + (omegamax - omegamin) * DBLE(iomega - 1) / DBLE(nomega - 1)
  END DO
  !
  return
  !
100 write(*,*,IOSTAT=ios_msg) "Stop in INPUT_PARAMETER_DYN. reading namelist DYN"
  !
  CALL shiftk_fail(1)
  !
END SUBROUTINE input_parameter_dyn
!
! Input Hamiltonian with the Matrix Market Format
!
SUBROUTINE input_hamiltonian()
  !
  USE shiftk_vals, ONLY : ios_msg
  USE shiftk_vals, ONLY : ndim, inham, lBiCG, almost0, nproc, stdout, shiftk_fail, shiftk_alloc_fail
  USE ham_vals, ONLY : ham, ham_indx, nham, ndiag
  !
  IMPLICIT NONE
  !
  INTEGER :: fi = 10, ndim2, iham, ham_indx0(2), ierr
  INTEGER(8) :: fsize
  REAL(8) :: ham_r, ham_i
  COMPLEX(8) :: ham0
  CHARACTER(100) :: ctmp
  !
  WRITE(stdout,*,IOSTAT=ios_msg)
  WRITE(stdout,*,IOSTAT=ios_msg) "##########  Input Hamiltonian  ##########"
  WRITE(stdout,*,IOSTAT=ios_msg)
  !
  IF(nproc /= 1) THEN
     WRITE(*,*,IOSTAT=ios_msg) "ERROR ! MPI is not available in this mode."
     CALL shiftk_fail(7)
     RETURN
  END IF
  !
  OPEN(fi, file = TRIM(inham), status = "OLD", action = "READ", iostat = ierr)
  IF(ierr /= 0) THEN
     WRITE(*,*,IOSTAT=ios_msg) "ERROR ! Cannot open Hamiltonian file ", TRIM(inham)
     CALL shiftk_fail(2)
     RETURN
  END IF
  READ(fi, *, iostat = ierr) ctmp
  IF(ierr == 0) READ(fi,*, iostat = ierr) ndim, ndim2, nham
  IF(ierr /= 0) THEN
     WRITE(*,*,IOSTAT=ios_msg) "ERROR ! Cannot read the header of Hamiltonian file ", TRIM(inham)
     CLOSE(fi, IOSTAT = ios_msg)
     CALL shiftk_fail(2)
     RETURN
  END IF
  WRITE(stdout,*,IOSTAT=ios_msg) "          Dim. of Hamiltonian : ", ndim, ndim2
  WRITE(stdout,*,IOSTAT=ios_msg) "  Num. of Non-Zero Components : ", nham
  !
  IF(ndim2 /= ndim) THEN
     WRITE(stdout,*,IOSTAT=ios_msg) "ERROR ! Hamiltonian is not square."
     CLOSE(fi, IOSTAT = ios_msg)
     CALL shiftk_fail(2)
     RETURN
  END IF
  !
  IF(ndim < 1 .OR. nham < 1) THEN
     WRITE(stdout,*,IOSTAT=ios_msg) "ERROR ! Dimension and number of components must be positive."
     CLOSE(fi, IOSTAT = ios_msg)
     CALL shiftk_fail(2)
     RETURN
  END IF
  !
  ! The header is not trusted before the allocation: a matrix has at most
  ! ndim**2 components, and each of them is a line of at least 8 characters.
  !
  INQUIRE(fi, SIZE = fsize, IOSTAT = ierr)
  IF(ierr /= 0) fsize = -1
  IF(DBLE(nham) > DBLE(ndim)**2 .OR. (fsize >= 0 .AND. INT(nham, 8) > fsize / 8_8)) THEN
     WRITE(*,*,IOSTAT=ios_msg) "ERROR ! The number of components in the header of ", TRIM(inham)
     WRITE(*,*,IOSTAT=ios_msg) "  is larger than the dimension or the size of the file allows : ", nham
     CLOSE(fi, IOSTAT = ios_msg)
     CALL shiftk_fail(2)
     RETURN
  END IF
  !
  IF(ALLOCATED(ham)) DEALLOCATE(ham)
  IF(ALLOCATED(ham_indx)) DEALLOCATE(ham_indx)
  ALLOCATE(ham(nham), ham_indx(2,nham), STAT = ierr)
  IF(ierr /= 0) THEN
     IF(ALLOCATED(ham)) DEALLOCATE(ham)
     IF(ALLOCATED(ham_indx)) DEALLOCATE(ham_indx)
     CLOSE(fi, IOSTAT = ios_msg)
     CALL shiftk_alloc_fail("the Hamiltonian")
     RETURN
  END IF
  !
  DO iham = 1, nham
     READ(fi,*, iostat = ierr) ham_indx(1,iham), ham_indx(2,iham), ham_r, ham_i
     IF(ierr == 0) THEN
        IF(MINVAL(ham_indx(1:2,iham)) < 1 .OR. MAXVAL(ham_indx(1:2,iham)) > ndim) ierr = 1
     END IF
     IF(ierr /= 0) THEN
        WRITE(stdout,*,IOSTAT=ios_msg) "ERROR ! Cannot read the component of Hamiltonian : ", iham
        CLOSE(fi, IOSTAT = ios_msg)
        DEALLOCATE(ham, ham_indx)
        CALL shiftk_fail(2)
        RETURN
     END IF
     ham(iham) = CMPLX(ham_r, ham_i, KIND(0d0))
  END DO
  !
  ! Count the number of the Diagonal components
  ! Sort: Diagonal component should be first
  !
  ndiag = 0
  DO iham = 1, nham
     !
     IF(ham_indx(1,iham) == ham_indx(2,iham)) THEN
        !
        ndiag = ndiag + 1
        !
        ham_indx0(1:2) = ham_indx(1:2,iham)
        ham_indx(1:2,iham) = ham_indx(1:2,ndiag)
        ham_indx(1:2,ndiag) = ham_indx0(1:2)
        !
        ham0 = ham(iham)
        ham(iham) = ham(ndiag)
        ham(ndiag) = ham0
        !
     END IF
     !
  END DO
  !
  CLOSE(fi, IOSTAT = ios_msg)
  !
  ! Hermitian(BiCG) or Real-Symmetric(COCG)
  !
  IF(MAXVAL(ABS(AIMAG(ham(1:nham)))) > almost0) THEN
     WRITE(stdout,*,IOSTAT=ios_msg) "  BiCG mathod is used."
     lBiCG = .TRUE.
  ELSE
     WRITE(stdout,*,IOSTAT=ios_msg) "  COCG mathod is used."
     lBiCG = .FALSE.
  END IF
  !
END SUBROUTINE input_hamiltonian
!
! Input Right Hand Side Vector
!
SUBROUTINE input_rhs_vector()
  !
  USE shiftk_vals, ONLY : ios_msg
  USE shiftk_vals, ONLY : ndim, rhs, invec, e_min, e_max, nproc, stdout, shiftk_fail, lrhsgen, &
  &                       shiftk_alloc_fail
  !
  IMPLICIT NONE
  !
  INTEGER :: fi = 10, ndim2, idim, ierr
  REAL(8) :: rhs_r, rhs_i
  COMPLEX(8),ALLOCATABLE :: rhs0(:) ! rhs is replaced only by a complete vector
  !
  WRITE(stdout,*,IOSTAT=ios_msg)
  WRITE(stdout,*,IOSTAT=ios_msg) "##########  Input Right Hand Side Vector ##########"
  WRITE(stdout,*,IOSTAT=ios_msg)
  !
  IF(nproc /= 1) THEN
     WRITE(*,*,IOSTAT=ios_msg) "ERROR ! MPI is not available in this mode."
     CALL shiftk_fail(7)
     RETURN
  END IF
  !
  OPEN(fi, file = TRIM(invec), status = "OLD", action = "READ", iostat = ierr)
  IF(ierr == 0) READ(fi,*, iostat = ierr) ndim2
  IF(ierr /= 0) THEN
     WRITE(*,*,IOSTAT=ios_msg) "ERROR ! Cannot read excited state file ", TRIM(invec)
     CLOSE(fi, IOSTAT = ios_msg)
     CALL shiftk_fail(3)
     RETURN
  END IF
  WRITE(stdout,*,IOSTAT=ios_msg) "  Dim. of RHS vector : ", ndim2
  !
  IF(ndim2 /= ndim) THEN
     WRITE(stdout,*,IOSTAT=ios_msg) "ERROR ! Dimension is Incorrect."
     CLOSE(fi, IOSTAT = ios_msg)
     CALL shiftk_fail(3)
     RETURN
  END IF
  !
  ALLOCATE(rhs0(ndim), STAT = ierr)
  IF(ierr /= 0) THEN
     CLOSE(fi, IOSTAT = ios_msg)
     CALL shiftk_alloc_fail("the right hand side vector")
     RETURN
  END IF
  !
  DO idim = 1, ndim
     READ(fi,*, iostat = ierr) rhs_r, rhs_i
     IF(ierr /= 0) THEN
        WRITE(stdout,*,IOSTAT=ios_msg) "ERROR ! Cannot read the component of RHS vector : ", idim
        CLOSE(fi, IOSTAT = ios_msg)
        DEALLOCATE(rhs0)
        CALL shiftk_fail(3)
        RETURN
     END IF
     rhs0(idim) = CMPLX(rhs_r, rhs_i, KIND(0d0))
  END DO
  !
  CLOSE(fi, IOSTAT = ios_msg)
  !
  CALL MOVE_ALLOC(rhs0, rhs)
  !
  e_min = 0d0
  e_max = 1d0
  lrhsgen = .FALSE.
  !
END SUBROUTINE input_rhs_vector
!
!> Write the right hand side vector to output/RHSVec.dat{rank} (the format
!! of the file of InVec). Used when the vector was generated in the program:
!! it starts from random numbers, and a restart needs the same vector.
!
SUBROUTINE output_restart_rhs()
  !
  USE shiftk_vals, ONLY : ios_msg
  USE shiftk_vals, ONLY : ndim, rhs, myrank, stdout, shiftk_fail, shiftk_errunit
  !
  IMPLICIT NONE
  !
  INTEGER :: fo = 20, idim, ierr
  INTEGER(8) :: nbytes
  CHARACTER(256) :: fname, cmyrank, line
  !
  WRITE(stdout,*,IOSTAT=ios_msg)
  WRITE(stdout,*,IOSTAT=ios_msg) "##########  Output Restart RHS Vector  ##########"
  WRITE(stdout,*,IOSTAT=ios_msg)
  !
  WRITE(cmyrank,*) myrank
  WRITE(fname,'(a,a)') 'output/RHSVec.dat', TRIM(ADJUSTL(cmyrank))
  CALL open_output(fo, TRIM(fname), nbytes, ierr)
  IF(ierr /= 0) THEN
     WRITE(shiftk_errunit(),*,IOSTAT=ios_msg) "ERROR ! Cannot open ", TRIM(fname)
     CALL shiftk_fail(8)
     RETURN
  END IF
  !
  WRITE(line,*, IOSTAT = ierr) ndim
  CALL put_line(fo, line, nbytes, ierr)
  WRITE(stdout,*,IOSTAT=ios_msg) "  Dim. of RHS vector : ", ndim
  !
  ! 17 significant digits: the vector which is read back is the same
  ! in every bit
  !
  DO idim = 1, ndim
     IF(ierr /= 0) EXIT
     WRITE(line,'(2e26.17e3)', IOSTAT = ierr) rhs(idim)
     CALL put_line(fo, line, nbytes, ierr)
  END DO
  !
  CALL close_output(fo, TRIM(fname), nbytes, line, ierr)
  !
END SUBROUTINE output_restart_rhs
!
!> Open an output file (text; an existing file is overwritten)
!
SUBROUTINE open_output(fo, fname, nbytes, ierr)
  !
  IMPLICIT NONE
  !
  INTEGER,INTENT(IN) :: fo !< [in] Unit
  CHARACTER(*),INTENT(IN) :: fname !< [in] Name of the file
  INTEGER(8),INTENT(OUT) :: nbytes !< [out] Number of the bytes written (0)
  INTEGER,INTENT(OUT) :: ierr !< [out] IOSTAT of the OPEN statement
  !
  nbytes = 0
  OPEN(fo, file = fname, ACTION = "WRITE", IOSTAT = ierr)
  !
END SUBROUTINE open_output
!
!> Write a line to an output file of open_output and count its bytes.
!! Nothing is done after an error (ierr /= 0).
!
SUBROUTINE put_line(fo, line, nbytes, ierr)
  !
  IMPLICIT NONE
  !
  INTEGER,INTENT(IN) :: fo !< [in] Unit
  CHARACTER(*),INTENT(IN) :: line !< [in] The line (trailing blanks are not written)
  INTEGER(8),INTENT(INOUT) :: nbytes !< [inout] Number of the bytes written
  INTEGER,INTENT(INOUT) :: ierr !< [inout] IOSTAT of the WRITE statements so far
  !
  IF(ierr /= 0) RETURN
  WRITE(fo,'(a)', IOSTAT = ierr) TRIM(line)
  IF(ierr == 0) nbytes = nbytes + LEN_TRIM(line) + 1
  !
END SUBROUTINE put_line
!
!> Close an output file of open_output; message and the error code 8 if a
!! WRITE (ierr) or the CLOSE failed, or if the file does not end with the
!! last line which was written. The last check is necessary: on a full disk
!! the run-time library may report no error at all, and leave a file of the
!! right size which ends with a hole (gfortran). Therefore the output must
!! be a regular file. (A hole in the middle of the file, when the disk was
!! full only for a while, is not found.)
!
SUBROUTINE close_output(fo, fname, nbytes, last, ierr)
  !
  USE shiftk_vals, ONLY : ios_msg, shiftk_fail, shiftk_errunit
  !
  IMPLICIT NONE
  !
  INTEGER,INTENT(IN) :: fo !< [in] Unit
  CHARACTER(*),INTENT(IN) :: fname !< [in] Name of the file
  INTEGER(8),INTENT(IN) :: nbytes !< [in] Number of the bytes written
  CHARACTER(*),INTENT(IN) :: last !< [in] The last line given to put_line
  INTEGER,INTENT(IN) :: ierr !< [in] IOSTAT of the WRITE statements
  !
  INTEGER :: ierr_close, ierr_tail, fi, ntail
  INTEGER(8) :: fsize
  CHARACTER(LEN=LEN(last)+1) :: tail
  !
  CLOSE(fo, IOSTAT = ierr_close)
  !
  ierr_tail = 0
  IF(ierr == 0 .AND. ierr_close == 0 .AND. nbytes > 0) THEN
     ntail = LEN_TRIM(last) + 1
     fsize = -1
     INQUIRE(file = fname, SIZE = fsize, IOSTAT = ierr_tail)
     IF(ierr_tail == 0 .AND. fsize < nbytes) ierr_tail = 1
     IF(ierr_tail == 0) THEN
        OPEN(NEWUNIT = fi, file = fname, STATUS = "OLD", ACTION = "READ", &
        &    ACCESS = "STREAM", FORM = "UNFORMATTED", IOSTAT = ierr_tail)
        IF(ierr_tail == 0) THEN
           READ(fi, POS = fsize - ntail + 1, IOSTAT = ierr_tail) tail(1:ntail)
           IF(ierr_tail == 0) THEN
              IF(tail(1:ntail-1) /= last(1:ntail-1) .OR. tail(ntail:ntail) /= NEW_LINE("a")) &
              &  ierr_tail = 1
           END IF
           CLOSE(fi, IOSTAT = ios_msg)
        END IF
     END IF
  END IF
  !
  IF(ierr /= 0 .OR. ierr_close /= 0 .OR. ierr_tail /= 0) THEN
     WRITE(shiftk_errunit(),*,IOSTAT=ios_msg) "ERROR ! Cannot write ", TRIM(fname)
     CALL shiftk_fail(8)
  END IF
  !
END SUBROUTINE close_output
!
!> Read the right hand side vector of the saved run from
!! output/RHSVec.dat{rank} (see output_restart_rhs)
!
SUBROUTINE input_restart_rhs()
  !
  USE shiftk_vals, ONLY : ios_msg
  USE shiftk_vals, ONLY : ndim, rhs, myrank, stdout, shiftk_fail, shiftk_errunit, shiftk_alloc_fail
  !
  IMPLICIT NONE
  !
  INTEGER :: fi = 10, ndim2, idim, ierr, ierr_close
  REAL(8) :: rhs_r, rhs_i
  COMPLEX(8),ALLOCATABLE :: rhs0(:)
  CHARACTER(256) :: fname, cmyrank
  !
  WRITE(stdout,*,IOSTAT=ios_msg)
  WRITE(stdout,*,IOSTAT=ios_msg) "##########  Input Restart RHS Vector  ##########"
  WRITE(stdout,*,IOSTAT=ios_msg)
  !
  WRITE(cmyrank,*) myrank
  WRITE(fname,'(a,a)') 'output/RHSVec.dat', TRIM(ADJUSTL(cmyrank))
  OPEN(fi, file = TRIM(fname), status = "OLD", action = "READ", iostat = ierr)
  IF(ierr == 0) READ(fi,*, iostat = ierr) ndim2
  IF(ierr == 0) THEN
     IF(ndim2 /= ndim) ierr = 1
  END IF
  IF(ierr == 0) THEN
     WRITE(stdout,*,IOSTAT=ios_msg) "  Dim. of RHS vector : ", ndim2
     ALLOCATE(rhs0(ndim), STAT = ierr)
     IF(ierr /= 0) THEN
        CLOSE(fi, IOSTAT = ierr)
        CALL shiftk_alloc_fail("the right hand side vector")
        RETURN
     END IF
     DO idim = 1, ndim
        READ(fi,*, iostat = ierr) rhs_r, rhs_i
        IF(ierr /= 0) EXIT
        rhs0(idim) = CMPLX(rhs_r, rhs_i, KIND(0d0))
     END DO
     IF(ierr == 0) rhs(1:ndim) = rhs0(1:ndim)
     DEALLOCATE(rhs0)
  END IF
  CLOSE(fi, IOSTAT = ierr_close)
  !
  IF(ierr /= 0) THEN
     WRITE(shiftk_errunit(),*,IOSTAT=ios_msg) "ERROR ! Cannot read ", TRIM(fname)
     WRITE(shiftk_errunit(),*,IOSTAT=ios_msg) "  The right hand side vector was generated in this program (InVec is empty):"
     WRITE(shiftk_errunit(),*,IOSTAT=ios_msg) "  the restart needs the vector of the saved run, which is written to this file"
     WRITE(shiftk_errunit(),*,IOSTAT=ios_msg) "  together with the other restart files."
     CALL shiftk_fail(4)
  END IF
  !
END SUBROUTINE input_restart_rhs
!
! Input restart variables from file
!
SUBROUTINE input_restart_parameter()
  !
  USE shiftk_vals, ONLY : ios_msg
#if defined(__MPI)
  USE mpi, only : MPI_COMM_WORLD, MPI_INTEGER, MPI_DOUBLE_COMPLEX
#endif
  USE shiftk_vals, ONLY : iter_old, alpha, beta, z_seed, nl, r_l_save, myrank, stdout, shiftk_fail, &
  &                       shiftk_alloc_fail
#if defined(__MPI)
  USE shiftk_vals, ONLY : lmpi
#endif
  !
  IMPLICIT NONE
  !
  INTEGER :: fi = 10, iter, il, ierr
  INTEGER(8) :: fsize
  REAL(8) :: z_seed_r, z_seed_i, alpha_r, alpha_i, beta_r, beta_i
  REAL(8) :: r_l_save_r, r_l_save_i
  !
  WRITE(stdout,*,IOSTAT=ios_msg)
  WRITE(stdout,*,IOSTAT=ios_msg) "##########  Input Restart Parameter  ##########"
  WRITE(stdout,*,IOSTAT=ios_msg)
  !
  IF(myrank == 0) THEN
     !
     OPEN(fi, file = 'output/TriDiagComp.dat', status = "OLD", action = "READ", iostat = ierr)
     IF(ierr == 0) READ(fi,*, iostat = ierr) iter_old
     IF(ierr == 0 .AND. iter_old < 0) ierr = 1
     !
     ! The number of iterations is not trusted before the allocation:
     ! each iteration is two lines of at least 4 characters.
     !
     IF(ierr == 0) THEN
        INQUIRE(fi, SIZE = fsize, IOSTAT = ierr)
        IF(ierr /= 0) fsize = -1
        ierr = 0
        IF(fsize >= 0 .AND. INT(iter_old, 8) > fsize / 8_8) ierr = 1
     END IF
     IF(ierr /= 0) THEN
        WRITE(*,*,IOSTAT=ios_msg) "ERROR ! Cannot read output/TriDiagComp.dat"
        CLOSE(fi, IOSTAT = ios_msg)
        CALL shiftk_fail(4)
        RETURN
     END IF
     WRITE(stdout,*,IOSTAT=ios_msg) "  Num. of Iteration (Previous Run) : ", iter_old
     !
     IF(ALLOCATED(alpha)) DEALLOCATE(alpha)
     IF(ALLOCATED(beta)) DEALLOCATE(beta)
     IF(ALLOCATED(r_l_save)) DEALLOCATE(r_l_save)
     ALLOCATE(alpha(iter_old), beta(iter_old), r_l_save(nl, iter_old), STAT = ierr)
     IF(ierr /= 0) THEN
        IF(ALLOCATED(alpha)) DEALLOCATE(alpha)
        IF(ALLOCATED(beta)) DEALLOCATE(beta)
        IF(ALLOCATED(r_l_save)) DEALLOCATE(r_l_save)
        CLOSE(fi, IOSTAT = ios_msg)
        CALL shiftk_alloc_fail("the restart variables")
        RETURN
     END IF
     !
     READ(fi,*, iostat = ierr) z_seed_r, z_seed_i
     IF(ierr /= 0) GOTO 100
     WRITE(stdout,*,IOSTAT=ios_msg) "  Previous Omega_Seed : ", z_seed_r, z_seed_i
     z_seed = CMPLX(z_seed_r, z_seed_i, KIND(0d0))
     !
     ! alpha & beta for CG
     !
     DO iter = 1, iter_old
        !
        READ(fi,*, iostat = ierr) alpha_r, alpha_i, beta_r, beta_i
        IF(ierr /= 0) GOTO 100
        alpha(iter) = CMPLX(alpha_r, alpha_i, KIND(0d0))
        beta(iter) = CMPLX(beta_r, beta_i, KIND(0d0))
        !
     END DO
     !
     ! Projected residual vector
     !
     DO iter = 1, iter_old
        !
        DO il = 1, nl
           READ(fi,*, iostat = ierr) r_l_save_r, r_l_save_i
           IF(ierr /= 0) GOTO 100
           r_l_save(il,iter) = CMPLX(r_l_save_r, r_l_save_i, KIND(0d0))
        END DO
        !
     END DO
     !
     CLOSE(fi, IOSTAT = ios_msg)
     !
  END IF ! (myrank == 0)
  !
#if defined(__MPI)
  IF(lmpi) THEN
     call MPI_BCAST(iter_old, 1, MPI_INTEGER,          0, MPI_COMM_WORLD, ierr)
     IF(myrank /= 0) THEN
        IF(ALLOCATED(alpha)) DEALLOCATE(alpha)
        IF(ALLOCATED(beta)) DEALLOCATE(beta)
        IF(ALLOCATED(r_l_save)) DEALLOCATE(r_l_save)
        ALLOCATE(alpha(iter_old), beta(iter_old), r_l_save(nl, iter_old), STAT = ierr)
        IF(ierr /= 0) THEN
           IF(ALLOCATED(alpha)) DEALLOCATE(alpha)
           IF(ALLOCATED(beta)) DEALLOCATE(beta)
           IF(ALLOCATED(r_l_save)) DEALLOCATE(r_l_save)
           CALL shiftk_alloc_fail("the restart variables")
           RETURN
        END IF
     END IF
     call MPI_BCAST(z_seed,   1,             MPI_DOUBLE_COMPLEX, 0, MPI_COMM_WORLD, ierr)
     call MPI_BCAST(alpha,    iter_old,      MPI_DOUBLE_COMPLEX, 0, MPI_COMM_WORLD, ierr)
     call MPI_BCAST(beta,     iter_old,      MPI_DOUBLE_COMPLEX, 0, MPI_COMM_WORLD, ierr)
     call MPI_BCAST(r_l_save, iter_old * nl, MPI_DOUBLE_COMPLEX, 0, MPI_COMM_WORLD, ierr)
  END IF
#endif
  !
  RETURN
  !
100 WRITE(*,*,IOSTAT=ios_msg) "ERROR ! Cannot read output/TriDiagComp.dat"
  CLOSE(fi, IOSTAT = ios_msg)
  DEALLOCATE(alpha, beta, r_l_save)
  CALL shiftk_fail(4)
  !
END SUBROUTINE input_restart_parameter
!
! Input restart variables from file
!
SUBROUTINE input_restart_vector()
  !
  USE shiftk_vals, ONLY : ios_msg
#if defined(__MPI)
  USE mpi, only : MPI_COMM_WORLD
#endif
  USE shiftk_vals, ONLY : ndim, v2, v12, v4, v14, lBiCG, myrank, stdout, shiftk_fail, shiftk_errunit
  !
  IMPLICIT NONE
  !
  INTEGER :: fi = 10, ndim2, idim, ierr
  REAL(8) :: v2_r, v2_i, v12_r, v12_i
  CHARACTER(256) :: fname, cmyrank
  !
  WRITE(stdout,*,IOSTAT=ios_msg)
  WRITE(stdout,*,IOSTAT=ios_msg) "##########  Input Restart Vector  ##########"
  WRITE(stdout,*,IOSTAT=ios_msg)
  !
  WRITE(cmyrank,*) myrank
  WRITE(fname,'(a,a)') 'output/ResVec.dat', TRIM(ADJUSTL(cmyrank))
  OPEN(fi, file = TRIM(fname), status = "OLD", action = "READ", iostat = ierr)
  IF(ierr == 0) READ(fi,*, iostat = ierr) ndim2
  IF(ierr /= 0) GOTO 100
  WRITE(stdout,*,IOSTAT=ios_msg) "  Dim. of Residual vector : ", ndim2
  !
  IF(ndim2 /= ndim) THEN
     WRITE(stdout,*,IOSTAT=ios_msg) "ERROR ! Dimension is Incorrect."
     CLOSE(fi, IOSTAT = ios_msg)
     CALL shiftk_fail(4)
     RETURN
  END IF
  !
  ! Last two residual vectors
  !
  DO idim = 1, ndim
     READ(fi,*, iostat = ierr) v2_r, v2_i, v12_r, v12_i
     IF(ierr /= 0) GOTO 100
     v2(idim) = CMPLX(v2_r, v2_i, KIND(0d0))
     v12(idim) = CMPLX(v12_r, v12_i, KIND(0d0))
  END DO
  !
  ! Last two Shadow residual vectors (Only for BiCG)
  !
  IF(lBiCG) THEN
     DO idim = 1, ndim
        READ(fi,*, iostat = ierr) v2_r, v2_i, v12_r, v12_i
        IF(ierr /= 0) GOTO 100
        v4(idim) = CMPLX(v2_r, v2_i, KIND(0d0))
        v14(idim) = CMPLX(v12_r, v12_i, KIND(0d0))
     END DO
  END IF
  !
  CLOSE(fi, IOSTAT = ios_msg)
  !
  RETURN
  !
100 WRITE(shiftk_errunit(),*,IOSTAT=ios_msg) "ERROR ! Cannot read ", TRIM(fname)
  CLOSE(fi, IOSTAT = ios_msg)
  CALL shiftk_fail(4)
  !
END SUBROUTINE input_restart_vector
!
! Input restart variables from file
!
SUBROUTINE output_restart_parameter()
  !
  USE shiftk_vals, ONLY : ios_msg
  USE shiftk_vals, ONLY : iter_old, alpha, beta, z_seed, r_l_save, nl, myrank, stdout, shiftk_fail
  !
  IMPLICIT NONE
  !
  INTEGER :: fo = 20, iter, il, ierr
  INTEGER(8) :: nbytes
  CHARACTER(256) :: line
  !
  WRITE(stdout,*,IOSTAT=ios_msg)
  WRITE(stdout,*,IOSTAT=ios_msg) "##########  Output Restart Parameter  ##########"
  WRITE(stdout,*,IOSTAT=ios_msg)
  !
  IF(myrank == 0) THEN
     !
     CALL open_output(fo, 'output/TriDiagComp.dat', nbytes, ierr)
     IF(ierr /= 0) THEN
        WRITE(*,*,IOSTAT=ios_msg) "ERROR ! Cannot open output/TriDiagComp.dat"
        CALL shiftk_fail(8)
        RETURN
     END IF
     !
     WRITE(line,*, IOSTAT = ierr) iter_old
     CALL put_line(fo, line, nbytes, ierr)
     WRITE(stdout,*,IOSTAT=ios_msg) "  Num. of Iteration (Current Run) : ", iter_old
     !
     WRITE(stdout,'(a,2e13.5)',IOSTAT=ios_msg) "   Current Omega_Seed : ", z_seed
     IF(ierr == 0) WRITE(line,'(2e25.16)', IOSTAT = ierr) z_seed
     CALL put_line(fo, line, nbytes, ierr)
     !
     DO iter = 1, iter_old
        !
        IF(ierr /= 0) EXIT
        WRITE(line,'(4e25.16)', IOSTAT = ierr) alpha(iter), beta(iter)
        CALL put_line(fo, line, nbytes, ierr)
        !
     END DO
     !
     DO iter = 1, iter_old
        !
        DO il = 1, nl
           IF(ierr /= 0) EXIT
           WRITE(line,'(2e25.16)', IOSTAT = ierr) r_l_save(il,iter)
           CALL put_line(fo, line, nbytes, ierr)
        END DO
        !
     END DO
     !
     CALL close_output(fo, 'output/TriDiagComp.dat', nbytes, line, ierr)
     !
  END IF !(myrank == 0)
  !
END SUBROUTINE output_restart_parameter
!
! Input restart variables from file
!
SUBROUTINE output_restart_vector()
  !
  USE shiftk_vals, ONLY : ios_msg
  USE shiftk_vals, ONLY : ndim, v2, v12, v4, v14, lBiCG, myrank, stdout, shiftk_fail, shiftk_errunit
  !
  IMPLICIT NONE
  !
  INTEGER :: fo = 20, idim, ierr
  INTEGER(8) :: nbytes
  CHARACTER(256) :: fname, cmyrank, line
  !
  WRITE(stdout,*,IOSTAT=ios_msg)
  WRITE(stdout,*,IOSTAT=ios_msg) "##########  Output Restart Vector  ##########"
  WRITE(stdout,*,IOSTAT=ios_msg)
  !
  WRITE(cmyrank,*) myrank
  WRITE(fname,'(a,a)') 'output/ResVec.dat', TRIM(ADJUSTL(cmyrank))
  CALL open_output(fo, TRIM(fname), nbytes, ierr)
  IF(ierr /= 0) THEN
     WRITE(shiftk_errunit(),*,IOSTAT=ios_msg) "ERROR ! Cannot open ", TRIM(fname)
     CALL shiftk_fail(8)
     RETURN
  END IF
  !
  WRITE(line,*, IOSTAT = ierr) ndim
  CALL put_line(fo, line, nbytes, ierr)
  WRITE(stdout,*,IOSTAT=ios_msg) "  Dim. of Residual vector : ", ndim
  !
  DO idim = 1, ndim
     IF(ierr /= 0) EXIT
     WRITE(line,'(4e25.16)', IOSTAT = ierr) v2(idim), v12(idim)
     CALL put_line(fo, line, nbytes, ierr)
  END DO
  !
  IF(lBiCG) THEN
     DO idim = 1, ndim
        IF(ierr /= 0) EXIT
        WRITE(line,'(4e25.16)', IOSTAT = ierr) v4(idim), v14(idim)
        CALL put_line(fo, line, nbytes, ierr)
     END DO
  END IF
  !
  CALL close_output(fo, TRIM(fname), nbytes, line, ierr)
  !
END SUBROUTINE output_restart_vector
!
! Output Resulting Spectrum
!
SUBROUTINE output_result()
  !
  USE shiftk_vals, ONLY : ios_msg
  USE shiftk_vals, ONLY : x_l, z, nomega, myrank, shiftk_fail
  !
  IMPLICIT NONE
  !
  INTEGER :: iz, fo = 20, ierr
  INTEGER(8) :: nbytes
  CHARACTER(256) :: line
  !
  IF(myrank == 0) THEN
     !
     CALL open_output(fo, "output/dynamicalG.dat", nbytes, ierr)
     IF(ierr /= 0) THEN
        WRITE(*,*,IOSTAT=ios_msg) "ERROR ! Cannot open output/dynamicalG.dat"
        CALL shiftk_fail(8)
        RETURN
     END IF
     !
     DO iz = 1, nomega
        !
        WRITE(line,'(4e13.5)', IOSTAT = ierr) DBLE(z(iz)), AIMAG(z(iz)), DBLE(x_l(1,iz)), AIMAG(x_l(1,iz))
        CALL put_line(fo, line, nbytes, ierr)
        IF(ierr /= 0) EXIT
        !
     END DO
     !
     CALL close_output(fo, "output/dynamicalG.dat", nbytes, line, ierr)
     !
  END IF ! (myrank == 0)
  !
END SUBROUTINE output_result
!
! Output Resulting Spectrum, True residual
!
SUBROUTINE output_result_debug()
  !
  USE shiftk_vals, ONLY : ios_msg
  USE shiftk_vals, ONLY : v2, ndim, x_l, rhs, z, nomega, myrank, stdout
  USE ham_prod_mod, ONLY : ham_prod
  USE lobpcg_mod, ONLY : zdotcMPI
  !
  IMPLICIT NONE
  !
  INTEGER :: iz, fo = 20
  CHARACTER(100) :: cndim, form
  COMPLEX(8) :: Gii
  REAL(8) :: res
  !
  WRITE(cndim,*) ndim * 2
  WRITE(form,'(a,a,a)') "(", TRIM(ADJUSTL(cndim)), "e13.5)"
  !
  WRITE(stdout,*,IOSTAT=ios_msg)
  WRITE(stdout,*,IOSTAT=ios_msg) "#####  Check Results  #####"
  WRITE(stdout,*,IOSTAT=ios_msg)
  !
  WRITE(stdout,*,IOSTAT=ios_msg) "  Residual Vector"
  !
  DO iz = 1, nomega
     !
     CALL ham_prod(x_l(1:ndim,iz), v2)
     v2(1:ndim) = z(iz) * x_l(1:ndim,iz) - v2(1:ndim) - rhs(1:ndim)
     !
     res = SQRT(DBLE(zdotcMPI(ndim, v2(1:ndim), v2(1:ndim))))
     !write(*,form) v2(1:ndim)
     IF (myrank == 0) write(*,'(a,i5,a,2e13.5,a,e13.5)',IOSTAT=ios_msg) &
     &        "DEBUG (", iz, "), omega = ", z(iz), ", Res. = ", res
     !
  END DO
  !
  IF (myrank == 0) OPEN(fo, file = "output/dynamicalG.dat")
  !
  DO iz = 1, nomega
     !
     Gii = zdotcMPI(ndim, rhs,x_l(1:ndim,iz))
     IF (myrank == 0) write(fo,'(4e13.5)') DBLE(z(iz)), AIMAG(z(iz)), DBLE(Gii), AIMAG(Gii)
     !
  END DO
  !
  IF (myrank == 0) CLOSE(fo)
  !
END SUBROUTINE output_result_debug
!
END MODULE shiftk_io
