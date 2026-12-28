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
!> Interface of the library libshiftk: the computational part of the
!! sample program ShiftK.out (Hamiltonian-vector product, ground state by
!! the LOBPCG method, dynamical Green's function by the shifted COCG/BiCG
!! method of Komega) called step by step from C, Python, etc.
!!
!! All the routines are INTEGER functions with BIND(C) (prototypes in
!! shiftk.h); they return 0 or a positive error code:
!!
!! - 1 : The input file (namelists) can not be opened or read.
!! - 2 : The Hamiltonian file can not be opened or read.
!! - 3 : The file of the right hand side vector can not be opened or read,
!!       or its dimension differs from that of the Hamiltonian.
!! - 4 : The restart files (output/TriDiagComp.dat, output/ResVec.dat*)
!!       can not be opened or read.
!! - 5 : Invalid argument or parameter.
!! - 6 : Wrong order of the calls
!!       (e.g. shiftk_init is called twice without shiftk_finalize).
!! - 7 : Not available with this number of processes.
!! - 8 : An output file can not be opened or written.
!! - 9 : The memory can not be allocated.
!!
!! The state is kept in modules: only one calculation at a time.
!! With MPI (the calling program has called MPI_INIT) an error aborts
!! the job (MPI_ABORT) as ShiftK.out always did, instead of returning.
!
MODULE shiftk_lib
  !
  USE ISO_C_BINDING
  !
  IMPLICIT NONE
  !
  PRIVATE
  !
  PUBLIC shiftk_run_file, &
  &      shiftk_init, shiftk_finalize, shiftk_run, shiftk_setup, shiftk_solve, &
  &      shiftk_set_ham_file, shiftk_set_ham_chain, shiftk_set_cg, &
  &      shiftk_set_rhs_file, shiftk_set_rhs_ground, shiftk_set_rhs, &
  &      shiftk_green, shiftk_ham_prod, shiftk_energy_range, &
  &      shiftk_get_info, shiftk_get_rhs, shiftk_get_z
  !
  INTEGER,PARAMETER :: logunit = 60 !< Unit of the log file of shiftk_init
  !
CONTAINS
!
!> Copy a C string to a Fortran string (ierr = 5 if it does not fit)
!
SUBROUTINE c2f(cstr, fstr, ierr)
  !
  CHARACTER(KIND=C_CHAR),INTENT(IN) :: cstr(*) !< [in] Null-terminated string
  CHARACTER(256),INTENT(OUT) :: fstr !< [out] Blank-padded string
  INTEGER,INTENT(OUT) :: ierr !< [out] 0 or 5
  !
  INTEGER :: ii
  !
  fstr = ""
  ierr = 0
  DO ii = 1, 256
     IF(cstr(ii) == C_NULL_CHAR) RETURN
     fstr(ii:ii) = cstr(ii)
  END DO
  ierr = 5
  !
END SUBROUTINE c2f
!
!> Flush the messages (they are mixed with the output of the caller)
!
SUBROUTINE flush_out()
  !
  USE shiftk_vals, ONLY : stdout, ios_msg
  !
  FLUSH(stdout, IOSTAT = ios_msg)
  FLUSH(6, IOSTAT = ios_msg)
  !
END SUBROUTINE flush_out
!
!> Reset the state at the beginning of a calculation
!
SUBROUTINE reset_state()
  !
  USE shiftk_vals, ONLY : ierr_shiftk, lactive, lham, lcg, lrhs, ldyn, lerange, lfiles, lrhsgen, &
  &                       inham, invec, calctype, outrestart, nomega, e_res
  USE shiftk_io, ONLY : shiftk_env
  !
  ierr_shiftk = 0
  e_res(1:2) = 0d0
  CALL shiftk_env()
  lactive = .TRUE.
  lham = .FALSE.
  lcg = .FALSE.
  lrhs = .FALSE.
  ldyn = .FALSE.
  lerange = .FALSE.
  lrhsgen = .FALSE.
  lfiles = .TRUE.
  inham = ""
  invec = ""
  calctype = "normal"
  outrestart = .FALSE.
  nomega = 0
  !
END SUBROUTINE reset_state
!
!> Release everything
!
SUBROUTINE free_state()
  !
  USE shiftk_vals, ONLY : lactive, lham, lcg, lrhs, ldyn, lerange, rhs, alpha, beta, r_l_save, &
  &                       inpunit, stdout, ios_msg
  USE ham_prod_mod, ONLY : finalize_ham
  USE dyn_mod, ONLY : dyn_free
  !
  LOGICAL :: lopen
  !
  CALL finalize_ham()
  CALL dyn_free()
  IF(ALLOCATED(rhs)) DEALLOCATE(rhs)
  IF(ALLOCATED(alpha)) DEALLOCATE(alpha)
  IF(ALLOCATED(beta)) DEALLOCATE(beta)
  IF(ALLOCATED(r_l_save)) DEALLOCATE(r_l_save)
  !
  INQUIRE(inpunit, opened = lopen)
  IF(lopen) CLOSE(inpunit, IOSTAT = ios_msg)
  !
  IF(stdout == logunit) THEN
     CLOSE(logunit, IOSTAT = ios_msg)
     stdout = 6
  END IF
  !
  lactive = .FALSE.
  lham = .FALSE.
  lcg = .FALSE.
  lrhs = .FALSE.
  ldyn = .FALSE.
  lerange = .FALSE.
  !
END SUBROUTINE free_state
!
!> Default parameters of the iteration if shiftk_set_cg was not called
!
SUBROUTINE default_cg()
  !
  USE shiftk_vals, ONLY : lcg, maxloops, ndim
  USE shiftk_io, ONLY : setup_parameter_cg
  !
  IF(lcg) RETURN
  maxloops = ndim
  CALL setup_parameter_cg(8)
  lcg = .TRUE.
  !
END SUBROUTINE default_cg
!
!> Read the namelists of the opened input file up to DYN
!! and set the Hamiltonian and the right hand side vector
!
SUBROUTINE setup_from_input()
  !
  USE shiftk_vals, ONLY : ierr_shiftk, inham, invec, lham, lcg, lrhs, ldyn, lerange
  USE shiftk_io, ONLY : input_filename, input_hamiltonian, input_rhs_vector, &
  &                     input_parameter_cg, input_parameter_dyn, input_parameter_ham
  USE lobpcg_mod, ONLY : lobpcg_driver
  USE ham_prod_mod, ONLY : onthefly_init
#if defined(DEBUG)
  USE ham_prod_mod, ONLY : print_ham
#endif
  !
  CALL input_filename()
  IF(ierr_shiftk /= 0) RETURN
  !
  ! Initialize hamiltonian
  !
  IF(inham == "") THEN
     CALL input_parameter_ham()
     IF(ierr_shiftk /= 0) RETURN
     CALL onthefly_init()
     IF(ierr_shiftk /= 0) RETURN
#if defined(DEBUG)
     CALL print_ham()
#endif
  ELSE
     CALL input_hamiltonian()
     IF(ierr_shiftk /= 0) RETURN
  END IF
  lham = .TRUE.
  !
  CALL input_parameter_cg()
  IF(ierr_shiftk /= 0) RETURN
  lcg = .TRUE.
  !
  ! Initialize Right Hand Side Vector
  !
  IF(invec == "") THEN
     CALL lobpcg_driver()
     IF(ierr_shiftk /= 0) RETURN
     lerange = .TRUE.
  ELSE
     CALL input_rhs_vector()
     IF(ierr_shiftk /= 0) RETURN
  END IF
  lrhs = .TRUE.
  !
  ! Calculation of the Dynamical Green's function
  !
  CALL input_parameter_dyn()
  IF(ierr_shiftk /= 0) RETURN
  ldyn = .TRUE.
  !
END SUBROUTINE setup_from_input
!
!> The whole calculation of ShiftK.out for an input file (Fortran string).
!! MPI_INIT and MPI_FINALIZE are left to the caller.
!
FUNCTION shiftk_run_file(fname) RESULT(ierr)
  !
  USE shiftk_vals, ONLY : ierr_shiftk, lactive
  USE shiftk_io, ONLY : make_output_dir, open_input, print_env
  USE dyn_mod, ONLY : dyn
  !
  CHARACTER(*),INTENT(IN) :: fname !< [in] Name of the input file
  INTEGER :: ierr !< 0 or the error code
  !
  IF(lactive) THEN
     ierr = 6
     RETURN
  END IF
  !
  CALL reset_state()
  CALL make_output_dir()
  CALL open_input(fname)
  IF(ierr_shiftk == 0) THEN
     CALL print_env()
     CALL setup_from_input()
  END IF
  IF(ierr_shiftk == 0) CALL dyn()
  !
  ierr = ierr_shiftk
  CALL flush_out()
  CALL free_state()
  !
END FUNCTION shiftk_run_file
!
!> The whole calculation of ShiftK.out for an input file
!
FUNCTION shiftk_run(fname) RESULT(ierr) BIND(C, NAME='shiftk_run')
  !
  CHARACTER(KIND=C_CHAR),INTENT(IN) :: fname(*) !< [in] Name of the input file
  INTEGER(C_INT) :: ierr !< 0 or the error code
  !
  CHARACTER(256) :: fname_f
  INTEGER :: ierr0
  !
  CALL c2f(fname, fname_f, ierr0)
  IF(ierr0 == 0) ierr0 = shiftk_run_file(TRIM(fname_f))
  ierr = ierr0
  !
END FUNCTION shiftk_run
!
!> Start a calculation.
!
FUNCTION shiftk_init(logfile) RESULT(ierr) BIND(C, NAME='shiftk_init')
  !
  USE shiftk_vals, ONLY : lactive, stdout, myrank
  USE shiftk_io, ONLY : print_env
  !
  CHARACTER(KIND=C_CHAR),INTENT(IN) :: logfile(*)
  !< [in] The messages are written to this file; to the standard output if it is empty
  INTEGER(C_INT) :: ierr !< 0 or the error code
  !
  CHARACTER(256) :: logfile_f
  INTEGER :: ierr0
  !
  IF(lactive) THEN
     ierr = 6
     RETURN
  END IF
  !
  CALL c2f(logfile, logfile_f, ierr0)
  IF(ierr0 /= 0) THEN
     ierr = ierr0
     RETURN
  END IF
  !
  CALL reset_state()
  !
  IF(logfile_f /= "" .AND. myrank == 0) THEN
     OPEN(logunit, file = TRIM(logfile_f), iostat = ierr0)
     IF(ierr0 /= 0) THEN
        CALL free_state()
        ierr = 8
        RETURN
     END IF
     stdout = logunit
  END IF
  !
  CALL print_env()
  CALL flush_out()
  ierr = 0
  !
END FUNCTION shiftk_init
!
!> Finish the calculation and release the memory
!
FUNCTION shiftk_finalize() RESULT(ierr) BIND(C, NAME='shiftk_finalize')
  !
  USE shiftk_vals, ONLY : lactive
  !
  INTEGER(C_INT) :: ierr !< 0
  !
  IF(lactive) THEN
     CALL flush_out()
     CALL free_state()
  END IF
  ierr = 0
  !
END FUNCTION shiftk_finalize
!
!> Read an input file of ShiftK.out: the Hamiltonian, the right hand side
!! vector and the parameters (namelist FILENAME, HAM, CG, DYN) are set.
!
FUNCTION shiftk_setup(fname) RESULT(ierr) BIND(C, NAME='shiftk_setup')
  !
  USE shiftk_vals, ONLY : ierr_shiftk, lactive, lham, lcg, lrhs, inpunit, ios_msg
  USE shiftk_io, ONLY : open_input
  !
  CHARACTER(KIND=C_CHAR),INTENT(IN) :: fname(*) !< [in] Name of the input file
  INTEGER(C_INT) :: ierr !< 0 or the error code
  !
  CHARACTER(256) :: fname_f
  INTEGER :: ierr0
  LOGICAL :: lopen
  !
  IF((.NOT. lactive) .OR. lham .OR. lcg .OR. lrhs) THEN
     ierr = 6
     RETURN
  END IF
  !
  CALL c2f(fname, fname_f, ierr0)
  IF(ierr0 /= 0) THEN
     ierr = ierr0
     RETURN
  END IF
  !
  ierr_shiftk = 0
  CALL open_input(TRIM(fname_f))
  IF(ierr_shiftk == 0) CALL setup_from_input()
  !
  INQUIRE(inpunit, opened = lopen)
  IF(lopen) CLOSE(inpunit, IOSTAT = ios_msg)
  !
  ierr = ierr_shiftk
  CALL flush_out()
  !
END FUNCTION shiftk_setup
!
!> Compute the Green's function at the frequencies of the input file
!! (shiftk_setup) and write the files as ShiftK.out does:
!! output/dynamicalG.dat, residual.dat and, with outrestart, the restart files.
!
FUNCTION shiftk_solve() RESULT(ierr) BIND(C, NAME='shiftk_solve')
  !
  USE shiftk_vals, ONLY : ierr_shiftk, lactive, ldyn, lfiles
  USE dyn_mod, ONLY : dyn
  !
  INTEGER(C_INT) :: ierr !< 0 or the error code
  !
  IF(.NOT. (lactive .AND. ldyn)) THEN
     ierr = 6
     RETURN
  END IF
  !
  ierr_shiftk = 0
  lfiles = .TRUE.
  CALL dyn()
  ldyn = .FALSE.
  !
  ierr = ierr_shiftk
  CALL flush_out()
  !
END FUNCTION shiftk_solve
!
!> Set the Hamiltonian from a file (the format of ShiftK.out)
!
FUNCTION shiftk_set_ham_file(fname) RESULT(ierr) BIND(C, NAME='shiftk_set_ham_file')
  !
  USE shiftk_vals, ONLY : ierr_shiftk, lactive, lham, inham
  USE shiftk_io, ONLY : input_hamiltonian
  !
  CHARACTER(KIND=C_CHAR),INTENT(IN) :: fname(*) !< [in] Name of the file
  INTEGER(C_INT) :: ierr !< 0 or the error code
  !
  CHARACTER(256) :: fname_f
  INTEGER :: ierr0
  !
  IF((.NOT. lactive) .OR. lham) THEN
     ierr = 6
     RETURN
  END IF
  !
  CALL c2f(fname, fname_f, ierr0)
  IF(ierr0 == 0 .AND. fname_f == "") ierr0 = 5
  IF(ierr0 /= 0) THEN
     ierr = ierr0
     RETURN
  END IF
  !
  ierr_shiftk = 0
  inham = fname_f
  CALL input_hamiltonian()
  IF(ierr_shiftk == 0) THEN
     lham = .TRUE.
  ELSE
     inham = ""
  END IF
  !
  ierr = ierr_shiftk
  CALL flush_out()
  !
END FUNCTION shiftk_set_ham_file
!
!> Set the Hamiltonian of the spin chain of ShiftK.out (namelist HAM);
!! the matrix is not stored.
!
FUNCTION shiftk_set_ham_chain(nsite0, Jx0, Jy0, Jz0, Dz0) RESULT(ierr) &
& BIND(C, NAME='shiftk_set_ham_chain')
  !
  USE shiftk_vals, ONLY : ierr_shiftk, lactive, lham, inham
  USE shiftk_io, ONLY : setup_parameter_ham
  USE ham_vals, ONLY : Jx, Jy, Jz, Dz, nsite
  USE ham_prod_mod, ONLY : onthefly_init
  !
  INTEGER(C_INT),INTENT(IN) :: nsite0 !< [in] Number of sites
  REAL(C_DOUBLE),INTENT(IN) :: Jx0, Jy0, Jz0 !< [in] Heisenberg exchange couplings
  REAL(C_DOUBLE),INTENT(IN) :: Dz0 !< [in] Dzyaloshinskii-Moriya interaction
  INTEGER(C_INT) :: ierr !< 0 or the error code
  !
  IF((.NOT. lactive) .OR. lham) THEN
     ierr = 6
     RETURN
  END IF
  !
  ierr_shiftk = 0
  inham = ""
  nsite = nsite0
  Jx = Jx0
  Jy = Jy0
  Jz = Jz0
  Dz = Dz0
  CALL setup_parameter_ham()
  IF(ierr_shiftk == 0) CALL onthefly_init()
  IF(ierr_shiftk == 0) lham = .TRUE.
  !
  ierr = ierr_shiftk
  CALL flush_out()
  !
END FUNCTION shiftk_set_ham_chain
!
!> Set the parameters of the iterations (namelist CG)
!
FUNCTION shiftk_set_cg(maxloops0, convfactor) RESULT(ierr) BIND(C, NAME='shiftk_set_cg')
  !
  USE shiftk_vals, ONLY : lactive, lham, lcg, maxloops, ndim, lerange
  USE shiftk_io, ONLY : setup_parameter_cg
  !
  INTEGER(C_INT),INTENT(IN) :: maxloops0
  !< [in] Maximum number of iterations; the dimension if it is not positive
  INTEGER(C_INT),INTENT(IN) :: convfactor !< [in] The threshold is 10^{-convfactor}
  INTEGER(C_INT) :: ierr !< 0 or the error code
  !
  IF(.NOT. (lactive .AND. lham)) THEN
     ierr = 6
     RETURN
  END IF
  !
  IF(convfactor < 0 .OR. convfactor > 300) THEN
     ierr = 5
     RETURN
  END IF
  !
  maxloops = maxloops0
  IF(maxloops0 <= 0) maxloops = ndim
  CALL setup_parameter_cg(INT(convfactor))
  lcg = .TRUE.
  !
  ! The energy range was computed with the old parameters
  ! (shiftk_energy_range computes it again)
  !
  lerange = .FALSE.
  ierr = 0
  CALL flush_out()
  !
END FUNCTION shiftk_set_cg
!
!> Read the right hand side vector from a file (the format of ShiftK.out)
!
FUNCTION shiftk_set_rhs_file(fname) RESULT(ierr) BIND(C, NAME='shiftk_set_rhs_file')
  !
  USE shiftk_vals, ONLY : ierr_shiftk, lactive, lham, lrhs, invec
  USE shiftk_io, ONLY : input_rhs_vector
  !
  CHARACTER(KIND=C_CHAR),INTENT(IN) :: fname(*) !< [in] Name of the file
  INTEGER(C_INT) :: ierr !< 0 or the error code
  !
  CHARACTER(256) :: fname_f, invec_in
  INTEGER :: ierr0
  REAL(8) :: e_min0, e_max0
  !
  IF(.NOT. (lactive .AND. lham)) THEN
     ierr = 6
     RETURN
  END IF
  !
  CALL c2f(fname, fname_f, ierr0)
  IF(ierr0 == 0 .AND. fname_f == "") ierr0 = 5
  IF(ierr0 /= 0) THEN
     ierr = ierr0
     RETURN
  END IF
  !
  ! A vector which is set already is kept if the file can not be read
  ! (input_rhs_vector replaces it only by a complete vector)
  !
  ierr_shiftk = 0
  invec_in = invec
  invec = fname_f
  CALL keep_range(e_min0, e_max0, .FALSE.)
  CALL input_rhs_vector()
  CALL keep_range(e_min0, e_max0, .TRUE.)
  IF(ierr_shiftk == 0) THEN
     lrhs = .TRUE.
  ELSE
     invec = invec_in
  END IF
  !
  ierr = ierr_shiftk
  CALL flush_out()
  !
END FUNCTION shiftk_set_rhs_file
!
!> Save (lback = .FALSE.) or put back (.TRUE.) the energy range when it
!! is that of the Hamiltonian: the reading of a vector resets it to (0, 1).
!
SUBROUTINE keep_range(e_min0, e_max0, lback)
  !
  USE shiftk_vals, ONLY : e_min, e_max, lerange
  !
  REAL(8),INTENT(INOUT) :: e_min0, e_max0 !< [inout] Saved values
  LOGICAL,INTENT(IN) :: lback !< [in] Direction
  !
  IF(lback) THEN
     IF(lerange) THEN
        e_min = e_min0
        e_max = e_max0
     END IF
  ELSE
     e_min0 = e_min
     e_max0 = e_max
  END IF
  !
END SUBROUTINE keep_range
!
!> Compute the ground state with the LOBPCG method and set the right hand
!! side vector as ShiftK.out does (S_z of the first site applied to it)
!
FUNCTION shiftk_set_rhs_ground() RESULT(ierr) BIND(C, NAME='shiftk_set_rhs_ground')
  !
  USE shiftk_vals, ONLY : ierr_shiftk, lactive, lham, lrhs, lerange, invec
  USE lobpcg_mod, ONLY : lobpcg_driver
  !
  INTEGER(C_INT) :: ierr !< 0 or the error code
  !
  IF(.NOT. (lactive .AND. lham)) THEN
     ierr = 6
     RETURN
  END IF
  !
  CALL default_cg()
  ierr_shiftk = 0
  CALL lobpcg_driver()
  IF(ierr_shiftk == 0) THEN
     invec = ""
     lerange = .TRUE.
     lrhs = .TRUE.
  END IF
  ierr = ierr_shiftk
  CALL flush_out()
  !
END FUNCTION shiftk_set_rhs_ground
!
!> Set the right hand side vector from an array
!
FUNCTION shiftk_set_rhs(vec) RESULT(ierr) BIND(C, NAME='shiftk_set_rhs')
  !
  USE shiftk_vals, ONLY : ierr_shiftk, lactive, lham, lrhs, rhs, ndim, e_min, e_max, lerange, lrhsgen, &
  &                       shiftk_alloc_fail
  !
  COMPLEX(C_DOUBLE_COMPLEX),INTENT(IN) :: vec(*) !< [in] (ndim) Vector
  INTEGER(C_INT) :: ierr !< 0 or the error code
  !
  INTEGER :: ierr0
  !
  IF(.NOT. (lactive .AND. lham)) THEN
     ierr = 6
     RETURN
  END IF
  !
  ! A vector which is set already keeps its storage
  !
  IF(.NOT. ALLOCATED(rhs)) THEN
     ALLOCATE(rhs(ndim), STAT = ierr0)
     IF(ierr0 /= 0) THEN
        ierr_shiftk = 0
        CALL shiftk_alloc_fail("the right hand side vector")
        ierr = ierr_shiftk
        CALL flush_out()
        RETURN
     END IF
  END IF
  rhs(1:ndim) = vec(1:ndim)
  lrhsgen = .FALSE.
  IF(.NOT. lerange) THEN
     e_min = 0d0
     e_max = 1d0
  END IF
  lrhs = .TRUE.
  ierr = 0
  !
END FUNCTION shiftk_set_rhs
!
!> Green's function G(z) = <rhs|(z - H)^{-1}|rhs> at given frequencies
!! with the shifted COCG (real symmetric Hamiltonian) or BiCG method.
!! No output file is written, except for the restart files with outrestart0.
!
FUNCTION shiftk_green(nz, z0, mode, outrestart0, g, status) RESULT(ierr) &
& BIND(C, NAME='shiftk_green')
  !
  USE shiftk_vals, ONLY : ierr_shiftk, lactive, lham, lrhs, ldyn, lfiles, &
  &                       nomega, z, calctype, outrestart, x_l, shiftk_alloc_fail
  USE dyn_mod, ONLY : dyn_solve, dyn_free
  !
  INTEGER(C_INT),INTENT(IN) :: nz !< [in] Number of frequencies
  COMPLEX(C_DOUBLE_COMPLEX),INTENT(IN) :: z0(*) !< [in] (nz) Frequencies
  INTEGER(C_INT),INTENT(IN) :: mode
  !< [in] 0: from scratch ("normal"), 1: continue the iteration of the
  !! restart files ("restart"), 2: no iteration, from the coefficients of
  !! output/TriDiagComp.dat ("recalc")
  INTEGER(C_INT),INTENT(IN) :: outrestart0
  !< [in] Not 0: write the restart files in output/ (mode 0 and 1)
  COMPLEX(C_DOUBLE_COMPLEX),INTENT(OUT) :: g(*) !< [out] (nz) Green's function
  INTEGER(C_INT),INTENT(OUT) :: status(3)
  !< [out] status of Komega: status(2) = 0 if converged; ABS(status(1)) is
  !! the number of iterations
  INTEGER(C_INT) :: ierr !< 0 or the error code
  !
  INTEGER :: status0(3), ierr0, nomega_in
  LOGICAL :: outrestart_in
  CHARACTER(256) :: calctype_in
  COMPLEX(8),ALLOCATABLE :: z_in(:) ! Frequencies of the input file (shiftk_setup)
  !
  status(1:3) = 0
  !
  IF(.NOT. (lactive .AND. lham .AND. lrhs)) THEN
     ierr = 6
     RETURN
  END IF
  !
  IF(nz < 1 .OR. mode < 0 .OR. mode > 2) THEN
     ierr = 5
     RETURN
  END IF
  !
  CALL default_cg()
  !
  ! The frequencies and the parameters of the input file (shiftk_setup)
  ! are put back at the end: shiftk_solve and shiftk_get_z remain usable.
  !
  ierr_shiftk = 0
  nomega_in = nomega
  calctype_in = calctype
  outrestart_in = outrestart
  IF(ldyn) CALL MOVE_ALLOC(z, z_in)
  IF(ALLOCATED(z)) DEALLOCATE(z)
  ALLOCATE(z(nz), STAT = ierr0)
  IF(ierr0 /= 0) THEN
     IF(ldyn) CALL MOVE_ALLOC(z_in, z)
     CALL shiftk_alloc_fail("the frequencies")
     ierr = ierr_shiftk
     CALL flush_out()
     RETURN
  END IF
  nomega = nz
  z(1:nomega) = z0(1:nomega)
  !
  IF(mode == 0) THEN
     calctype = "normal"
  ELSE IF(mode == 1) THEN
     calctype = "restart"
  ELSE
     calctype = "recalc"
  END IF
  outrestart = (outrestart0 /= 0)
  !
  lfiles = .FALSE.
  CALL dyn_solve(status0)
  lfiles = .TRUE.
  !
  IF(ierr_shiftk == 0) THEN
     g(1:nomega) = x_l(1,1:nomega)
     status(1:3) = status0(1:3)
  END IF
  CALL dyn_free()
  !
  nomega = nomega_in
  calctype = calctype_in
  outrestart = outrestart_in
  IF(ldyn) CALL MOVE_ALLOC(z_in, z)
  !
  ierr = ierr_shiftk
  CALL flush_out()
  !
END FUNCTION shiftk_green
!
!> Apply the Hamiltonian to a vector
!
FUNCTION shiftk_ham_prod(veci, veco) RESULT(ierr) BIND(C, NAME='shiftk_ham_prod')
  !
  USE shiftk_vals, ONLY : lactive, lham, ndim
  USE ham_prod_mod, ONLY : ham_prod
  !
  COMPLEX(C_DOUBLE_COMPLEX),INTENT(IN) :: veci(*) !< [in] (ndim) Vector
  COMPLEX(C_DOUBLE_COMPLEX),INTENT(OUT) :: veco(*) !< [out] (ndim) H * veci
  INTEGER(C_INT) :: ierr !< 0 or the error code
  !
  IF(.NOT. (lactive .AND. lham)) THEN
     ierr = 6
     RETURN
  END IF
  !
  CALL ham_prod(veci(1:ndim), veco(1:ndim))
  ierr = 0
  !
END FUNCTION shiftk_ham_prod
!
!> Estimates of the smallest and the largest eigenvalue of the Hamiltonian
!! (LOBPCG method; computed again after shiftk_set_cg and while not converged).
!! They are Rayleigh quotients, i.e. they are inside the spectrum, and the
!! iteration is limited by maxloops: the residual norm and the flag tell
!! whether they can be used as the bounds of the spectrum.
!
FUNCTION shiftk_energy_range(e_min0, e_max0, res0, converged) RESULT(ierr) &
& BIND(C, NAME='shiftk_energy_range')
  !
  USE shiftk_vals, ONLY : ierr_shiftk, lactive, lham, lerange, e_min, e_max, e_res, threshold
  USE lobpcg_mod, ONLY : lobpcg_range
  !
  REAL(C_DOUBLE),INTENT(OUT) :: e_min0 !< [out] Estimate of the smallest eigenvalue
  REAL(C_DOUBLE),INTENT(OUT) :: e_max0 !< [out] Estimate of the largest eigenvalue
  REAL(C_DOUBLE),INTENT(OUT) :: res0
  !< [out] The larger of the residual norms |H x - e x| of the two (normalized) vectors
  INTEGER(C_INT),INTENT(OUT) :: converged
  !< [out] 1: both residual norms are below the threshold of shiftk_set_cg, 0: not
  INTEGER(C_INT) :: ierr !< 0 or the error code
  !
  e_min0 = 0d0
  e_max0 = 0d0
  res0 = 0d0
  converged = 0
  !
  IF(.NOT. (lactive .AND. lham)) THEN
     ierr = 6
     RETURN
  END IF
  !
  ! A range which is not converged is not kept: it is computed again,
  ! e.g. after shiftk_set_cg has raised maxloops.
  !
  IF(lerange) THEN
     IF(.NOT. (MAXVAL(e_res(1:2)) < threshold)) lerange = .FALSE.
  END IF
  IF(.NOT. lerange) THEN
     CALL default_cg()
     ierr_shiftk = 0
     CALL lobpcg_range()
     IF(ierr_shiftk /= 0) THEN
        ierr = ierr_shiftk
        CALL flush_out()
        RETURN
     END IF
     lerange = .TRUE.
  END IF
  !
  e_min0 = e_min
  e_max0 = e_max
  res0 = MAXVAL(e_res(1:2))
  IF(res0 < threshold) converged = 1
  ierr = 0
  CALL flush_out()
  !
END FUNCTION shiftk_energy_range
!
!> Dimension and parameters of the calculation
!
FUNCTION shiftk_get_info(ndim0, lbicg0, nomega0, maxloops0, threshold0) RESULT(ierr) &
& BIND(C, NAME='shiftk_get_info')
  !
  USE shiftk_vals, ONLY : lactive, lham, lcg, ldyn, ndim, lBiCG, nomega, maxloops, threshold
  !
  INTEGER(C_INT),INTENT(OUT) :: ndim0 !< [out] Dimension of the vectors (of this process)
  INTEGER(C_INT),INTENT(OUT) :: lbicg0 !< [out] 1: BiCG (complex Hamiltonian), 0: COCG
  INTEGER(C_INT),INTENT(OUT) :: nomega0 !< [out] Number of frequencies of the input file, or 0
  INTEGER(C_INT),INTENT(OUT) :: maxloops0 !< [out] Maximum number of iterations, or 0 if not set
  REAL(C_DOUBLE),INTENT(OUT) :: threshold0 !< [out] Convergence threshold, or 0 if not set
  INTEGER(C_INT) :: ierr !< 0 or the error code
  !
  ndim0 = 0
  lbicg0 = 0
  nomega0 = 0
  maxloops0 = 0
  threshold0 = 0d0
  !
  IF(.NOT. (lactive .AND. lham)) THEN
     ierr = 6
     RETURN
  END IF
  !
  ndim0 = ndim
  IF(lBiCG) lbicg0 = 1
  IF(ldyn) nomega0 = nomega
  IF(lcg) THEN
     maxloops0 = maxloops
     threshold0 = threshold
  END IF
  ierr = 0
  !
END FUNCTION shiftk_get_info
!
!> Copy the right hand side vector
!
FUNCTION shiftk_get_rhs(vec) RESULT(ierr) BIND(C, NAME='shiftk_get_rhs')
  !
  USE shiftk_vals, ONLY : lactive, lrhs, rhs, ndim
  !
  COMPLEX(C_DOUBLE_COMPLEX),INTENT(OUT) :: vec(*) !< [out] (ndim) Vector
  INTEGER(C_INT) :: ierr !< 0 or the error code
  !
  IF(.NOT. (lactive .AND. lrhs)) THEN
     ierr = 6
     RETURN
  END IF
  !
  vec(1:ndim) = rhs(1:ndim)
  ierr = 0
  !
END FUNCTION shiftk_get_rhs
!
!> Copy the frequencies of the input file (after shiftk_setup, before shiftk_solve)
!
FUNCTION shiftk_get_z(z0) RESULT(ierr) BIND(C, NAME='shiftk_get_z')
  !
  USE shiftk_vals, ONLY : lactive, ldyn, z, nomega
  !
  COMPLEX(C_DOUBLE_COMPLEX),INTENT(OUT) :: z0(*) !< [out] (nomega) Frequencies
  INTEGER(C_INT) :: ierr !< 0 or the error code
  !
  IF(.NOT. (lactive .AND. ldyn)) THEN
     ierr = 6
     RETURN
  END IF
  !
  z0(1:nomega) = z(1:nomega)
  ierr = 0
  !
END FUNCTION shiftk_get_z
!
END MODULE shiftk_lib
