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
! handle_roundtrip.F90 - an opaque handle for C made of a Fortran derived type
! with allocatable components: C_LOC of a pointer-allocated object, back with
! C_F_POINTER, released with DEALLOCATE (design note "State of the solvers").
! Not part of the library.
MODULE h
  USE ISO_C_BINDING
  IMPLICIT NONE
  TYPE state
     INTEGER :: n = 0
     COMPLEX(8),ALLOCATABLE :: v(:)
  END TYPE state
CONTAINS
  FUNCTION h_create(n) RESULT(p) BIND(C)
    INTEGER(C_INT),VALUE :: n
    TYPE(C_PTR) :: p
    TYPE(state),POINTER :: s
    INTEGER :: ierr
    p = C_NULL_PTR
    ALLOCATE(s, STAT=ierr); IF(ierr /= 0) RETURN
    ALLOCATE(s%v(n), STAT=ierr)
    IF(ierr /= 0) THEN; DEALLOCATE(s); RETURN; END IF
    s%n = n; s%v = n
    p = C_LOC(s)
  END FUNCTION h_create
  FUNCTION h_sum(p) RESULT(x) BIND(C)
    TYPE(C_PTR),VALUE :: p
    REAL(C_DOUBLE) :: x
    TYPE(state),POINTER :: s
    CALL C_F_POINTER(p, s)
    x = DBLE(SUM(s%v))
  END FUNCTION h_sum
  SUBROUTINE h_destroy(p) BIND(C)
    TYPE(C_PTR),VALUE :: p
    TYPE(state),POINTER :: s
    IF(.NOT. C_ASSOCIATED(p)) RETURN
    CALL C_F_POINTER(p, s)
    DEALLOCATE(s)
  END SUBROUTINE h_destroy
END MODULE h
