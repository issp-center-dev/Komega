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
! Foundation, Inc., 51 Franklin Street, Fifth Floor, Boston, MA  02110-1301  USA
!
! For more details, See `COPYING.LESSER' in the root directory of this library.
!
! NOT part of the library and never built by make. check_configure_zdot.sh
! puts these two routines in front of the BLAS to imitate a library whose
! zdotc and zdotu return through registers but with a wrong real part (as
! OpenBLAS 0.3.26 of Ubuntu 24.04 does on aarch64 with its kernel armv8sve), and
! checks that configure then selects -D__NO_ZDOT. The imaginary part and the
! result for purely real first elements are correct, so the test of the
! calling convention in configure still passes.
!
COMPLEX(8) FUNCTION zdotc(n, zx, incx, zy, incy)
  INTEGER :: n, incx, incy, i
  COMPLEX(8) :: zx(*), zy(*), s
  s = (0d0, 0d0)
  DO i = 1, n
    s = s + conjg(zx(1+(i-1)*incx)) * zy(1+(i-1)*incy)
  END DO
  zdotc = cmplx(dble(s) - 2d0 * aimag(zx(1)) * aimag(zy(1)), aimag(s), 8)
END FUNCTION zdotc
COMPLEX(8) FUNCTION zdotu(n, zx, incx, zy, incy)
  INTEGER :: n, incx, incy, i
  COMPLEX(8) :: zx(*), zy(*), s
  s = (0d0, 0d0)
  DO i = 1, n
    s = s + zx(1+(i-1)*incx) * zy(1+(i-1)*incy)
  END DO
  zdotu = cmplx(dble(s) + 2d0 * aimag(zx(1)) * aimag(zy(1)), aimag(s), 8)
END FUNCTION zdotu
