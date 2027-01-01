#                                               -*- Autoconf -*-
# Process this file with autoconf to produce a configure script.

AC_PREREQ([2.69])
AC_INIT([komega], [3.0.0], [mkawamura@issp.u-tokyo.ac.jp])
AC_CONFIG_AUX_DIR([config])
AM_INIT_AUTOMAKE([-Wall -Werror foreign])
AC_CONFIG_HEADERS([config.h])

echo ""
echo "  Check compiler"
echo ""
AC_PROG_F77
AC_ARG_WITH(mpi, [AS_HELP_STRING([--with-mpi],
                                 [compile with MPI (parallelization) support.
                                  If none is found, MPI is not used. Default: no])],,
            [with_mpi=no])
if test x"$with_mpi" != xno; then
  AX_PROG_FC_MPI(,[FCFLAGS="$FCFLAGS -D__MPI"],[
    AC_MSG_FAILURE([MPI compiler requested, but couldn't use MPI.])
    ])
else
  AC_PROG_FC
fi
echo ""
echo "  Check OpenMP"
echo ""
AC_ARG_WITH(openmp, [AS_HELP_STRING([--with-openmp],
                                 [compile with OpenMP (parallelization) support.
                                  If none is found, OpenMP is not used. Default: yes])],,
            [with_openmp=yes])
if test x"$with_openmp" != xno; then
  AX_OPENMP([FCFLAGS="$FCFLAGS $OPENMP_CFLAGS"],[
      AC_MSG_WARN([OpenMP requested, but couldn't use OpenMP.])
  ])
fi
echo ""
echo "  Check fortran module"
echo ""
# Find out how to add to the Fortran include path.
AX_F90_MODULE_FLAG
# The module flag may be "-I " or so, and some make implementations
# swallow trailing space in variable settings, so we employ a little
# trick.
AC_SUBST([empty], [""])
AC_SUBST([FC_MODINC], [$ax_cv_f90_modflag'${empty}'])
# Find out the file name extensions of Fortran module files.
AX_F90_MODULE_EXTENSION
if test "x$ax_f90_modext" != xunknown; then
  FC_MODEXT=$ax_cv_f90_modext
else
  FC_MODEXT=$ax_cv_f90_modext
fi
AC_SUBST([FC_MODEXT])
echo ""
echo "  Check library generation"
echo ""
AM_PROG_AR
AC_PROG_LIBTOOL
echo ""
echo "  Check BLAS and LAPACK"
echo ""
AX_BLAS
AX_LAPACK
#
# Shread-safe
#
AC_ARG_ENABLE(threadsafe, [AS_HELP_STRING([--enable-threadsafe],
                                 [Thread-safe mode (experimental).])],,
                           [enable_threadsafe=no])
if test x"$enable_threadsafe" != xno; then
  FCFLAGS="$FCFLAGS -D__KOMEGA_THREAD"
fi
#
# zdotc and zdotu
#
# The reference (f2c/g77) BLAS returns a COMPLEX result through a hidden first
# pointer argument, whereas komega_math.F90 declares zdotc/zdotu as ordinary
# register-return COMPLEX(8) FUNCTIONs. Calling such a BLAS through that
# declaration crashes (observed on macOS/Accelerate). When --enable-zdot or
# --disable-zdot is given explicitly we honor it; otherwise we autodetect the
# BLAS complex-return ABI and fall back to Fortran intrinsics (-D__NO_ZDOT)
# whenever the BLAS zdotc does not use the register-return convention.
# zdotu shares the same complex-return convention as zdotc, so probing zdotc
# alone is sufficient for the convention.
#
# The convention is not all: a BLAS can return through registers and still
# return wrong numbers. OpenBLAS 0.3.26 as packaged for Ubuntu 24.04 on
# aarch64 does so with its kernel "armv8sve", which it selects at run time on
# some processors with SVE (the real part of zdotc and zdotu is wrong for
# every length; the test of the convention passes because its data are too
# simple), and the solvers with complex shifts then do not converge or
# give wrong results without any error. So the values of zdotc and zdotu are
# compared with sums written in Fortran for the lengths 1 to 67, and
# -D__NO_ZDOT is defined when they differ. With --enable-zdot the same
# comparison only gives a warning. Both tests run the BLAS kernel that is
# chosen on the machine where configure runs: a library that selects its
# kernel at run time (OPENBLAS_CORETYPE, another processor on the compute
# nodes) can still behave differently later; --disable-zdot is always safe for
# the calls of this library (not for what LAPACK calls internally).
#
m4_define([KOMEGA_ZDOT_VALUE_PROGRAM], [AC_LANG_SOURCE([[
      program conftest_zdotv
      implicit none
      integer, parameter :: nmax = 67
      complex(8) :: zx(nmax), zy(nmax), ec, eu, rc, ru
      complex(8) :: zdotc, zdotu
      real(8) :: sc
      integer :: i, n
      external zdotc, zdotu
      do i = 1, nmax
        zx(i) = cmplx(2d0 + dble(mod(3*i, 7)), 3d0 - dble(mod(i, 5)), 8)
        zy(i) = cmplx(5d0 - dble(mod(2*i, 9)), 7d0 + dble(mod(i, 4)), 8)
      end do
      do n = 1, nmax
        ec = (0d0, 0d0)
        eu = (0d0, 0d0)
        sc = 1d0
        do i = 1, n
          ec = ec + conjg(zx(i)) * zy(i)
          eu = eu + zx(i) * zy(i)
          sc = sc + abs(zx(i)) * abs(zy(i))
        end do
        rc = zdotc(n, zx, 1, zy, 1)
        ru = zdotu(n, zx, 1, zy, 1)
        if (.not. (abs(rc - ec) <= 1d-10 * sc)) stop 1
        if (.not. (abs(ru - eu) <= 1d-10 * sc)) stop 1
      end do
      stop 0
      end program conftest_zdotv
]])])
AC_ARG_ENABLE(zdot, [AS_HELP_STRING([--enable-zdot, --disable-zdot],
                           [Use (yes) or do not use (no) ZDOTC and ZDOTU from
                            BLAS. Default: use them if a test program gets
                            correct values from them.])],
                           [zdot_explicit=yes],
                           [zdot_explicit=no; enable_zdot=yes])
if test x"$zdot_explicit" = xyes; then
  if test x"$enable_zdot" != xyes; then
    FCFLAGS="$FCFLAGS -D__NO_ZDOT"
  else
    AC_LANG_PUSH([Fortran])
    ac_save_LIBS="$LIBS"
    LIBS="$LAPACK_LIBS $BLAS_LIBS $LIBS"
    AC_MSG_CHECKING([whether BLAS zdotc and zdotu return correct values])
    AC_RUN_IFELSE([KOMEGA_ZDOT_VALUE_PROGRAM],
      [zdot_value_ok=yes],
      [zdot_value_ok=no],
      [zdot_value_ok=cross])
    LIBS="$ac_save_LIBS"
    AC_LANG_POP([Fortran])
    if test x"$zdot_value_ok" = xyes; then
      AC_MSG_RESULT([yes])
    elif test x"$zdot_value_ok" = xcross; then
      AC_MSG_RESULT([not checked (cross-compiling)])
    else
      AC_MSG_RESULT([no])
      AC_MSG_WARN([the test program for BLAS zdotc/zdotu failed (wrong values,
                   or it could not be built or run), but --enable-zdot was
                   given: the BLAS routines are used as requested. If the
                   values are wrong, the solvers for complex vectors do not
                   converge or give wrong results with the same BLAS kernel
                   at run time. Omit --enable-zdot, or
                   pass --disable-zdot, to use DOT_PRODUCT instead.])
    fi
  fi
else
  AC_LANG_PUSH([Fortran])
  ac_save_LIBS="$LIBS"
  LIBS="$LAPACK_LIBS $BLAS_LIBS $LIBS"
  AC_MSG_CHECKING([whether BLAS zdotc uses the register-return ABI])
  AC_RUN_IFELSE([AC_LANG_SOURCE([[
      program conftest_zdotc
      implicit none
      complex(8) :: zx(2), zy(2), res
      complex(8) :: zdotc
      external zdotc
      zx(1) = (1d0, 0d0)
      zx(2) = (0d0, 1d0)
      zy(1) = (1d0, 0d0)
      zy(2) = (0d0, 1d0)
      res = zdotc(2, zx, 1, zy, 1)
      if (abs(dble(res) - 2d0) < 1d-8 .and. abs(aimag(res)) < 1d-8) then
        stop 0
      else
        stop 1
      end if
      end program conftest_zdotc
]])],
    [zdot_abi_ok=yes],
    [zdot_abi_ok=no],
    [zdot_abi_ok=cross])
  if test x"$zdot_abi_ok" = xyes; then
    AC_MSG_RESULT([yes])
    AC_MSG_CHECKING([whether BLAS zdotc and zdotu return correct values])
    AC_RUN_IFELSE([KOMEGA_ZDOT_VALUE_PROGRAM],
      [zdot_value_ok=yes],
      [zdot_value_ok=no],
      [zdot_value_ok=no])
  fi
  LIBS="$ac_save_LIBS"
  AC_LANG_POP([Fortran])
  if test x"$zdot_abi_ok" = xyes; then
    if test x"$zdot_value_ok" = xyes; then
      AC_MSG_RESULT([yes])
    else
      AC_MSG_RESULT([no])
      AC_MSG_WARN([BLAS zdotc/zdotu give wrong values; using DOT_PRODUCT
                   instead (-D__NO_ZDOT). Another kernel or another version of
                   the BLAS library may be correct.])
      FCFLAGS="$FCFLAGS -D__NO_ZDOT"
    fi
  elif test x"$zdot_abi_ok" = xcross; then
    AC_MSG_RESULT([assuming no (cross-compiling)])
    AC_MSG_WARN([cannot run a test program while cross-compiling; assuming the
                 BLAS zdotc/zdotu are unusable and defining -D__NO_ZDOT. Pass
                 --enable-zdot to force use of the BLAS routines.])
    FCFLAGS="$FCFLAGS -D__NO_ZDOT"
  else
    AC_MSG_RESULT([no])
    FCFLAGS="$FCFLAGS -D__NO_ZDOT"
  fi
fi
echo ""
echo "  Output files"
echo ""
AC_CONFIG_FILES([
Makefile
src/Makefile
test/Makefile
app/src/Makefile
])

AC_OUTPUT

echo ""
echo "  SUMMARY"
echo ""
echo "             FC = ${FC}"
echo "        FCFLAGS = ${FCFLAGS}"
echo "    LAPACK_LIBS = ${LAPACK_LIBS}"
echo "      BLAS_LIBS = ${BLAS_LIBS}"
echo ""
echo "  Configure done."
echo ""
