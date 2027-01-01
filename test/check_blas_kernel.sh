#!/bin/sh
#
# ISSP Math Library - A library for solving linear systems in materials science
# Copyright (C) 2016 Mitsuaki Kawamura
#
# "make check" on a machine whose BLAS may select, at run time, a kernel with
# wrong zdotc / zdotu (OpenBLAS 0.3.26 and 0.3.27, kernel armv8sve; issue #54).
# Used by the aarch64 job of the CI, and runnable by hand on such a machine.
#
#   sh test/check_blas_kernel.sh selected
#       In a configured and built tree (run it from the top directory).
#       * configure kept the BLAS routines: the whole suite once.
#       * configure chose -D__NO_ZDOT (or KOMEGA_BLAS_TWO_PASS=yes):
#           1. the Fortran and C tests with the kernel as selected, without
#              the Python tests. -D__NO_ZDOT guards the calls of Komega only;
#              NumPy and LAPACK of the same library stay wrong with a faulty
#              kernel, so the Python tests (NumPy references, ShiftK.out with
#              LOBPCG) can not pass there.  Log: check_selected.log
#           2. the whole suite with OPENBLAS_CORETYPE=ARMV8, the remedy of
#              the manual.  Log: check.log
#       The Python tests are required (KOMEGA_REQUIRE_PYTHON=1), and no test
#       may be skipped in the whole-suite run, a Python test case included.
#       Set KOMEGA_ALLOW_SKIP=1 to accept "SKIP" lines (a machine without
#       CMake, pkg-config, ...); a skipped Python test case stays an error.
#
#   sh test/check_blas_kernel.sh forced
#       The regression test of issue #54 on a real kernel, independent of the
#       kernel OpenBLAS would select: a fresh copy of the source tree is
#       configured (bare), built and checked (Fortran and C tests) with
#       OPENBLAS_CORETYPE=${KOMEGA_FORCE_CORE:-ARMV8SVE}.  Asserted: when one
#       complex inner product of that kernel is wrong, configure defines
#       -D__NO_ZDOT; the tests pass in either case.  (With a library in which
#       that kernel is right, e.g. OpenBLAS 0.3.28 or later, this is an
#       ordinary build and test with the forced kernel.)
#       It is skipped (exit status 0, a line "SKIP forced: ...") when
#         - the processor has no SVE (ARMV8SVE only: for another value of
#           KOMEGA_FORCE_CORE the caller must know that the processor can
#           run that kernel; a program that dies is reported as a failure),
#         - the BLAS does not return complex values in registers (Komega
#           does not call its zdotc then), or
#         - the BLAS does not report the forced kernel (not OpenBLAS, or
#           built without that kernel);
#       KOMEGA_REQUIRE_FORCED=1 makes a skip an error.
#       The copy is "git archive HEAD" inside a git work tree (the last
#       commit, not uncommitted changes), else a copy of the current
#       directory, which must then be an unconfigured source tree (and
#       TMPDIR must not be inside it).
#
# Environment: FC (gfortran), MAKE (make). "selected": PYTHON is used by the
# whole-suite run (make check). "forced": KOMEGA_CONFIGURE_ARGS is added to
# the configure line, LDFLAGS to the link line of the small program that
# calls zdotc.
#
set -u

mode=${1:-selected}
FC=${FC:-gfortran}
MAKE=${MAKE:-make}
fail=0

has_no_zdot() {
  grep -q -e '^FCFLAGS = .*-D__NO_ZDOT' "$1/Makefile"
}

# $1 = log file of a whole-suite run
gate_whole_suite() {
  if [ "${KOMEGA_ALLOW_SKIP:-0}" != "1" ] && grep '^SKIP' "$1"; then
    echo "FAIL a test was skipped in $1"; fail=1
  fi
  if grep '^PASS test_.*\.py.*skipped' "$1"; then
    echo "FAIL a test case of the Python tests skipped itself in $1"; fail=1
  fi
  for t in test_komega.py test_shiftk.py; do
    if ! grep -q "^PASS ${t}" "$1"; then
      echo "FAIL ${t} did not pass in $1"; fail=1
    fi
  done
}

case "${mode}" in
selected)
  if [ ! -f Makefile ]; then
    echo "check_blas_kernel: run it from the top of a configured tree" >&2
    exit 2
  fi
  rm -f check.log check_selected.log
  if has_no_zdot . || [ "${KOMEGA_BLAS_TWO_PASS:-auto}" = "yes" ]; then
    echo "===== 1. kernel as selected, Fortran and C tests ====="
    if ! PYTHON=/nonexistent/python3 KOMEGA_REQUIRE_PYTHON=0 ${MAKE} check \
         >check_selected.log 2>&1; then
      fail=1
    fi
    cat check_selected.log
    if ! grep -q '^RESULT: PASS' check_selected.log; then
      echo "FAIL the Fortran and C tests with the kernel as selected"; fail=1
    fi
    echo "===== 2. OPENBLAS_CORETYPE=ARMV8, whole suite ====="
    if ! OPENBLAS_CORETYPE=ARMV8 KOMEGA_REQUIRE_PYTHON=1 ${MAKE} check \
         >check.log 2>&1; then
      fail=1
    fi
  else
    echo "===== kernel as selected, whole suite ====="
    if ! KOMEGA_REQUIRE_PYTHON=1 ${MAKE} check >check.log 2>&1; then
      fail=1
    fi
  fi
  cat check.log
  if ! grep -q '^RESULT: PASS' check.log; then
    echo "FAIL the whole suite"; fail=1
  fi
  gate_whole_suite check.log
  ;;

forced)
  core=${KOMEGA_FORCE_CORE:-ARMV8SVE}
  skip_forced() {
    if [ "${KOMEGA_REQUIRE_FORCED:-0}" = "1" ]; then
      echo "FAIL forced: $1 (KOMEGA_REQUIRE_FORCED=1)"
      echo "RESULT (forced kernel): FAIL"
      exit 1
    fi
    echo "SKIP forced: $1"
    echo "RESULT (forced kernel): PASS"
    exit 0
  }
  # A kernel for instructions the processor does not have ends with SIGILL.
  if [ "${core}" = "ARMV8SVE" ]; then
    if [ ! -r /proc/cpuinfo ] || ! grep -m1 Features /proc/cpuinfo | grep -qw sve; then
      skip_forced "no SVE on this processor"
    fi
  fi

  work=$(mktemp -d "${TMPDIR:-/tmp}/komega_kernel.XXXXXX") || exit 2
  trap 'rm -rf "${work}"' EXIT
  trap 'exit 1' HUP INT TERM
  dir="${work}/src"
  mkdir "${dir}"
  if git rev-parse --is-inside-work-tree >/dev/null 2>&1; then
    top=$(git rev-parse --show-toplevel)
    ( cd "${top}" && git archive HEAD ) | ( cd "${dir}" && tar xf - ) || exit 2
  elif [ -f configure ] && [ ! -f Makefile ]; then
    # The copy must not contain its own destination.
    here=$(pwd -P)
    case "$(cd "${work}" && pwd -P)/" in
      "${here}"/*)
        echo "check_blas_kernel forced: TMPDIR is inside the source tree" >&2
        exit 2 ;;
    esac
    tar cf "${work}/src.tar" . && ( cd "${dir}" && tar xf "${work}/src.tar" ) &&
      rm -f "${work}/src.tar" || exit 2
  else
    echo "check_blas_kernel forced: run it in a git work tree or at the top of an unconfigured source tree" >&2
    exit 2
  fi
  # git / tar do not keep the order of the time stamps: without this, make
  # would try to run the autotools again.
  ( cd "${dir}" && touch aclocal.m4 &&
    touch configure config.h.in Makefile.in src/Makefile.in test/Makefile.in \
          app/src/Makefile.in ) || exit 2

  OPENBLAS_CORETYPE=${core}
  export OPENBLAS_CORETYPE
  echo "----- forced kernel: OPENBLAS_CORETYPE=${core} -----"

  if ! ( cd "${dir}" && ./configure FC="${FC}" ${KOMEGA_CONFIGURE_ARGS:-} ) \
       >"${work}/configure.log" 2>&1; then
    echo "FAIL forced: configure failed"; tail -n 15 "${work}/configure.log"
    echo "RESULT (forced kernel): FAIL"; exit 1
  fi
  grep -i 'zdot' "${work}/configure.log"

  # One inner product with a known value, with the libraries configure uses.
  libs=$(sed -n 's/^ *LAPACK_LIBS = //p' "${work}/configure.log" | head -n 1)
  libs="${libs} $(sed -n 's/^ *BLAS_LIBS = //p' "${work}/configure.log" | head -n 1)"
  cat >"${work}/diag.f90" <<'EOT'
program diag
  implicit none
  complex(8), external :: zdotc, zdotu
  complex(8) :: x(1), y(1), c, u
  x(1) = (2d0, 3d0); y(1) = (5d0, 7d0)
  c = zdotc(1, x, 1, y, 1)
  u = zdotu(1, x, 1, y, 1)
  write(*,'(a,2f8.2,a)') 'zdotc((2,3),(5,7)) = ', c, '   exact  31 -1'
  write(*,'(a,2f8.2,a)') 'zdotu((2,3),(5,7)) = ', u, '   exact -11 29'
  if (abs(c - (31d0, -1d0)) < 1d-10 .and. abs(u - (-11d0, 29d0)) < 1d-10) then
     write(*,'(a)') 'VALUES right'
  else
     write(*,'(a)') 'VALUES wrong'
  end if
end program diag
EOT
  abi=$(sed -n 's/^.*whether BLAS zdotc uses the register-return ABI\.\.\. //p' \
        "${work}/configure.log" | head -n 1)
  values=unknown
  if [ "${abi}" != "yes" ]; then
    echo "  the BLAS does not return complex values in registers: nothing to force"
    skip_forced "zdotc of this BLAS is not called by Komega (ABI check: ${abi:-not run})"
  fi
  # ${libs} is a list of linker arguments of configure (no quoting possible).
  if ( cd "${work}" && ${FC} -O1 -o diag diag.f90 ${LDFLAGS:-} ${libs} ) >"${work}/diag.log" 2>&1; then
    ( cd "${work}" && OPENBLAS_VERBOSE=2 ./diag ) >"${work}/diag.out" 2>&1
    diag_status=$?
    cat "${work}/diag.out"
    if [ "${diag_status}" != 0 ]; then
      # Not a reason to skip: the program did not run to its end (loader
      # error, signal, ...).
      echo "FAIL forced: the program that calls zdotc ended with the status ${diag_status}"
      echo "RESULT (forced kernel): FAIL"; exit 1
    fi
    if ! grep -i "^Core: *${core}\$" "${work}/diag.out" >/dev/null 2>&1; then
      skip_forced "the BLAS does not report the kernel ${core}"
    fi
    if grep -q '^VALUES right' "${work}/diag.out"; then values=right; fi
    if grep -q '^VALUES wrong' "${work}/diag.out"; then values=wrong; fi
  else
    cat "${work}/diag.log"
  fi
  if [ "${values}" = unknown ]; then
    echo "FAIL forced: the program that calls zdotc could not be built or run"
    echo "RESULT (forced kernel): FAIL"; exit 1
  fi
  echo "  values of zdotc / zdotu with this kernel: ${values}"

  if has_no_zdot "${dir}"; then macro=yes; else macro=no; fi
  echo "  -D__NO_ZDOT defined: ${macro}"
  if [ "${values}" = wrong ] && [ "${macro}" = no ]; then
    echo "FAIL forced: the values are wrong, but configure kept the BLAS routines"; fail=1
  fi
  if [ "${values}" = right ] && [ "${macro}" = yes ]; then
    # Not an error of the result (DOT_PRODUCT is always right), but the
    # check of configure and this one disagree: show it.
    echo "NOTE forced: the single value is right, but configure chose -D__NO_ZDOT"
  fi

  if ! ( cd "${dir}" && ${MAKE} ) >"${work}/make.log" 2>&1; then
    echo "FAIL forced: build failed"; tail -n 15 "${work}/make.log"
    echo "RESULT (forced kernel): FAIL"; exit 1
  fi
  echo "  build: ok"
  if ! ( cd "${dir}" && PYTHON=/nonexistent/python3 KOMEGA_REQUIRE_PYTHON=0 ${MAKE} check ) \
       >"${work}/check.log" 2>&1; then
    fail=1
  fi
  grep -E '^(PASS|FAIL|SKIP|RESULT)' "${work}/check.log"
  if ! grep -q '^RESULT: PASS' "${work}/check.log"; then
    echo "FAIL forced: make check (Fortran and C tests) with the kernel ${core}"
    grep -n -A 12 '^FAIL' "${work}/check.log" | head -n 80
    fail=1
  fi
  if [ "${fail}" = 0 ]; then
    echo "PASS forced: kernel ${core}, values ${values}, -D__NO_ZDOT ${macro}"
  fi
  echo "RESULT (forced kernel): $([ "${fail}" = 0 ] && echo PASS || echo FAIL)"
  exit "${fail}"
  ;;

*)
  echo "usage: sh test/check_blas_kernel.sh [selected|forced]   (default: selected)" >&2
  exit 2
  ;;
esac

echo "RESULT (check_blas_kernel ${mode}): $([ "${fail}" = 0 ] && echo PASS || echo FAIL)"
exit "${fail}"
