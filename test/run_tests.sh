#!/bin/sh
#
# ISSP Math Library - A library for solving linear systems in materials science
# Copyright (C) 2016 Mitsuaki Kawamura
#
# Regression test runner, invoked by "make check" (check-local in test/Makefile).
#
# It performs two kinds of checks:
#
#   1. Numerical correctness of the four shifted-Krylov drivers
#      (solve_rr/cr/rc/cc.x).  Each is run on a small, well-conditioned system
#      with a generous iteration budget (regression_*.in) and must
#        (a) exit 0,
#        (b) report "Converged in iteration",
#        (c) produce a final residual ||(z-H) x - b|| below RESIDUAL_TOL.
#      The drivers build their matrix with RANDOM_NUMBER (no fixed seed, so the
#      Green's function values are not reproducible across platforms or runs);
#      the residual ||(z-H) x - b||, however, must be ~0 for ANY well-conditioned
#      system once the solver converges, so it is the portable, deterministic
#      correctness signal -- that is what we assert against a tolerance, rather
#      than a platform-dependent stored Green's function.
#      With itermax=50 / threshold=1d-12 on these small (ndim=5) systems the
#      solver converges to machine precision: the worst residual observed over
#      hundreds of runs is ~1e-12, so the 1e-8 tolerance keeps a >=4 orders of
#      magnitude safety margin against the random matrix.
#      The random Hamiltonian is positive semi-definite (A^T A / A^H A, real
#      eigenvalues >= 0).  For the real-frequency drivers the shifts in
#      regression_real.in are therefore all negative, so (z - H) can never be
#      singular (no shift collides with the spectrum); the complex-frequency
#      inputs already keep Im(z) = 1, which bounds the conditioning.  This is
#      what makes convergence reliable regardless of the (unseeded) matrix.
#
#   2. The komega_CG_R lz_conv itermax==0 lifecycle regression (test_lzconv),
#      compiled with -fcheck=all and required to run to completion.
#
#   2b. Only when the library is built with --enable-threadsafe
#      (-D__KOMEGA_THREAD in FCFLAGS): one solve per thread
#      (test_threadsafe.F90), also on several processes in an MPI build.
#
#   3. The C convenience layer komega_wrap.h (test_wrap.c), compared with a
#      direct solution, and the example programs
#      example/fortran/green_chain.F90, example/c/green_chain.c,
#      example/c/green_pair.c, example/fortran/green_pair.F90,
#      example/c/eigen_ss.c, example/c/residue_rank.c (with its Python
#      counterpart example/python/residue_rank.py when Python is available),
#      example/c/dos_kpm.c, example/c/evolve_chain.c and
#      example/c/eigen_block.c; example/c/green_square.c (product H v with
#      OpenMP target, run on the host here); example/c/shiftk_green.c calls
#      libshiftk, the library of the sample program.
#      In an MPI build libshiftk (test_shiftk_mpi.c) and ShiftK.out (a
#      restart with a generated vector) are also run on several processes.
#
#   3b. The public headers in a C++ program (test_cxx.cpp): komega.h,
#      komega_wrap.h and komega_expm_wrap.h compile as C++, and the solvers
#      called through them link and give the right numbers. Skipped when no
#      C++ compiler is found (CXX, c++, g++, clang++).
#
#   3c. The other example programs of the tutorials: the three short Fortran
#      programs example/fortran/green_cg_r.F90, green_cg_c.F90 and
#      green_cocg.F90, and, in an MPI build, example/c/green_chain_mpi.c on
#      one and on several processes.
#
#   3d. The solver objects of the shifted BiCG method and komega_bicg_green
#      (test_solver_object.c, test_solver_object_f.F90; on several processes
#      test_solver_object_mpi.c): several solves in progress in one process.
#
#   4. Optional Python tests of the C interface, of the ShiftK.out sample
#      program and of libshiftk driven from Python (python/test_shiftk.py)
#      (see the section below; skipped without python3 + numpy).
#
# Exit status is non-zero if any check fails, so "make check" fails the build.
#
# Variables are normally provided by the Makefile, with fall-backs for a manual
# run from the test build directory.
#
set -u

srcdir=${srcdir:-.}
top_builddir=${top_builddir:-..}
FC=${FC:-gfortran}
FCFLAGS=${FCFLAGS:-}
CC=${CC:-cc}
CFLAGS=${CFLAGS:-}
LAPACK_LIBS=${LAPACK_LIBS:-}
BLAS_LIBS=${BLAS_LIBS:-}
LIBTOOL=${LIBTOOL:-${top_builddir}/libtool}
RESIDUAL_TOL=${RESIDUAL_TOL:-1e-8}

fail=0

note() { printf '%s\n' "$*"; }

# Largest absolute value in the "Residual Vector" block of a driver's stdout.
# Every token in the block must be a finite number (Fortran "e" exponent form):
#   - prints "bad"  if any token is non-finite/garbage (NaN, Inf, ...),
#   - prints "none" if the block is missing or contains no numbers,
#   - otherwise prints the largest absolute value.
# so a NaN/Inf or a truncated/malformed output cannot be mistaken for a small
# residual.
max_residual() {
  awk '
    /Residual Vector/ {f=1; next}
    /#####/           {f=0}
    f {
      for (i=1;i<=NF;i++) {
        if ($i ~ /^[+-]?([0-9]+\.?[0-9]*|\.[0-9]+)([eE][+-]?[0-9]+)?$/) {
          v=$i+0; if (v<0) v=-v; if (!seen || v>m) m=v; seen=1
        } else {
          bad=1
        }
      }
    }
    END { if (bad) printf "bad"; else if (seen) printf "%.6e", m; else printf "none" }
  '
}

run_driver() {
  # $1 = driver basename, $2 = input file (in srcdir)
  drv=$1
  inp="${srcdir}/$2"
  out=$(./"${drv}".x < "${inp}" 2>&1)
  rc=$?
  if [ $rc -ne 0 ]; then
    note "FAIL ${drv}: nonzero exit (${rc})"
    note "${out}" | tail -n 5
    fail=1
    return
  fi
  # "Not Converged in iteration" contains "Converged in iteration" as a
  # substring, so reject the failure / abnormal-termination cases first.
  if printf '%s\n' "${out}" | grep -q "Not Converged in iteration"; then
    note "FAIL ${drv}: solver reported NOT converged"
    note "${out}" | tail -n 5
    fail=1
    return
  fi
  if ! printf '%s\n' "${out}" | grep -q "Converged in iteration"; then
    note "FAIL ${drv}: did not converge (no convergence report)"
    note "${out}" | tail -n 5
    fail=1
    return
  fi
  res=$(printf '%s\n' "${out}" | max_residual)
  if [ "${res}" = "none" ]; then
    note "FAIL ${drv}: no residual vector found in output"
    note "${out}" | tail -n 5
    fail=1
    return
  fi
  if [ "${res}" = "bad" ]; then
    note "FAIL ${drv}: non-finite value (NaN/Inf) in residual vector"
    note "${out}" | tail -n 5
    fail=1
    return
  fi
  ok=$(awk -v r="${res}" -v t="${RESIDUAL_TOL}" 'BEGIN{ print (r+0 <= t+0) ? "yes" : "no" }')
  if [ "${ok}" != "yes" ]; then
    note "FAIL ${drv}: residual ${res} > tol ${RESIDUAL_TOL}"
    fail=1
    return
  fi
  note "PASS ${drv}: converged, max residual ${res} <= ${RESIDUAL_TOL}"
}

note "===== Komega regression tests ====="

# 1. Numerical correctness of the four drivers.
rm -f restart.dat
run_driver solve_rr regression_real.in
rm -f restart.dat
run_driver solve_cr regression_real.in
rm -f restart.dat
run_driver solve_rc regression_complex.in
rm -f restart.dat
run_driver solve_cc regression_complex.in
rm -f restart.dat

# 2. lz_conv itermax==0 lifecycle regression.
# Prefer runtime checking flags (so a reintroduced "already allocated" bug
# aborts loudly), but only if the compiler accepts them -- keep make check
# usable with non-GNU Fortran compilers.
CHECK_FCFLAGS=""
printf '      end\n' > conftest_flag.f90
if ${FC} -fcheck=all -fbacktrace -c conftest_flag.f90 -o conftest_flag.o >/dev/null 2>&1; then
  CHECK_FCFLAGS="-fcheck=all -fbacktrace"
fi
rm -f conftest_flag.f90 conftest_flag.o

note "----- komega_CG_R lz_conv itermax==0 regression -----"
if "${LIBTOOL}" --mode=link --tag=FC ${FC} ${FCFLAGS} ${CHECK_FCFLAGS} \
     -I"${top_builddir}/src" -o test_lzconv.x "${srcdir}/test_lzconv.F90" \
     "${top_builddir}/src/libkomega.la" ${LAPACK_LIBS} ${BLAS_LIBS} \
     >test_lzconv_build.log 2>&1; then
  if "${LIBTOOL}" --mode=execute ./test_lzconv.x; then
    note "PASS test_lzconv"
  else
    note "FAIL test_lzconv: aborted (lz_conv not deallocated for itermax==0?)"
    fail=1
  fi
else
  note "FAIL test_lzconv: build failed"
  cat test_lzconv_build.log
  fail=1
fi
rm -f test_lzconv.x test_lzconv_build.log

# 2b. One solve per thread (library built with --enable-threadsafe only):
# the four shifted solvers on four threads at the same time and, in an MPI
# build, a solve with a communicator and one without on two threads (under
# "timeout": a hang would be a failure). See test_threadsafe.F90.
case " ${FCFLAGS} " in
  *" -D__KOMEGA_THREAD "*)
    note "----- one solve per thread (--enable-threadsafe) -----"
    if "${LIBTOOL}" --mode=link --tag=FC ${FC} ${FCFLAGS} ${CHECK_FCFLAGS} \
         -I"${top_builddir}/src" -o test_threadsafe.x "${srcdir}/test_threadsafe.F90" \
         "${top_builddir}/src/libkomega.la" ${LAPACK_LIBS} ${BLAS_LIBS} \
         >test_threadsafe_build.log 2>&1; then
      TS_TIMEOUT=""
      if command -v timeout >/dev/null 2>&1; then TS_TIMEOUT="timeout 120"; fi
      ts_fail=0
      if out=$(${TS_TIMEOUT} "${LIBTOOL}" --mode=execute ./test_threadsafe.x 2>&1); then
        case "${out}" in
          *SKIPPED:*) note "SKIP test_threadsafe: $(printf '%s\n' "${out}" | tail -n 1)" ;;
          *) note "PASS test_threadsafe: $(printf '%s\n' "${out}" | tail -n 1)" ;;
        esac
      else
        note "FAIL test_threadsafe (exit status 124 = timeout = hang)"
        printf '%s\n' "${out}"
        ts_fail=1
      fi
      case " ${FCFLAGS} " in
        *" -D__MPI "*)
          TS_MPIRUN=${MPIRUN:-mpirun}
          TS_NPROCS=${KOMEGA_TEST_NPROCS:-2}
          if ! command -v "${TS_MPIRUN}" >/dev/null 2>&1; then
            note "SKIP test_threadsafe on several processes: ${TS_MPIRUN} not found"
          elif out=$(${TS_TIMEOUT} "${LIBTOOL}" --mode=execute "${TS_MPIRUN}" ${MPIRUN_FLAGS:-} \
                       -np "${TS_NPROCS}" ./test_threadsafe.x 2>&1); then
            case "${out}" in
              *SKIPPED:*) note "SKIP test_threadsafe (${TS_NPROCS} processes): $(printf '%s\n' "${out}" | tail -n 1)" ;;
              *) note "PASS test_threadsafe (${TS_NPROCS} processes): $(printf '%s\n' "${out}" | tail -n 1)" ;;
            esac
          else
            note "FAIL test_threadsafe (${TS_NPROCS} processes; exit status 124 = timeout = hang)"
            printf '%s\n' "${out}"
            ts_fail=1
          fi
          ;;
      esac
      [ "${ts_fail}" -eq 0 ] || fail=1
    else
      note "FAIL test_threadsafe: build failed"
      cat test_threadsafe_build.log
      fail=1
    fi
    rm -f test_threadsafe.x test_threadsafe.o test_threadsafe_build.log \
          test_threadsafe_mod.mod test_threadsafe_mod.MOD TEST_THREADSAFE_MOD.mod
    ;;
esac

# 3. C convenience layer (komega_wrap.h).
# The object is compiled with the C compiler and linked with the Fortran
# compiler, which knows the Fortran (and MPI) run-time libraries libkomega
# needs.  When the library is built with MPI and an MPI C compiler is found,
# the test is built as an MPI program so that the MPI_Comm entry
# (komega_bicg_set_comm) is exercised as well; it runs as a single process.
note "----- C wrapper (komega_wrap.h) -----"
WRAP_CC=${CC}
WRAP_DEFS=""
LIB_MPI=""
case " ${FCFLAGS} " in
  *" -D__MPI "*)
    LIB_MPI="-DKOMEGA_LIB_MPI"
    MPICC=${MPICC:-mpicc}
    if command -v "${MPICC}" >/dev/null 2>&1; then
      WRAP_CC=${MPICC}
      WRAP_DEFS="-DKOMEGA_TEST_MPI"
    fi
    ;;
esac
if ${WRAP_CC} ${CFLAGS} ${WRAP_DEFS} -I"${srcdir}/../src" \
     -c "${srcdir}/test_wrap.c" -o test_wrap.o >test_wrap_build.log 2>&1 &&
   "${LIBTOOL}" --mode=link --tag=FC ${FC} ${FCFLAGS} -o test_wrap.x \
     test_wrap.o "${top_builddir}/src/libkomega.la" ${LAPACK_LIBS} ${BLAS_LIBS} \
     -lm >>test_wrap_build.log 2>&1; then
  if out=$("${LIBTOOL}" --mode=execute ./test_wrap.x 2>&1); then
    note "PASS test_wrap (${WRAP_CC}${WRAP_DEFS:+ ${WRAP_DEFS}}): $(printf '%s\n' "${out}" | tail -n 1)"
  else
    note "FAIL test_wrap"
    printf '%s\n' "${out}" | tail -n 20
    fail=1
  fi
else
  note "FAIL test_wrap: build failed"
  cat test_wrap_build.log
  fail=1
fi
rm -f test_wrap.o test_wrap.x test_wrap_build.log

# First iteration of the shifted BiCG solver and komega_bicg_getdiag.
if ${WRAP_CC} ${CFLAGS} ${WRAP_DEFS} -I"${srcdir}/../src" \
     -c "${srcdir}/test_bicg_diag.c" -o test_bicg_diag.o >test_bicg_diag_build.log 2>&1 &&
   "${LIBTOOL}" --mode=link --tag=FC ${FC} ${FCFLAGS} -o test_bicg_diag.x \
     test_bicg_diag.o "${top_builddir}/src/libkomega.la" ${LAPACK_LIBS} ${BLAS_LIBS} \
     -lm >>test_bicg_diag_build.log 2>&1; then
  if out=$("${LIBTOOL}" --mode=execute ./test_bicg_diag.x 2>&1); then
    note "PASS test_bicg_diag: $(printf '%s\n' "${out}" | tail -n 1)"
  else
    note "FAIL test_bicg_diag"
    printf '%s\n' "${out}" | tail -n 20
    fail=1
  fi
else
  note "FAIL test_bicg_diag: build failed"
  cat test_bicg_diag_build.log
  fail=1
fi
rm -f test_bicg_diag.o test_bicg_diag.x test_bicg_diag_build.log

# Solver objects of the shifted BiCG method (komega_bicg_solver_*) and
# komega_bicg_green: several solves in progress in one process.
if ${WRAP_CC} ${CFLAGS} ${WRAP_DEFS} ${LIB_MPI} -I"${srcdir}/../src" \
     -c "${srcdir}/test_solver_object.c" -o test_solver_object.o >test_solver_object_build.log 2>&1 &&
   "${LIBTOOL}" --mode=link --tag=FC ${FC} ${FCFLAGS} -o test_solver_object.x \
     test_solver_object.o "${top_builddir}/src/libkomega.la" ${LAPACK_LIBS} ${BLAS_LIBS} \
     -lm >>test_solver_object_build.log 2>&1; then
  if out=$("${LIBTOOL}" --mode=execute ./test_solver_object.x 2>&1); then
    note "PASS test_solver_object: $(printf '%s\n' "${out}" | tail -n 1)"
  else
    note "FAIL test_solver_object"
    printf '%s\n' "${out}" | tail -n 20
    fail=1
  fi
else
  note "FAIL test_solver_object: build failed"
  cat test_solver_object_build.log
  fail=1
fi
rm -f test_solver_object.o test_solver_object.x test_solver_object_build.log

# The Fortran interface of the same (TYPE(komega_bicg_solver)), with two
# objects on two threads in any build of the library.
if "${LIBTOOL}" --mode=link --tag=FC ${FC} ${FCFLAGS} ${CHECK_FCFLAGS} \
     -I"${top_builddir}/src" -o test_solver_object_f.x "${srcdir}/test_solver_object_f.F90" \
     "${top_builddir}/src/libkomega.la" ${LAPACK_LIBS} ${BLAS_LIBS} \
     >test_solver_object_f_build.log 2>&1; then
  SO_TIMEOUT=""
  if command -v timeout >/dev/null 2>&1; then SO_TIMEOUT="timeout 120"; fi
  if out=$(${SO_TIMEOUT} "${LIBTOOL}" --mode=execute ./test_solver_object_f.x 2>&1); then
    note "PASS test_solver_object_f: $(printf '%s\n' "${out}" | tail -n 1)"
  else
    note "FAIL test_solver_object_f (exit status $?; 124 = timeout = hang)"
    printf '%s\n' "${out}" | tail -n 20
    fail=1
  fi
else
  note "FAIL test_solver_object_f: build failed"
  cat test_solver_object_f_build.log
  fail=1
fi
rm -f test_solver_object_f.x test_solver_object_f.o test_solver_object_f_build.log \
      test_solver_object_mod.mod test_solver_object_mod.MOD TEST_SOLVER_OBJECT_MOD.mod

# The same for the other three solvers (first iteration, breakdowns, NaN).
if ${WRAP_CC} ${CFLAGS} ${WRAP_DEFS} -I"${srcdir}/../src" \
     -c "${srcdir}/test_solver_guards.c" -o test_solver_guards.o >test_solver_guards_build.log 2>&1 &&
   "${LIBTOOL}" --mode=link --tag=FC ${FC} ${FCFLAGS} -o test_solver_guards.x \
     test_solver_guards.o "${top_builddir}/src/libkomega.la" ${LAPACK_LIBS} ${BLAS_LIBS} \
     -lm >>test_solver_guards_build.log 2>&1; then
  if out=$("${LIBTOOL}" --mode=execute ./test_solver_guards.x 2>&1); then
    note "PASS test_solver_guards: $(printf '%s\n' "${out}" | tail -n 1)"
  else
    note "FAIL test_solver_guards"
    printf '%s\n' "${out}" | grep FAILED | tail -n 20
    fail=1
  fi
else
  note "FAIL test_solver_guards: build failed"
  cat test_solver_guards_build.log
  fail=1
fi
rm -f test_solver_guards.o test_solver_guards.x test_solver_guards_build.log

# 3b. The public headers in a C++ program: komega.h, komega_wrap.h and
# komega_expm_wrap.h are included in one translation unit, and shifted BiCG
# and shifted CG are called with std::complex<double> data. The object needs
# no C++ run-time library (no exceptions, no RTTI), so that it is linked by the
# Fortran compiler like the tests in C; the communicator is not given, so
# that it is a serial program also in an MPI build.
TEST_CXX=${CXX:-}
if [ -z "${TEST_CXX}" ]; then
  for cand in c++ g++ clang++; do
    if command -v "${cand}" >/dev/null 2>&1; then TEST_CXX=${cand}; break; fi
  done
fi
if [ -z "${TEST_CXX}" ]; then
  note "SKIP test_cxx: no C++ compiler found (set CXX)"
elif ${TEST_CXX} ${CXXFLAGS:-} -fno-exceptions -fno-rtti -I"${srcdir}/../src" \
       -c "${srcdir}/test_cxx.cpp" -o test_cxx.o >test_cxx_build.log 2>&1 &&
     "${LIBTOOL}" --mode=link --tag=FC ${FC} ${FCFLAGS} -o test_cxx.x test_cxx.o \
       "${top_builddir}/src/libkomega.la" ${LAPACK_LIBS} ${BLAS_LIBS} \
       -lm >>test_cxx_build.log 2>&1; then
  if out=$("${LIBTOOL}" --mode=execute ./test_cxx.x 2>&1); then
    note "PASS test_cxx (${TEST_CXX}): $(printf '%s\n' "${out}" | tail -n 1)"
  else
    note "FAIL test_cxx (${TEST_CXX})"
    printf '%s\n' "${out}" | tail -n 20
    fail=1
  fi
else
  note "FAIL test_cxx (${TEST_CXX}): build failed"
  cat test_cxx_build.log
  fail=1
fi
rm -f test_cxx.o test_cxx.x test_cxx_build.log
# Converged shifts stay frozen (all the four solvers, also at a restart).
if ${WRAP_CC} ${CFLAGS} ${WRAP_DEFS} -I"${srcdir}/../src" \
     -c "${srcdir}/test_frozen_shift.c" -o test_frozen_shift.o >test_frozen_shift_build.log 2>&1 &&
   "${LIBTOOL}" --mode=link --tag=FC ${FC} ${FCFLAGS} -o test_frozen_shift.x \
     test_frozen_shift.o "${top_builddir}/src/libkomega.la" ${LAPACK_LIBS} ${BLAS_LIBS} \
     -lm >>test_frozen_shift_build.log 2>&1; then
  if out=$("${LIBTOOL}" --mode=execute ./test_frozen_shift.x 2>&1); then
    note "PASS test_frozen_shift: $(printf '%s\n' "${out}" | tail -n 1)"
  else
    note "FAIL test_frozen_shift"
    printf '%s\n' "${out}" | grep FAILED | tail -n 20
    fail=1
  fi
else
  note "FAIL test_frozen_shift: build failed"
  cat test_frozen_shift_build.log
  fail=1
fi
rm -f test_frozen_shift.o test_frozen_shift.x test_frozen_shift_build.log
# Sakurai-Sugiura routines (libkomega_ss, which needs LAPACK).
if ${WRAP_CC} ${CFLAGS} ${WRAP_DEFS} -I"${srcdir}/../src" \
     -c "${srcdir}/test_ss.c" -o test_ss.o >test_ss_build.log 2>&1 &&
   "${LIBTOOL}" --mode=link --tag=FC ${FC} ${FCFLAGS} -o test_ss.x test_ss.o \
     "${top_builddir}/src/libkomega_ss.la" "${top_builddir}/src/libkomega.la" \
     ${LAPACK_LIBS} ${BLAS_LIBS} -lm >>test_ss_build.log 2>&1; then
  if out=$("${LIBTOOL}" --mode=execute ./test_ss.x 2>&1); then
    note "PASS test_ss: $(printf '%s\n' "${out}" | tail -n 1)"
  else
    note "FAIL test_ss"
    printf '%s\n' "${out}" | grep -v '^ok' | tail -n 20
    fail=1
  fi
else
  note "FAIL test_ss: build failed"
  cat test_ss_build.log
  fail=1
fi
rm -f test_ss.o test_ss.x test_ss_build.log
# Kernel polynomial method (in libkomega: linked without LAPACK on purpose).
# In an MPI build it is run again on several processes, under "timeout": a
# failure on one process must stop all of them.
if ${WRAP_CC} ${CFLAGS} ${WRAP_DEFS} -I"${srcdir}/../src" \
     -c "${srcdir}/test_kpm.c" -o test_kpm.o >test_kpm_build.log 2>&1 &&
   "${LIBTOOL}" --mode=link --tag=FC ${FC} ${FCFLAGS} -o test_kpm.x test_kpm.o \
     "${top_builddir}/src/libkomega.la" ${BLAS_LIBS} -lm >>test_kpm_build.log 2>&1; then
  if out=$("${LIBTOOL}" --mode=execute ./test_kpm.x 2>&1); then
    note "PASS test_kpm: $(printf '%s\n' "${out}" | tail -n 1)"
  else
    note "FAIL test_kpm"
    printf '%s\n' "${out}" | grep -v '^ok' | tail -n 20
    fail=1
  fi
  if [ -n "${WRAP_DEFS}" ]; then
    KPM_MPIRUN=${MPIRUN:-mpirun}
    KPM_NPROCS=${KOMEGA_TEST_NPROCS:-2}
    if ! command -v "${KPM_MPIRUN}" >/dev/null 2>&1; then
      note "SKIP test_kpm on several processes: ${KPM_MPIRUN} not found"
    else
      KPM_TIMEOUT=""
      if command -v timeout >/dev/null 2>&1; then KPM_TIMEOUT="timeout 120"; fi
      if out=$(${KPM_TIMEOUT} "${LIBTOOL}" --mode=execute "${KPM_MPIRUN}" ${MPIRUN_FLAGS:-} \
                 -np "${KPM_NPROCS}" ./test_kpm.x 2>&1); then
        note "PASS test_kpm (${KPM_NPROCS} processes): $(printf '%s\n' "${out}" | tail -n 1)"
      else
        note "FAIL test_kpm (${KPM_NPROCS} processes; exit status 124 = timeout = hang)"
        printf '%s\n' "${out}" | grep -v '^ok' | tail -n 20
        fail=1
      fi
    fi
  fi
else
  note "FAIL test_kpm: build failed"
  cat test_kpm_build.log
  fail=1
fi
rm -f test_kpm.o test_kpm.x test_kpm_build.log

# Krylov-subspace time evolution (libkomega_expm, which needs LAPACK).
if ${WRAP_CC} ${CFLAGS} ${WRAP_DEFS} -I"${srcdir}/../src" \
     -c "${srcdir}/test_expm.c" -o test_expm.o >test_expm_build.log 2>&1 &&
   "${LIBTOOL}" --mode=link --tag=FC ${FC} ${FCFLAGS} -o test_expm.x test_expm.o \
     "${top_builddir}/src/libkomega_expm.la" "${top_builddir}/src/libkomega.la" \
     ${LAPACK_LIBS} ${BLAS_LIBS} -lm >>test_expm_build.log 2>&1; then
  if out=$("${LIBTOOL}" --mode=execute ./test_expm.x 2>&1); then
    note "PASS test_expm: $(printf '%s\n' "${out}" | tail -n 1)"
  else
    note "FAIL test_expm"
    printf '%s\n' "${out}" | grep -v '^ok' | tail -n 20
    fail=1
  fi
else
  note "FAIL test_expm: build failed"
  cat test_expm_build.log
  fail=1
fi
rm -f test_expm.o test_expm.x test_expm_build.log

# Shifted block BiCG solver (libkomega_block, which needs LAPACK), also
# together with the Sakurai-Sugiura routines.
if ${WRAP_CC} ${CFLAGS} ${WRAP_DEFS} -I"${srcdir}/../src" \
     -c "${srcdir}/test_block.c" -o test_block.o >test_block_build.log 2>&1 &&
   "${LIBTOOL}" --mode=link --tag=FC ${FC} ${FCFLAGS} -o test_block.x test_block.o \
     "${top_builddir}/src/libkomega_block.la" "${top_builddir}/src/libkomega_ss.la" \
     "${top_builddir}/src/libkomega.la" \
     ${LAPACK_LIBS} ${BLAS_LIBS} -lm >>test_block_build.log 2>&1; then
  if out=$("${LIBTOOL}" --mode=execute ./test_block.x 2>&1); then
    note "PASS test_block: $(printf '%s\n' "${out}" | tail -n 1)"
  else
    note "FAIL test_block"
    printf '%s\n' "${out}" | grep -v '^ok' | tail -n 20
    fail=1
  fi
else
  note "FAIL test_block: build failed"
  cat test_block_build.log
  fail=1
fi
rm -f test_block.o test_block.x test_block_build.log

# Deflation of the block solver (komega_bbicg_init_defl): dependent
# right-hand sides, rank lost during the iteration. In an MPI build this is
# the run on one process; the runs on several processes are below.
if ${WRAP_CC} ${CFLAGS} ${WRAP_DEFS} -I"${srcdir}/../src" \
     -c "${srcdir}/test_block_defl.c" -o test_block_defl.o >test_block_defl_build.log 2>&1 &&
   "${LIBTOOL}" --mode=link --tag=FC ${FC} ${FCFLAGS} -o test_block_defl.x test_block_defl.o \
     "${top_builddir}/src/libkomega_block.la" "${top_builddir}/src/libkomega.la" \
     ${LAPACK_LIBS} ${BLAS_LIBS} -lm >>test_block_defl_build.log 2>&1; then
  if out=$("${LIBTOOL}" --mode=execute ./test_block_defl.x 2>&1); then
    note "PASS test_block_defl: $(printf '%s\n' "${out}" | tail -n 1)"
  else
    note "FAIL test_block_defl"
    printf '%s\n' "${out}" | grep -v -e '^ok' -e '^cost:' -e '^sweep:' | tail -n 20
    fail=1
  fi
  # Several processes (MPI build only; KOMEGA_TEST_NPROCS of them): the
  # vectors are distributed by rows, and the decisions (widths, deflations,
  # restarts, status) must be the same on all the processes and for any
  # number of them; a process which decides otherwise leaves the others in a
  # reduction (timeout).
  if [ -n "${WRAP_DEFS}" ]; then
    MPIRUN=${MPIRUN:-mpirun}
    if ! command -v "${MPIRUN}" >/dev/null 2>&1; then
      note "SKIP test_block_defl on several processes: ${MPIRUN} not found"
    else
      TIMEOUT=""
      if command -v timeout >/dev/null 2>&1; then TIMEOUT="timeout 300"; fi
      for np in ${KOMEGA_TEST_NPROCS:-2}; do
        # (one thread of BLAS / OpenMP in each process unless the caller
        # chose otherwise: the threads of a threaded BLAS in ${np} processes
        # on a few cores made this test, with its many small solves, more
        # than 100 times slower)
        if out=$(OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}" \
                 OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS:-1}" \
                 ${TIMEOUT} "${LIBTOOL}" --mode=execute "${MPIRUN}" ${MPIRUN_FLAGS:-} \
                   -np "${np}" ./test_block_defl.x 2>&1); then
          note "PASS test_block_defl (${np} processes): $(printf '%s\n' "${out}" | tail -n 1)"
        else
          note "FAIL test_block_defl (${np} processes; exit status 124 = timeout = hang)"
          printf '%s\n' "${out}" | grep -v -e '^ok' -e '^cost:' -e '^sweep:' | tail -n 20
          fail=1
        fi
      done
    fi
  fi
else
  note "FAIL test_block_defl: build failed"
  cat test_block_defl_build.log
  fail=1
fi
rm -f test_block_defl.o test_block_defl.x test_block_defl_build.log

# The same layer on several processes (MPI build only): a failure on one
# process must stop all of them. A process left waiting in a reduction shows
# up as a timeout, so the run is put under "timeout" when that exists.
if [ -n "${WRAP_DEFS}" ]; then
  MPIRUN=${MPIRUN:-mpirun}
  NPROCS=${KOMEGA_TEST_NPROCS:-2}
  if ! command -v "${MPIRUN}" >/dev/null 2>&1; then
    note "SKIP test_wrap_mpi: ${MPIRUN} not found"
  elif ${WRAP_CC} ${CFLAGS} -I"${srcdir}/../src" -c "${srcdir}/test_wrap_mpi.c" \
         -o test_wrap_mpi.o >test_wrap_mpi_build.log 2>&1 &&
       "${LIBTOOL}" --mode=link --tag=FC ${FC} ${FCFLAGS} -o test_wrap_mpi.x \
         test_wrap_mpi.o "${top_builddir}/src/libkomega.la" ${LAPACK_LIBS} \
         ${BLAS_LIBS} -lm >>test_wrap_mpi_build.log 2>&1; then
    TIMEOUT=""
    if command -v timeout >/dev/null 2>&1; then TIMEOUT="timeout 120"; fi
    if out=$(${TIMEOUT} "${LIBTOOL}" --mode=execute "${MPIRUN}" ${MPIRUN_FLAGS:-} \
               -np "${NPROCS}" ./test_wrap_mpi.x 2>&1); then
      note "PASS test_wrap_mpi (${NPROCS} processes): $(printf '%s\n' "${out}" | tail -n 1)"
    else
      note "FAIL test_wrap_mpi (${NPROCS} processes; exit status 124 = timeout = hang)"
      printf '%s\n' "${out}" | tail -n 20
      fail=1
    fi
  else
    note "FAIL test_wrap_mpi: build failed"
    cat test_wrap_mpi_build.log
    fail=1
  fi
  rm -f test_wrap_mpi.o test_wrap_mpi.x test_wrap_mpi_build.log
fi

# The solver objects on several processes (MPI build only): two objects on
# one communicator, two halves of it, and a failure on one process (NaN, an
# error of a product, an invalid argument), which must stop all of them.
if [ -n "${LIB_MPI}" ]; then
  MPIRUN=${MPIRUN:-mpirun}
  NPROCS=${KOMEGA_TEST_NPROCS:-2}
  if [ -z "${WRAP_DEFS}" ]; then
    note "SKIP test_solver_object_mpi: ${MPICC} not found"
  elif ! command -v "${MPIRUN}" >/dev/null 2>&1; then
    note "SKIP test_solver_object_mpi: ${MPIRUN} not found"
  elif ${WRAP_CC} ${CFLAGS} -I"${srcdir}/../src" -c "${srcdir}/test_solver_object_mpi.c" \
       -o test_solver_object_mpi.o >test_solver_object_mpi_build.log 2>&1 &&
     "${LIBTOOL}" --mode=link --tag=FC ${FC} ${FCFLAGS} -o test_solver_object_mpi.x \
       test_solver_object_mpi.o "${top_builddir}/src/libkomega.la" ${LAPACK_LIBS} \
       ${BLAS_LIBS} -lm >>test_solver_object_mpi_build.log 2>&1; then
    TIMEOUT=""
    if command -v timeout >/dev/null 2>&1; then TIMEOUT="timeout 120"; fi
    if out=$(${TIMEOUT} "${LIBTOOL}" --mode=execute "${MPIRUN}" ${MPIRUN_FLAGS:-} \
               -np "${NPROCS}" ./test_solver_object_mpi.x 2>&1); then
      note "PASS test_solver_object_mpi (${NPROCS} processes): $(printf '%s\n' "${out}" | tail -n 1)"
    else
      note "FAIL test_solver_object_mpi (${NPROCS} processes; exit status $?; 124 = timeout = hang)"
      printf '%s\n' "${out}" | tail -n 20
      fail=1
    fi
  else
    note "FAIL test_solver_object_mpi: build failed"
    cat test_solver_object_mpi_build.log
    fail=1
  fi
  rm -f test_solver_object_mpi.o test_solver_object_mpi.x test_solver_object_mpi_build.log
fi

# The time evolution on several processes (MPI build only): results, and a
# failure on one process, which must stop all of them.
if [ -n "${WRAP_DEFS}" ] && command -v "${MPIRUN:-mpirun}" >/dev/null 2>&1; then
  MPIRUN=${MPIRUN:-mpirun}
  NPROCS=${KOMEGA_TEST_NPROCS:-2}
  if ${WRAP_CC} ${CFLAGS} -I"${srcdir}/../src" -c "${srcdir}/test_expm_mpi.c" \
       -o test_expm_mpi.o >test_expm_mpi_build.log 2>&1 &&
     "${LIBTOOL}" --mode=link --tag=FC ${FC} ${FCFLAGS} -o test_expm_mpi.x \
       test_expm_mpi.o "${top_builddir}/src/libkomega_expm.la" \
       "${top_builddir}/src/libkomega.la" ${LAPACK_LIBS} ${BLAS_LIBS} -lm \
       >>test_expm_mpi_build.log 2>&1; then
    TIMEOUT=""
    if command -v timeout >/dev/null 2>&1; then TIMEOUT="timeout 120"; fi
    if out=$(${TIMEOUT} "${LIBTOOL}" --mode=execute "${MPIRUN}" ${MPIRUN_FLAGS:-} \
               -np "${NPROCS}" ./test_expm_mpi.x 2>&1); then
      note "PASS test_expm_mpi (${NPROCS} processes): $(printf '%s\n' "${out}" | tail -n 1)"
    else
      note "FAIL test_expm_mpi (${NPROCS} processes; exit status 124 = timeout = hang)"
      printf '%s\n' "${out}" | grep -v '^  ok' | tail -n 20
      fail=1
    fi
  else
    note "FAIL test_expm_mpi: build failed"
    cat test_expm_mpi_build.log
    fail=1
  fi
  rm -f test_expm_mpi.o test_expm_mpi.x test_expm_mpi_build.log
fi

# The block solver on several processes (MPI build only): data which differ
# between the processes, and stop decisions which must be the same on all of
# them.
if [ -n "${WRAP_DEFS}" ]; then
  MPIRUN=${MPIRUN:-mpirun}
  NPROCS=${KOMEGA_TEST_NPROCS:-2}
  if ! command -v "${MPIRUN}" >/dev/null 2>&1; then
    note "SKIP test_block_mpi: ${MPIRUN} not found"
  elif ${WRAP_CC} ${CFLAGS} -I"${srcdir}/../src" -c "${srcdir}/test_block_mpi.c" \
         -o test_block_mpi.o >test_block_mpi_build.log 2>&1 &&
       "${LIBTOOL}" --mode=link --tag=FC ${FC} ${FCFLAGS} -o test_block_mpi.x \
         test_block_mpi.o "${top_builddir}/src/libkomega_block.la" \
         "${top_builddir}/src/libkomega.la" ${LAPACK_LIBS} \
         ${BLAS_LIBS} -lm >>test_block_mpi_build.log 2>&1; then
    TIMEOUT=""
    if command -v timeout >/dev/null 2>&1; then TIMEOUT="timeout 120"; fi
    if out=$(${TIMEOUT} "${LIBTOOL}" --mode=execute "${MPIRUN}" ${MPIRUN_FLAGS:-} \
               -np "${NPROCS}" ./test_block_mpi.x 2>&1); then
      note "PASS test_block_mpi (${NPROCS} processes): $(printf '%s\n' "${out}" | tail -n 1)"
    else
      note "FAIL test_block_mpi (${NPROCS} processes; exit status 124 = timeout = hang)"
      printf '%s\n' "${out}" | tail -n 20
      fail=1
    fi
  else
    note "FAIL test_block_mpi: build failed"
    cat test_block_mpi_build.log
    fail=1
  fi
  rm -f test_block_mpi.o test_block_mpi.x test_block_mpi_build.log
fi

# The example program of the tutorial (example/c/green_chain.c). It checks its
# own results against a direct solution and exits non-zero on a mismatch.
exdir="${srcdir}/../example/c"
rm -f green_chain_c.out
if ${CC} ${CFLAGS} -I"${srcdir}/../src" -c "${exdir}/green_chain.c" \
     -o green_chain.o >green_chain_build.log 2>&1 &&
   "${LIBTOOL}" --mode=link --tag=FC ${FC} ${FCFLAGS} -o green_chain.x \
     green_chain.o "${top_builddir}/src/libkomega.la" ${LAPACK_LIBS} ${BLAS_LIBS} \
     -lm >>green_chain_build.log 2>&1; then
  if out=$("${LIBTOOL}" --mode=execute ./green_chain.x 2>&1); then
    note "PASS example/c/green_chain: $(printf '%s\n' "${out}" | grep 'recalc')"
    # kept for example/python/green_chain.py (section 4), which compares its
    # numbers with this output
    printf '%s\n' "${out}" >green_chain_c.out
  else
    note "FAIL example/c/green_chain"
    printf '%s\n' "${out}" | tail -n 20
    fail=1
  fi
else
  note "FAIL example/c/green_chain: build failed"
  cat green_chain_build.log
  fail=1
fi
rm -f green_chain.o green_chain.x green_chain_build.log

# The Fortran example of the tutorial (example/fortran/green_chain.F90): the
# reverse-communication loop of the shifted BiCG solver, checked against a
# direct solution in the program itself. It writes the module file of its
# own module (chain) into the current directory.
if "${LIBTOOL}" --mode=link --tag=FC ${FC} ${FCFLAGS} -I"${top_builddir}/src" \
     -o green_chain_f.x "${srcdir}/../example/fortran/green_chain.F90" \
     "${top_builddir}/src/libkomega.la" ${LAPACK_LIBS} ${BLAS_LIBS} \
     >green_chain_f_build.log 2>&1; then
  if out=$("${LIBTOOL}" --mode=execute ./green_chain_f.x 2>&1); then
    note "PASS example/fortran/green_chain: $(printf '%s\n' "${out}" | grep 'max |G')"
  else
    note "FAIL example/fortran/green_chain"
    printf '%s\n' "${out}" | tail -n 20
    fail=1
  fi
else
  note "FAIL example/fortran/green_chain: build failed"
  cat green_chain_f_build.log
  fail=1
fi
rm -f green_chain_f.x green_chain_f_build.log green_chain.o chain.mod chain.MOD

# The examples of the solver objects (example/c/green_pair.c,
# example/fortran/green_pair.F90): two Green's functions in one process,
# compared with direct solutions.
if ${CC} ${CFLAGS} -I"${srcdir}/../src" -c "${exdir}/green_pair.c" \
     -o green_pair.o >green_pair_build.log 2>&1 &&
   "${LIBTOOL}" --mode=link --tag=FC ${FC} ${FCFLAGS} -o green_pair.x \
     green_pair.o "${top_builddir}/src/libkomega.la" ${LAPACK_LIBS} ${BLAS_LIBS} \
     -lm >>green_pair_build.log 2>&1; then
  if out=$("${LIBTOOL}" --mode=execute ./green_pair.x 2>&1); then
    note "PASS example/c/green_pair: $(printf '%s\n' "${out}" | grep '^2\.')"
  else
    note "FAIL example/c/green_pair"
    printf '%s\n' "${out}" | tail -n 20
    fail=1
  fi
else
  note "FAIL example/c/green_pair: build failed"
  cat green_pair_build.log
  fail=1
fi
rm -f green_pair.o green_pair.x green_pair_build.log

if "${LIBTOOL}" --mode=link --tag=FC ${FC} ${FCFLAGS} -I"${top_builddir}/src" \
     -o green_pair_f.x "${srcdir}/../example/fortran/green_pair.F90" \
     "${top_builddir}/src/libkomega.la" ${LAPACK_LIBS} ${BLAS_LIBS} \
     >green_pair_f_build.log 2>&1; then
  if out=$("${LIBTOOL}" --mode=execute ./green_pair_f.x 2>&1); then
    note "PASS example/fortran/green_pair: $(printf '%s\n' "${out}" | grep '^2\.')"
  else
    note "FAIL example/fortran/green_pair"
    printf '%s\n' "${out}" | tail -n 20
    fail=1
  fi
else
  note "FAIL example/fortran/green_pair: build failed"
  cat green_pair_f_build.log
  fail=1
fi
rm -f green_pair_f.x green_pair_f_build.log green_pair.o chain_pair.mod chain_pair.MOD \
      CHAIN_PAIR.mod

# The short Fortran examples of the other three solvers (shifted CG for a
# real symmetric and for a complex Hermitian matrix, shifted COCG): the
# reverse-communication loop only, checked against a direct solution in the
# program itself.
for ex in green_cg_r green_cg_c green_cocg; do
  if "${LIBTOOL}" --mode=link --tag=FC ${FC} ${FCFLAGS} -I"${top_builddir}/src" \
       -o ${ex}_f.x "${srcdir}/../example/fortran/${ex}.F90" \
       "${top_builddir}/src/libkomega.la" ${LAPACK_LIBS} ${BLAS_LIBS} \
       >${ex}_f_build.log 2>&1; then
    if out=$("${LIBTOOL}" --mode=execute ./${ex}_f.x 2>&1); then
      note "PASS example/fortran/${ex}: $(printf '%s\n' "${out}" | grep 'max |')"
    else
      note "FAIL example/fortran/${ex}"
      printf '%s\n' "${out}" | tail -n 20
      fail=1
    fi
  else
    note "FAIL example/fortran/${ex}: build failed"
    cat ${ex}_f_build.log
    fail=1
  fi
  rm -f ${ex}_f.x ${ex}_f_build.log ${ex}.o
done

# The MPI example of the tutorial (example/c/green_chain_mpi.c; MPI build
# only): the chain of green_chain.c distributed over the processes, on one
# process and on KOMEGA_TEST_NPROCS of them (under "timeout" or "gtimeout"
# when one of them exists: a hang is then a failure). The Green's function
# must agree with the direct solution for every number of processes.
if [ -n "${WRAP_DEFS}" ]; then
  MPIRUN=${MPIRUN:-mpirun}
  NPROCS=${KOMEGA_TEST_NPROCS:-2}
  if ! command -v "${MPIRUN}" >/dev/null 2>&1; then
    note "SKIP example/c/green_chain_mpi: ${MPIRUN} not found"
  elif ${WRAP_CC} ${CFLAGS} -I"${srcdir}/../src" -c "${exdir}/green_chain_mpi.c" \
         -o green_chain_mpi.o >green_chain_mpi_build.log 2>&1 &&
       "${LIBTOOL}" --mode=link --tag=FC ${FC} ${FCFLAGS} -o green_chain_mpi.x \
         green_chain_mpi.o "${top_builddir}/src/libkomega.la" ${LAPACK_LIBS} \
         ${BLAS_LIBS} -lm >>green_chain_mpi_build.log 2>&1; then
    # "gtimeout" is the name of GNU timeout on macOS (Homebrew coreutils).
    TIMEOUT=""
    for cand in timeout gtimeout; do
      if command -v "${cand}" >/dev/null 2>&1; then TIMEOUT="${cand} 120"; break; fi
    done
    for np in 1 "${NPROCS}"; do
      if out=$(${TIMEOUT} "${LIBTOOL}" --mode=execute "${MPIRUN}" ${MPIRUN_FLAGS:-} \
                 -np "${np}" ./green_chain_mpi.x 2>&1); then
        note "PASS example/c/green_chain_mpi: $(printf '%s\n' "${out}" | grep 'max |G')"
      else
        note "FAIL example/c/green_chain_mpi (${np} processes; exit status 124 = timeout = hang)"
        printf '%s\n' "${out}" | tail -n 20
        fail=1
      fi
    done
  else
    note "FAIL example/c/green_chain_mpi: build failed"
    cat green_chain_mpi_build.log
    fail=1
  fi
  rm -f green_chain_mpi.o green_chain_mpi.x green_chain_mpi_build.log
fi

# The example of the Sakurai-Sugiura routines (example/c/eigen_ss.c), which
# compares its results with the analytic eigenvalues of the chain.
if ${CC} ${CFLAGS} -I"${srcdir}/../src" -c "${exdir}/eigen_ss.c" \
     -o eigen_ss.o >eigen_ss_build.log 2>&1 &&
   "${LIBTOOL}" --mode=link --tag=FC ${FC} ${FCFLAGS} -o eigen_ss.x \
     eigen_ss.o "${top_builddir}/src/libkomega_ss.la" "${top_builddir}/src/libkomega.la" \
     ${LAPACK_LIBS} ${BLAS_LIBS} -lm >>eigen_ss_build.log 2>&1; then
  if out=$("${LIBTOOL}" --mode=execute ./eigen_ss.x 2>&1); then
    note "PASS example/c/eigen_ss: $(printf '%s\n' "${out}" | grep 'max |E')"
  else
    note "FAIL example/c/eigen_ss"
    printf '%s\n' "${out}" | tail -n 20
    fail=1
  fi
else
  note "FAIL example/c/eigen_ss: build failed"
  cat eigen_ss_build.log
  fail=1
fi
rm -f eigen_ss.o eigen_ss.x eigen_ss_build.log

# The example of komega_ss_diagnose (example/c/residue_rank.c): ranks of the
# summed residues of a degenerate excitation of a Heisenberg ring, compared
# with a dense diagonalization written out in the example.
if ${CC} ${CFLAGS} -I"${srcdir}/../src" -c "${exdir}/residue_rank.c" \
     -o residue_rank.o >residue_rank_build.log 2>&1 &&
   "${LIBTOOL}" --mode=link --tag=FC ${FC} ${FCFLAGS} -o residue_rank.x \
     residue_rank.o "${top_builddir}/src/libkomega_ss.la" "${top_builddir}/src/libkomega.la" \
     ${LAPACK_LIBS} ${BLAS_LIBS} -lm >>residue_rank_build.log 2>&1; then
  if out=$("${LIBTOOL}" --mode=execute ./residue_rank.x 2>&1) &&
     [ "$(printf '%s\n' "${out}" | tail -n 1)" = "OK" ]; then
    note "PASS example/c/residue_rank: ranks$(printf '%s\n' "${out}" | awk '/^\{/ {printf " %s %s", $1, $4}')"
  else
    note "FAIL example/c/residue_rank"
    printf '%s\n' "${out}" | tail -n 20
    fail=1
  fi
else
  note "FAIL example/c/residue_rank: build failed"
  cat residue_rank_build.log
  fail=1
fi
rm -f residue_rank.o residue_rank.x residue_rank_build.log

# The example of the kernel polynomial method (example/c/dos_kpm.c), which
# compares its results with the exact ones of the chain.
if ${CC} ${CFLAGS} -I"${srcdir}/../src" -c "${exdir}/dos_kpm.c" \
     -o dos_kpm.o >dos_kpm_build.log 2>&1 &&
   "${LIBTOOL}" --mode=link --tag=FC ${FC} ${FCFLAGS} -o dos_kpm.x \
     dos_kpm.o "${top_builddir}/src/libkomega.la" ${BLAS_LIBS} -lm \
     >>dos_kpm_build.log 2>&1; then
  if out=$("${LIBTOOL}" --mode=execute ./dos_kpm.x 2>&1); then
    note "PASS example/c/dos_kpm: $(printf '%s\n' "${out}" | grep 'max |rho')"
  else
    note "FAIL example/c/dos_kpm"
    printf '%s\n' "${out}" | tail -n 20
    fail=1
  fi
else
  note "FAIL example/c/dos_kpm: build failed"
  cat dos_kpm_build.log
  fail=1
fi
rm -f dos_kpm.o dos_kpm.x dos_kpm_build.log

# The example of the time evolution (example/c/evolve_chain.c), which compares
# its results with the analytic solution of the chain.
if ${CC} ${CFLAGS} -I"${srcdir}/../src" -c "${exdir}/evolve_chain.c" \
     -o evolve_chain.o >evolve_chain_build.log 2>&1 &&
   "${LIBTOOL}" --mode=link --tag=FC ${FC} ${FCFLAGS} -o evolve_chain.x \
     evolve_chain.o "${top_builddir}/src/libkomega_expm.la" "${top_builddir}/src/libkomega.la" \
     ${LAPACK_LIBS} ${BLAS_LIBS} -lm >>evolve_chain_build.log 2>&1; then
  if out=$("${LIBTOOL}" --mode=execute ./evolve_chain.x 2>&1); then
    note "PASS example/c/evolve_chain: $(printf '%s\n' "${out}" | grep 'products H v in all')"
  else
    note "FAIL example/c/evolve_chain"
    printf '%s\n' "${out}" | tail -n 20
    fail=1
  fi
else
  note "FAIL example/c/evolve_chain: build failed"
  cat evolve_chain_build.log
  fail=1
fi
rm -f evolve_chain.o evolve_chain.x evolve_chain_build.log

# The example of the block solver (example/c/eigen_block.c): degenerate
# eigenvalues of a ring, compared with the analytic ones.
if ${CC} ${CFLAGS} -I"${srcdir}/../src" -c "${exdir}/eigen_block.c" \
     -o eigen_block.o >eigen_block_build.log 2>&1 &&
   "${LIBTOOL}" --mode=link --tag=FC ${FC} ${FCFLAGS} -o eigen_block.x \
     eigen_block.o "${top_builddir}/src/libkomega_block.la" \
     "${top_builddir}/src/libkomega_ss.la" "${top_builddir}/src/libkomega.la" \
     ${LAPACK_LIBS} ${BLAS_LIBS} -lm >>eigen_block_build.log 2>&1; then
  if out=$("${LIBTOOL}" --mode=execute ./eigen_block.x 2>&1); then
    note "PASS example/c/eigen_block: $(printf '%s\n' "${out}" | grep 'max |E')"
  else
    note "FAIL example/c/eigen_block"
    printf '%s\n' "${out}" | tail -n 20
    fail=1
  fi
else
  note "FAIL example/c/eigen_block: build failed"
  cat eigen_block_build.log
  fail=1
fi
rm -f eigen_block.o eigen_block.x eigen_block_build.log

# The example of the block solver with deflation (example/c/spin_block.c):
# dependent right-hand sides, compared with separate solves of the columns.
if ${CC} ${CFLAGS} -I"${srcdir}/../src" -c "${exdir}/spin_block.c" \
     -o spin_block.o >spin_block_build.log 2>&1 &&
   "${LIBTOOL}" --mode=link --tag=FC ${FC} ${FCFLAGS} -o spin_block.x \
     spin_block.o "${top_builddir}/src/libkomega_block.la" \
     "${top_builddir}/src/libkomega.la" \
     ${LAPACK_LIBS} ${BLAS_LIBS} -lm >>spin_block_build.log 2>&1; then
  if out=$("${LIBTOOL}" --mode=execute ./spin_block.x 2>&1); then
    note "PASS example/c/spin_block: $(printf '%s\n' "${out}" | grep 'max |G')"
  else
    note "FAIL example/c/spin_block"
    printf '%s\n' "${out}" | tail -n 30
    fail=1
  fi
else
  note "FAIL example/c/spin_block: build failed"
  cat spin_block_build.log
  fail=1
fi
rm -f spin_block.o spin_block.x spin_block_build.log

# The example of a product H v with OpenMP target (example/c/green_square.c):
# the product against an independent one, and G_00 of the square lattice at 41
# frequencies against the exact result, for an even and an odd linear size.
# Here the product runs on the host (CFLAGS normally has no offloading
# option), so no GPU is needed. "gpu" must then be refused with exit status 3;
# it may only succeed when every product really ran on a device.
if ${CC} ${CFLAGS} -I"${srcdir}/../src" -c "${exdir}/green_square.c" \
     -o green_square.o >green_square_build.log 2>&1 &&
   "${LIBTOOL}" --mode=link --tag=FC ${FC} ${FCFLAGS} -o green_square.x \
     green_square.o "${top_builddir}/src/libkomega.la" ${LAPACK_LIBS} ${BLAS_LIBS} \
     -lm >>green_square_build.log 2>&1; then
  for gs_l in 8 9 64; do
    if out=$("${LIBTOOL}" --mode=execute ./green_square.x cpu ${gs_l} green_square.csv 2>&1) &&
       [ "$(wc -l < green_square.csv)" -eq 42 ]; then
      note "PASS example/c/green_square cpu ${gs_l}: $(printf '%s\n' "${out}" | grep 'iterations' | sed 's/^# *//' | tr -s ' '), $(printf '%s\n' "${out}" | grep 'max |G' | sed 's/^# *//' | tr -s ' ')"
    else
      note "FAIL example/c/green_square cpu ${gs_l}"
      printf '%s\n' "${out}" | tail -n 20
      fail=1
    fi
  done
  # 2 L^2 must fit in an int (the product indexes arrays of 2 L^2 doubles):
  # a larger L is refused as a wrong argument, before anything is allocated.
  out=$("${LIBTOOL}" --mode=execute ./green_square.x cpu 32768 2>&1) && gs_status=0 || gs_status=$?
  if [ "${gs_status}" -eq 2 ]; then
    note "PASS example/c/green_square refuses L = 32768 (exit status 2)"
  else
    note "FAIL example/c/green_square cpu 32768: exit status ${gs_status} (2 expected)"
    printf '%s\n' "${out}" | tail -n 20
    fail=1
  fi
  out=$("${LIBTOOL}" --mode=execute ./green_square.x gpu 8 2>&1) && gs_status=0 || gs_status=$?
  if [ "${gs_status}" -eq 3 ]; then
    note "PASS example/c/green_square gpu is refused without a device (exit status 3)"
  elif [ "${gs_status}" -eq 0 ] &&
       printf '%s\n' "${out}" | grep -q '(0 on the host)'; then
    note "PASS example/c/green_square gpu 8: every product ran on a device"
  else
    note "FAIL example/c/green_square gpu: exit status ${gs_status} (0 with all the products on a device, or 3, expected)"
    printf '%s\n' "${out}" | tail -n 20
    fail=1
  fi
else
  note "FAIL example/c/green_square: build failed"
  cat green_square_build.log
  fail=1
fi
rm -f green_square.o green_square.x green_square_build.log green_square.csv

# The example of libshiftk, the library of the sample program, called from C
# (example/c/shiftk_green.c with app/src/shiftk.h), compared with a direct
# solution. It does not call MPI_Init: in an MPI build the library runs
# serially, as it does when it is loaded from Python.
if ${CC} ${CFLAGS} -I"${srcdir}/../app/src" -c "${exdir}/shiftk_green.c" \
     -o shiftk_green.o >shiftk_green_build.log 2>&1 &&
   "${LIBTOOL}" --mode=link --tag=FC ${FC} ${FCFLAGS} -o shiftk_green.x \
     shiftk_green.o "${top_builddir}/app/src/libshiftk.la" \
     "${top_builddir}/src/libkomega.la" ${LAPACK_LIBS} ${BLAS_LIBS} \
     -lm >>shiftk_green_build.log 2>&1; then
  if out=$("${LIBTOOL}" --mode=execute ./shiftk_green.x 2>&1); then
    note "PASS example/c/shiftk_green: $(printf '%s\n' "${out}" | grep 'max |G')"
  else
    note "FAIL example/c/shiftk_green"
    printf '%s\n' "${out}" | tail -n 20
    fail=1
  fi
else
  note "FAIL example/c/shiftk_green: build failed"
  cat shiftk_green_build.log
  fail=1
fi
rm -f shiftk_green.o shiftk_green.x shiftk_green_build.log shiftk_green.log

# libshiftk on several processes (MPI build only; the spin chain needs a power
# of two, so the largest one up to KOMEGA_TEST_NPROCS is used):
#  - test_shiftk_mpi.c calls the library step by step after its own MPI_Init;
#  - ShiftK.out runs an interrupted calculation with a generated right hand
#    side vector and its restart, which reads output/RHSVec.dat<rank> on every
#    process. The result is compared with an uninterrupted calculation of one
#    process for the same vector (the files of the ranks joined in InVec);
#  - without the file of one rank the restart must stop on all the processes
#    (a hang is a timeout).
if [ -n "${WRAP_DEFS}" ]; then
  MPIRUN=${MPIRUN:-mpirun}
  SK_NPROCS=1
  while [ $((SK_NPROCS * 2)) -le "${KOMEGA_TEST_NPROCS:-2}" ]; do
    SK_NPROCS=$((SK_NPROCS * 2))
  done
  TIMEOUT=""
  if command -v timeout >/dev/null 2>&1; then TIMEOUT="timeout 120"; fi
  shiftk_exe="${top_builddir}/app/src/ShiftK.out"
  if ! command -v "${MPIRUN}" >/dev/null 2>&1; then
    note "SKIP test_shiftk_mpi, ShiftK.out on several processes: ${MPIRUN} not found"
  else
    if ${WRAP_CC} ${CFLAGS} -I"${srcdir}/../app/src" -c "${srcdir}/test_shiftk_mpi.c" \
         -o test_shiftk_mpi.o >test_shiftk_mpi_build.log 2>&1 &&
       "${LIBTOOL}" --mode=link --tag=FC ${FC} ${FCFLAGS} -o test_shiftk_mpi.x \
         test_shiftk_mpi.o "${top_builddir}/app/src/libshiftk.la" \
         "${top_builddir}/src/libkomega.la" ${LAPACK_LIBS} ${BLAS_LIBS} \
         -lm >>test_shiftk_mpi_build.log 2>&1; then
      rm -rf output
      if out=$(${TIMEOUT} "${LIBTOOL}" --mode=execute "${MPIRUN}" ${MPIRUN_FLAGS:-} \
                 -np "${SK_NPROCS}" ./test_shiftk_mpi.x 2>&1); then
        note "PASS test_shiftk_mpi (${SK_NPROCS} processes): $(printf '%s\n' "${out}" | tail -n 1)"
      else
        note "FAIL test_shiftk_mpi (${SK_NPROCS} processes; exit status 124 = timeout = hang)"
        printf '%s\n' "${out}" | tail -n 20
        fail=1
      fi
    else
      note "FAIL test_shiftk_mpi: build failed"
      cat test_shiftk_mpi_build.log
      fail=1
    fi
    rm -rf test_shiftk_mpi.o test_shiftk_mpi.x test_shiftk_mpi_build.log \
           test_shiftk_mpi.log output

    if [ ! -x "${shiftk_exe}" ]; then
      note "FAIL ShiftK.out on several processes: ${shiftk_exe} not built"
      fail=1
    else
      skdir=shiftk_mpi_work
      rm -rf "${skdir}"
      mkdir -p "${skdir}/par" "${skdir}/ser"
      sk_ham='&ham
  nsite = 6
  Jx = 1d0
  Jy = 1d0
  Jz = 0.8d0
  Dz = 0.3d0
/'
      sk_dyn='  nomega = 21
  omegamin = (-3d0, 0.1d0)
  omegamax = ( 3d0, 0.1d0)'
      printf '&filename\n/\n%s\n&cg\n  maxloops = 4\n  convfactor = 9\n/\n&dyn\n  calctype = "normal"\n%s\n  outrestart = .TRUE.\n/\n' \
        "${sk_ham}" "${sk_dyn}" > "${skdir}/par/step1.def"
      printf '&filename\n/\n%s\n&cg\n  maxloops = 300\n  convfactor = 9\n/\n&dyn\n  calctype = "restart"\n%s\n  outrestart = .TRUE.\n/\n' \
        "${sk_ham}" "${sk_dyn}" > "${skdir}/par/step2.def"
      printf '&filename\n  invec = "rhs_all.dat"\n/\n%s\n&cg\n  maxloops = 300\n  convfactor = 9\n/\n&dyn\n  calctype = "normal"\n%s\n/\n' \
        "${sk_ham}" "${sk_dyn}" > "${skdir}/ser/full.def"
      # the runs are in sub-directories: absolute paths
      sk_exe="$(cd "$(dirname "${shiftk_exe}")" && pwd)/ShiftK.out"
      sk_libtool="$(cd "$(dirname "${LIBTOOL}")" && pwd)/$(basename "${LIBTOOL}")"
      sk_run() {    # sk_run DIR NPROCS INPUT : the output in DIR/log.txt
        (cd "$1" && ${TIMEOUT} "${sk_libtool}" --mode=execute "${MPIRUN}" ${MPIRUN_FLAGS:-} \
           -np "$2" "${sk_exe}" "$3" >log.txt 2>&1)
      }
      sk_ok=yes
      sk_why=""
      if ! sk_run "${skdir}/par" "${SK_NPROCS}" step1.def ||
         ! grep -q "Not Converged in iteration" "${skdir}/par/log.txt"; then
        sk_ok=no; sk_why="the interrupted run"
      fi
      if [ "${sk_ok}" = yes ]; then
        sk_total=0
        r=0
        while [ "${r}" -lt "${SK_NPROCS}" ]; do
          f="${skdir}/par/output/RHSVec.dat${r}"
          if [ ! -s "${f}" ]; then sk_ok=no; sk_why="no output/RHSVec.dat${r}"; break; fi
          sk_total=$((sk_total + $(head -n 1 "${f}")))
          r=$((r + 1))
        done
      fi
      if [ "${sk_ok}" = yes ]; then
        { echo "${sk_total}"
          r=0
          while [ "${r}" -lt "${SK_NPROCS}" ]; do
            tail -n +2 "${skdir}/par/output/RHSVec.dat${r}"
            r=$((r + 1))
          done; } > "${skdir}/ser/rhs_all.dat"
        if ! sk_run "${skdir}/par" "${SK_NPROCS}" step2.def ||
           ! grep -q "Input Restart RHS Vector" "${skdir}/par/log.txt" ||
           ! grep -q "^ *Converged in iteration" "${skdir}/par/log.txt"; then
          sk_ok=no; sk_why="the restart"
        elif ! sk_run "${skdir}/ser" 1 full.def ||
             ! grep -q "^ *Converged in iteration" "${skdir}/ser/log.txt"; then
          sk_ok=no; sk_why="the uninterrupted run of one process"
        fi
      fi
      if [ "${sk_ok}" = yes ]; then
        # the files have 5 digits: one unit of the last one, relative to max|G|
        sk_diff=$(paste "${skdir}/par/output/dynamicalG.dat" "${skdir}/ser/output/dynamicalG.dat" |
          awk 'BEGIN { d = 0; m = 0; n = 0 }
               NF == 8 { n++
                 for (i = 3; i <= 4; i++) {
                   x = $i - $(i + 4); if (x < 0) x = -x; if (x > d) d = x
                   y = $(i + 4); if (y < 0) y = -y; if (y > m) m = y } }
               NF != 8 { n = -1000000 }
               END { if (n == 21 && m > 0 && d <= 2e-4 * m) printf "ok %.2e", d / m
                     else printf "bad %s %s %s", n, d, m }')
        case "${sk_diff}" in
          ok*) ;;
          *) sk_ok=no; sk_why="restart and uninterrupted run differ (${sk_diff})" ;;
        esac
      fi
      if [ "${sk_ok}" = yes ]; then
        note "PASS ShiftK.out restart with a generated vector (${SK_NPROCS} processes): max |dG| / max |G| = ${sk_diff#ok }"
      else
        note "FAIL ShiftK.out restart with a generated vector (${SK_NPROCS} processes): ${sk_why}"
        tail -n 20 "${skdir}/par/log.txt" 2>/dev/null
        fail=1
      fi
      # the file of the last rank is missing: every process must stop
      if [ "${sk_ok}" = yes ]; then
        sk_last=$((SK_NPROCS - 1))
        rm -f "${skdir}/par/output/RHSVec.dat${sk_last}"
        sk_run "${skdir}/par" "${SK_NPROCS}" step2.def
        sk_status=$?
        if [ "${sk_status}" -ne 0 ] && [ "${sk_status}" -ne 124 ] &&
           grep -q "Cannot read output/RHSVec.dat${sk_last}" "${skdir}/par/log.txt" &&
           ! grep -q "Converged in iteration" "${skdir}/par/log.txt"; then
          note "PASS ShiftK.out restart without output/RHSVec.dat${sk_last} is refused (${SK_NPROCS} processes, exit status ${sk_status})"
        else
          note "FAIL ShiftK.out restart without output/RHSVec.dat${sk_last} (${SK_NPROCS} processes): exit status ${sk_status} (124 = timeout = hang)"
          tail -n 20 "${skdir}/par/log.txt"
          fail=1
        fi
      fi
      rm -rf "${skdir}"
    fi
  fi
fi

# The templates of the Claude Code skill (skills/komega-integration): each is
# a complete program which compares its Green's function with an independent
# solution; the script also runs the failure cases (no adjoint product, header
# of an older release) and, in an MPI build, the MPI templates on several
# process counts. It tests the templates, not how an agent uses the skill.
note "----- skill komega-integration (templates) -----"
ki_src=$(cd "${srcdir}/.." && pwd)
ki_bld=$(cd "${top_builddir}" && pwd)
case "${LIBTOOL}" in
  /*) ki_libtool=${LIBTOOL} ;;
  *)  ki_libtool="$(pwd)/${LIBTOOL}" ;;
esac
ki_mpi=0
case " ${FCFLAGS} " in *" -D__MPI "*) ki_mpi=1 ;; esac
if CC="${CC}" FC="${FC}" CFLAGS="${CFLAGS}" FCFLAGS="${FCFLAGS}" KI_MPI=${ki_mpi} \
   KI_CPPFLAGS="-I${ki_src}/src" KI_FMODFLAGS="-I${ki_bld}/src" \
   KI_LINK="${ki_libtool} --mode=link --tag=FC ${FC} ${FCFLAGS}" \
   KI_LIBS="${ki_bld}/src/libkomega.la ${BLAS_LIBS} -lm" \
   KI_RUN="${ki_libtool} --mode=execute" \
   KI_PROBE="${ki_src}/src" KI_PROBE_LIB="${ki_bld}/src" \
   KI_NPROCS="${KOMEGA_SKILL_NPROCS:-1 2 3}" \
   sh "${ki_src}/skills/komega-integration/tests/run_template_tests.sh"; then
  :
else
  fail=1
fi

# 4. Python tests (optional): the C interface driven through ctypes and compared
# with dense direct solves (python/test_komega.py), and the ShiftK.out sample
# program run on the small "chain" samples (python/shiftk_tool.py check).
# They need python3 + numpy and the shared libkomega; when one of these is
# missing the step is skipped -- unless KOMEGA_REQUIRE_PYTHON=1 (set on Linux CI),
# which turns a skip into a failure.
PYTHON=${PYTHON:-python3}
pydir="${srcdir}/../python"
sampledir="${srcdir}/../app/sample"
skip_or_fail() {
  if [ "${KOMEGA_REQUIRE_PYTHON:-0}" = "1" ]; then
    note "FAIL $1 (KOMEGA_REQUIRE_PYTHON=1)"
    fail=1
  else
    note "SKIP $1"
  fi
}

note "----- Python tests (C interface via ctypes, ShiftK.out samples) -----"
komega_lib=""
for cand in "${top_builddir}/src/.libs/libkomega.so" \
            "${top_builddir}/src/.libs/libkomega.dylib"; do
  if [ -f "${cand}" ]; then komega_lib=${cand}; break; fi
done
if ! "${PYTHON}" -c "import numpy" >/dev/null 2>&1; then
  skip_or_fail "python tests: ${PYTHON} with numpy not available"
else
  if [ -z "${komega_lib}" ]; then
    skip_or_fail "test_komega.py: shared libkomega not built"
  elif ! KOMEGA_LIB="${komega_lib}" PYTHONPATH="${pydir}${PYTHONPATH:+:${PYTHONPATH}}" \
         "${PYTHON}" -c "import komega; komega.load()" >python_load.log 2>&1; then
    tail -n 2 python_load.log
    skip_or_fail "test_komega.py: cannot load libkomega (set KOMEGA_BLAS?)"
  elif KOMEGA_LIB="${komega_lib}" "${PYTHON}" "${pydir}/test_komega.py" \
         >python_test.log 2>&1; then
    note "PASS test_komega.py: $(grep '^Ran ' python_test.log) $(grep '^OK' python_test.log)"
  else
    note "FAIL test_komega.py"
    tail -n 40 python_test.log
    fail=1
  fi
  rm -f python_load.log python_test.log

  # The Python interface of the Green's functions (komega.green and
  # komega.BiCGObject, on the solver objects of the library): arguments,
  # errors in the products, release of the objects (python/test_green.py),
  # and its example (example/python/green_chain.py), which is compared with
  # numpy and with the numbers printed by the C example above.
  # (a missing libkomega was reported above)
  if [ -z "${komega_lib}" ]; then
    :
  elif ! KOMEGA_LIB="${komega_lib}" PYTHONPATH="${pydir}${PYTHONPATH:+:${PYTHONPATH}}" \
         "${PYTHON}" -c "import komega; komega.load()" >python_load.log 2>&1; then
    tail -n 2 python_load.log
    skip_or_fail "test_green.py: cannot load libkomega (set KOMEGA_BLAS?)"
  else
    if KOMEGA_LIB="${komega_lib}" "${PYTHON}" "${pydir}/test_green.py" \
         >python_test.log 2>&1; then
      note "PASS test_green.py: $(grep '^Ran ' python_test.log) $(grep '^OK' python_test.log)"
    else
      note "FAIL test_green.py"
      tail -n 40 python_test.log
      fail=1
    fi
    if [ ! -s green_chain_c.out ]; then
      note "FAIL example/python/green_chain.py: no output of example/c/green_chain to compare with"
      fail=1
    elif out=$(KOMEGA_LIB="${komega_lib}" "${PYTHON}" \
               "${srcdir}/../example/python/green_chain.py" --compare green_chain_c.out 2>&1) &&
       [ "$(printf '%s\n' "${out}" | tail -n 1)" = "OK" ]; then
      note "PASS example/python/green_chain.py: $(printf '%s\n' "${out}" | grep 'G_C')"
    else
      note "FAIL example/python/green_chain.py"
      printf '%s\n' "${out}" | tail -n 20
      fail=1
    fi
    # The same in a new virtual environment into which the module is
    # installed by pip (python/test_install.sh). It downloads numpy and
    # setuptools, so it runs on request only (KOMEGA_TEST_VENV=1).
    if [ "${KOMEGA_TEST_VENV:-0}" = "1" ]; then
      # (absolute paths: the script works in a directory of its own)
      abs_lib="$(cd "$(dirname "${komega_lib}")" && pwd)/$(basename "${komega_lib}")"
      if out=$(KOMEGA_LIB="${abs_lib}" KOMEGA_C_OUTPUT="$(pwd)/green_chain_c.out" \
                 PYTHON="${PYTHON}" sh "${pydir}/test_install.sh" "${pydir}" \
                 "${srcdir}/../example/python/green_chain.py" 2>&1); then
        note "$(printf '%s\n' "${out}" | tail -n 1)"
      else
        note "FAIL python/test_install.sh (KOMEGA_TEST_VENV=1)"
        printf '%s\n' "${out}" | tail -n 30
        fail=1
      fi
    fi
  fi
  rm -f python_load.log python_test.log
  # The Python example of the block solver with deflation
  # (python/spin_block.py), checked against dense solutions in the script.
  # (a missing libkomega was reported above; libkomega_block needs LAPACK)
  if [ -z "${komega_lib}" ]; then
    :
  elif ! KOMEGA_LIB="${komega_lib}" PYTHONPATH="${pydir}${PYTHONPATH:+:${PYTHONPATH}}" \
         "${PYTHON}" -c "import komega; komega.load_block()" >python_load.log 2>&1; then
    tail -n 2 python_load.log
    skip_or_fail "python/spin_block.py: cannot load libkomega_block (set KOMEGA_BLAS / KOMEGA_LAPACK?)"
  else
    if out=$(KOMEGA_LIB="${komega_lib}" "${PYTHON}" "${pydir}/spin_block.py" 2>&1); then
      note "PASS python/spin_block.py: $(printf '%s\n' "${out}" | grep 'max |G')"
    else
      note "FAIL python/spin_block.py"
      printf '%s\n' "${out}" | tail -n 30
      fail=1
    fi
  fi
  rm -f python_load.log

  # The Python example of komega.ss_diagnose (example/python/residue_rank.py),
  # the same calculation as example/c/residue_rank.c, checked against numpy.
  # (a missing libkomega was reported above; libkomega_ss needs LAPACK)
  if [ -z "${komega_lib}" ]; then
    :
  elif ! KOMEGA_LIB="${komega_lib}" PYTHONPATH="${pydir}${PYTHONPATH:+:${PYTHONPATH}}" \
         "${PYTHON}" -c "import komega; komega.load(); komega.load_ss()" >python_load.log 2>&1; then
    tail -n 2 python_load.log
    skip_or_fail "example/python/residue_rank.py: cannot load libkomega_ss (set KOMEGA_BLAS / KOMEGA_LAPACK?)"
  else
    if out=$(KOMEGA_LIB="${komega_lib}" "${PYTHON}" \
               "${srcdir}/../example/python/residue_rank.py" 2>&1) &&
       [ "$(printf '%s\n' "${out}" | tail -n 1)" = "OK" ]; then
      note "PASS example/python/residue_rank.py: ranks$(printf '%s\n' "${out}" | awk '/^\{/ {printf " %s %s", $1, $4}')"
    else
      note "FAIL example/python/residue_rank.py"
      printf '%s\n' "${out}" | tail -n 20
      fail=1
    fi
  fi
  rm -f python_load.log

  shiftk="${top_builddir}/app/src/ShiftK.out"
  if [ ! -x "${shiftk}" ]; then
    skip_or_fail "ShiftK.out samples: ${shiftk} not built (run make first)"
  else
    for sample in chain_real chain_complex from_file; do
      if out=$("${PYTHON}" "${pydir}/shiftk_tool.py" check \
                 "${sampledir}/${sample}" --shiftk "${shiftk}" 2>&1); then
        note "PASS ShiftK.out ${sample}: $(printf '%s\n' "${out}" | tail -n 1)"
      else
        note "FAIL ShiftK.out ${sample}"
        printf '%s\n' "${out}" | tail -n 15
        fail=1
      fi
    done
  fi

  # libshiftk (the library of ShiftK.out) driven from Python: python/shiftk.py
  # against ShiftK.out and dense solves, restart / recalc, the KPM and
  # Sakurai-Sugiura options, and the error codes (python/test_shiftk.py).
  shiftk_lib=""
  for cand in "${top_builddir}/app/src/.libs/libshiftk.so" \
              "${top_builddir}/app/src/.libs/libshiftk.dylib"; do
    if [ -f "${cand}" ]; then shiftk_lib=${cand}; break; fi
  done
  if [ -z "${komega_lib}" ] || [ -z "${shiftk_lib}" ]; then
    skip_or_fail "test_shiftk.py: shared libshiftk not built"
  elif [ ! -x "${shiftk}" ]; then
    skip_or_fail "test_shiftk.py: ${shiftk} not built (run make first)"
  elif ! KOMEGA_LIB="${komega_lib}" SHIFTK_LIB="${shiftk_lib}" PYTHONPATH="${pydir}${PYTHONPATH:+:${PYTHONPATH}}" \
         "${PYTHON}" -c "import shiftk; shiftk.load()" >python_load.log 2>&1; then
    tail -n 2 python_load.log
    skip_or_fail "test_shiftk.py: cannot load libshiftk (set KOMEGA_BLAS?)"
  elif KOMEGA_LIB="${komega_lib}" SHIFTK_LIB="${shiftk_lib}" SHIFTK_EXE="${shiftk}" \
         SHIFTK_SAMPLE="${sampledir}" "${PYTHON}" "${pydir}/test_shiftk.py" \
         >python_test.log 2>&1; then
    # "OK (skipped=N)" of unittest is shown too: a test case that skipped
    # itself must be visible in the log.
    note "PASS test_shiftk.py: $(grep '^Ran ' python_test.log) $(grep '^OK' python_test.log)"
  else
    note "FAIL test_shiftk.py"
    tail -n 40 python_test.log
    fail=1
  fi
  rm -f python_load.log python_test.log
fi

rm -f green_chain_c.out

note "==================================="
if [ $fail -ne 0 ]; then
  note "RESULT: FAIL"
  exit 1
fi
note "RESULT: PASS"
exit 0
