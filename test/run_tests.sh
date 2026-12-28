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
#   3. The C convenience layer komega_wrap.h (test_wrap.c), compared with a
#      direct solution, and the example programs
#      example/fortran/green_chain.F90, example/c/green_chain.c,
#      example/c/eigen_ss.c, example/c/dos_kpm.c, example/c/evolve_chain.c and
#      example/c/eigen_block.c; example/c/shiftk_green.c calls libshiftk, the
#      library of the sample program.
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

# 3. C convenience layer (komega_wrap.h).
# The object is compiled with the C compiler and linked with the Fortran
# compiler, which knows the Fortran (and MPI) run-time libraries libkomega
# needs.  When the library is built with MPI and an MPI C compiler is found,
# the test is built as an MPI program so that the MPI_Comm entry
# (komega_bicg_set_comm) is exercised as well; it runs as a single process.
note "----- C wrapper (komega_wrap.h) -----"
WRAP_CC=${CC}
WRAP_DEFS=""
case " ${FCFLAGS} " in
  *" -D__MPI "*)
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
if ${CC} ${CFLAGS} -I"${srcdir}/../src" -c "${exdir}/green_chain.c" \
     -o green_chain.o >green_chain_build.log 2>&1 &&
   "${LIBTOOL}" --mode=link --tag=FC ${FC} ${FCFLAGS} -o green_chain.x \
     green_chain.o "${top_builddir}/src/libkomega.la" ${LAPACK_LIBS} ${BLAS_LIBS} \
     -lm >>green_chain_build.log 2>&1; then
  if out=$("${LIBTOOL}" --mode=execute ./green_chain.x 2>&1); then
    note "PASS example/c/green_chain: $(printf '%s\n' "${out}" | grep 'recalc')"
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

# 4. Python tests (optional): the C interface driven through ctypes and compared
# with dense direct solves (python/test_komega.py), and the ShiftK.out sample
# program run on the small "chain" samples (python/shiftk_tool.py check).
# They need python3 + numpy and the shared libkomega; when one of these is
# missing the step is skipped -- unless KOMEGA_REQUIRE_PYTHON=1 (set on CI),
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
  elif ! KOMEGA_LIB="${komega_lib}" PYTHONPATH="${pydir}" \
         "${PYTHON}" -c "import komega; komega.load()" >python_load.log 2>&1; then
    tail -n 2 python_load.log
    skip_or_fail "test_komega.py: cannot load libkomega (set KOMEGA_BLAS?)"
  elif KOMEGA_LIB="${komega_lib}" "${PYTHON}" "${pydir}/test_komega.py" \
         >python_test.log 2>&1; then
    note "PASS test_komega.py: $(grep '^Ran ' python_test.log)"
  else
    note "FAIL test_komega.py"
    tail -n 40 python_test.log
    fail=1
  fi
  rm -f python_load.log python_test.log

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
  elif ! KOMEGA_LIB="${komega_lib}" SHIFTK_LIB="${shiftk_lib}" PYTHONPATH="${pydir}" \
         "${PYTHON}" -c "import shiftk; shiftk.load()" >python_load.log 2>&1; then
    tail -n 2 python_load.log
    skip_or_fail "test_shiftk.py: cannot load libshiftk (set KOMEGA_BLAS?)"
  elif KOMEGA_LIB="${komega_lib}" SHIFTK_LIB="${shiftk_lib}" SHIFTK_EXE="${shiftk}" \
         SHIFTK_SAMPLE="${sampledir}" "${PYTHON}" "${pydir}/test_shiftk.py" \
         >python_test.log 2>&1; then
    note "PASS test_shiftk.py: $(grep '^Ran ' python_test.log)"
  else
    note "FAIL test_shiftk.py"
    tail -n 40 python_test.log
    fail=1
  fi
  rm -f python_load.log python_test.log
fi

note "==================================="
if [ $fail -ne 0 ]; then
  note "RESULT: FAIL"
  exit 1
fi
note "RESULT: PASS"
exit 0
