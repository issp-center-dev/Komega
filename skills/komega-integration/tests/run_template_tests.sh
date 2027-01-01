#!/bin/sh
# Compile-and-run tests of the templates of the komega-integration skill.
# They test the TEMPLATES (and the probe script), not Claude: whether an
# agent applies the skill correctly is a separate, manual evaluation
# (see tests/README.md).
#
# Against an installed Komega:
#   KOMEGA=/path/to/prefix sh run_template_tests.sh
#   (CC, FC, CFLAGS, FCFLAGS, BLAS_LIBS as for example/c/Makefile; for an MPI
#    build of the library: KI_MPI=1 FC=mpif90 MPICC=mpicc MPIRUN=mpirun)
#
# From "make check" (test/run_tests.sh) the build tree is used instead:
#   KI_CPPFLAGS  -I flags of komega.h / komega_wrap.h
#   KI_FMODFLAGS -I flag of the Fortran module files
#   KI_LINK      link command (default: ${FC} ${FCFLAGS})
#   KI_LIBS      libraries (default: -L${KOMEGA}/lib -lkomega ${BLAS_LIBS} -lm)
#   KI_RUN       prefix of the run command (e.g. libtool --mode=execute)
#   KI_PROBE     first argument of komega_probe.sh (default: ${KOMEGA})
#   KI_PROBE_LIB its second argument (the library directory of a build tree)
#
# The paths given to this script (KOMEGA, the build tree) must not contain
# spaces: its variables are lists of flags, which the shell splits. What a
# user may meet with such a path is tested separately below: the probe
# script and templates/build/Makefile, through a link with a space.
#
# Exit status 0 if nothing failed. Lines start with PASS / FAIL / SKIP / NOTE.

here=$(cd "$(dirname "$0")" && pwd)
skill=$(cd "${here}/.." && pwd)
tc="${skill}/templates/c"
tf="${skill}/templates/fortran"

CC=${CC:-cc}
FC=${FC:-gfortran}
CFLAGS=${CFLAGS:--O2}
FCFLAGS=${FCFLAGS:--O2 -fopenmp}
BLAS_LIBS=${BLAS_LIBS:--lblas}
if [ -n "${KOMEGA:-}" ]; then
  libdir="${KOMEGA}/lib"
  [ -d "${libdir}" ] || libdir="${KOMEGA}/lib64"
  KI_CPPFLAGS=${KI_CPPFLAGS:--I${KOMEGA}/include}
  KI_FMODFLAGS=${KI_FMODFLAGS:--I${KOMEGA}/include}
  KI_LIBS=${KI_LIBS:--L${libdir} -lkomega ${BLAS_LIBS} -lm}
  KI_RUN=${KI_RUN:-env LD_LIBRARY_PATH=${libdir}:${LD_LIBRARY_PATH:-} DYLD_LIBRARY_PATH=${libdir}:${DYLD_LIBRARY_PATH:-}}
  KI_PROBE=${KI_PROBE:-${KOMEGA}}
fi
if [ -z "${KI_CPPFLAGS:-}" ] || [ -z "${KI_LIBS:-}" ]; then
  echo "usage: KOMEGA=/path/to/prefix sh $0   (or KI_CPPFLAGS, KI_FMODFLAGS, KI_LIBS)" >&2
  exit 2
fi
KI_LINK=${KI_LINK:-${FC} ${FCFLAGS}}
KI_RUN=${KI_RUN:-}
KI_FMODFLAGS=${KI_FMODFLAGS:-}
KI_MPI=${KI_MPI:-0}

fail=0
note() { printf '%s\n' "$*"; }

work=$(mktemp -d "${TMPDIR:-/tmp}/komega_skill_test.XXXXXX") || exit 1
trap 'rm -rf "${work}"' EXIT HUP INT TERM
cd "${work}" || exit 1

# build_c NAME SOURCE [extra -I flags]: object with CC, link with the Fortran compiler
build_c() {
  ${CC} ${CFLAGS} $3 ${KI_CPPFLAGS} -I"${tc}" -c "$2" -o "$1.o" >"$1.log" 2>&1 &&
  ${KI_LINK} -o "$1.x" "$1.o" ${KI_LIBS} >>"$1.log" 2>&1
}
# run_ok NAME LABEL [args]: run, expect exit 0 and a last line "OK"
run_ok() {
  name=$1; label=$2; shift 2
  if out=$(${KI_RUN} ./"${name}".x "$@" 2>&1) &&
     [ "$(printf '%s\n' "${out}" | tail -n 1)" = "OK" ]; then
    note "PASS skill: ${label}: $(printf '%s\n' "${out}" | grep 'max |G' | head -n 1)"
  else
    note "FAIL skill: ${label}"
    printf '%s\n' "${out}" | tail -n 20
    fail=1
  fi
}

# 1. The probe script describes the library under test as a 3.x interface.
if [ -n "${KI_PROBE:-}" ]; then
  # the same through a path with a space in it
  mkdir "probe dir" && ln -s "${KI_PROBE}" "probe dir/first arg"
  if [ -n "${KI_PROBE_LIB:-}" ]; then
    ln -s "${KI_PROBE_LIB}" "probe dir/second arg"
    set -- "${KI_PROBE}" "${KI_PROBE_LIB}"
    out2=$(sh "${skill}/scripts/komega_probe.sh" "probe dir/first arg" "probe dir/second arg" 2>&1)
  else
    set -- "${KI_PROBE}"
    out2=$(sh "${skill}/scripts/komega_probe.sh" "probe dir/first arg" 2>&1)
  fi
  if printf '%s\n' "${out2}" | grep -q '^interface = 3\.x' &&
     printf '%s\n' "${out2}" | grep -q '^lib_dir = probe dir/' &&
     printf '%s\n' "${out2}" | grep -qi '^fortran_modules = komega'; then
    note "PASS skill: komega_probe.sh with a space in the path"
  else
    note "FAIL skill: komega_probe.sh with a space in the path"
    printf '%s\n' "${out2}" | tail -n 30
    fail=1
  fi
  if out=$(sh "${skill}/scripts/komega_probe.sh" "$@" 2>&1) &&
     printf '%s\n' "${out}" | grep -q '^interface = 3\.x' &&
     printf '%s\n' "${out}" | grep -q '^komega_wrap.h = yes' &&
     printf '%s\n' "${out}" | grep -q '^suggested_link_line = '; then
    note "PASS skill: komega_probe.sh: $(printf '%s\n' "${out}" | grep '^built_with_mpi')"
  else
    note "FAIL skill: komega_probe.sh"
    printf '%s\n' "${out}" | tail -n 30
    fail=1
  fi
fi

# 2. C template with komega_wrap.h: 4-site chain (and 12 sites), against the
#    dense direct solution and the closed form; recalculation at new shifts.
if build_c green "${tc}/komega_green.c" ""; then
  run_ok green "templates/c/komega_green.c (4 sites)"
  run_ok green "templates/c/komega_green.c (12 sites)" 12
else
  note "FAIL skill: templates/c/komega_green.c: build failed"; cat green.log; fail=1
fi

# 3. C template with the low-level routines only.
if build_c lowlevel "${tc}/komega_green_lowlevel.c" ""; then
  run_ok lowlevel "templates/c/komega_green_lowlevel.c"
else
  note "FAIL skill: templates/c/komega_green_lowlevel.c: build failed"; cat lowlevel.log; fail=1
fi

# 4. Fortran template (reverse-communication loop).
if ${KI_LINK} ${KI_FMODFLAGS} -o green_f.x "${tf}/komega_host_checks.F90" \
     "${tf}/komega_green.F90" ${KI_LIBS} \
     >green_f.log 2>&1; then
  run_ok green_f "templates/fortran/komega_green.F90 (4 sites)"
  run_ok green_f "templates/fortran/komega_green.F90 (12 sites)" 12
else
  note "FAIL skill: templates/fortran/komega_green.F90: build failed"; cat green_f.log; fail=1
fi

# 5. Failure case: a non-Hermitian operator without an adjoint product.
if build_c nonherm "${here}/nonhermitian_check.c" ""; then
  if out=$(${KI_RUN} ./nonherm.x 2>&1) &&
     [ "$(printf '%s\n' "${out}" | tail -n 1)" = "OK" ]; then
    note "PASS skill: missing adjoint is detected: $(printf '%s\n' "${out}" | head -n 1)"
  else
    note "FAIL skill: tests/nonhermitian_check.c"; printf '%s\n' "${out}" | tail -n 20; fail=1
  fi
else
  note "FAIL skill: tests/nonhermitian_check.c: build failed"; cat nonherm.log; fail=1
fi

# 6. Failure case: headers of another release (komega.h of 2.0.0, which has
#    no komega_wrap.h). The probe must say so, the wrapper template must not
#    compile, and the low-level template must compile with the old header
#    (the routines it uses have the same arguments since 2.0.0).
old="${here}/fixtures/komega-2.0.0-include"
if out=$(sh "${skill}/scripts/komega_probe.sh" "${old}" "${old}" 2>&1); then
  note "FAIL skill: komega_probe.sh accepted a directory without libkomega"; fail=1
elif printf '%s\n' "${out}" | grep -q '^interface = before 3\.0\.0' &&
     printf '%s\n' "${out}" | grep -q '^komega_wrap.h = no'; then
  note "PASS skill: komega_probe.sh recognizes the 2.0.0 header: $(printf '%s\n' "${out}" | grep '^interface')"
else
  note "FAIL skill: komega_probe.sh on the 2.0.0 header"; printf '%s\n' "${out}"; fail=1
fi
if ${CC} ${CFLAGS} -I"${old}" -I"${tc}" -c "${tc}/komega_green.c" -o old_wrap.o >old_wrap.log 2>&1; then
  note "FAIL skill: komega_green.c compiled without komega_wrap.h"; fail=1
elif grep -q 'komega_wrap.h' old_wrap.log; then
  note "PASS skill: komega_green.c does not compile with the 2.0.0 header (komega_wrap.h is missing)"
else
  note "FAIL skill: unexpected error with the 2.0.0 header"; cat old_wrap.log; fail=1
fi
if ${CC} ${CFLAGS} -I"${old}" -c "${tc}/komega_green_lowlevel.c" -o old_low.o >old_low.log 2>&1 &&
   ${KI_LINK} -o old_low.x old_low.o ${KI_LIBS} >>old_low.log 2>&1; then
  run_ok old_low "komega_green_lowlevel.c compiled with the 2.0.0 header"
else
  note "FAIL skill: komega_green_lowlevel.c with the 2.0.0 header: build failed"; cat old_low.log; fail=1
fi

# 7. MPI templates: the same Green's function whatever the number of processes.
if [ "${KI_MPI}" = 1 ]; then
  MPICC=${MPICC:-mpicc}
  MPIRUN=${MPIRUN:-mpirun}
  if ! command -v "${MPICC}" >/dev/null 2>&1 || ! command -v "${MPIRUN}" >/dev/null 2>&1; then
    note "SKIP skill: MPI templates: ${MPICC} or ${MPIRUN} not found"
  else
    TIMEOUT=""
    if command -v timeout >/dev/null 2>&1; then TIMEOUT="timeout 120"; fi
    built=1
    if ! { ${MPICC} ${CFLAGS} ${KI_CPPFLAGS} -I"${tc}" -c "${tc}/komega_green_mpi.c" \
             -o green_mpi.o >green_mpi.log 2>&1 &&
           ${KI_LINK} -o green_mpi.x green_mpi.o ${KI_LIBS} >>green_mpi.log 2>&1; }; then
      note "FAIL skill: templates/c/komega_green_mpi.c: build failed"; cat green_mpi.log; fail=1; built=0
    fi
    if ! ${KI_LINK} -DUSE_MPI ${KI_FMODFLAGS} -o green_fmpi.x "${tf}/komega_green.F90" \
           ${KI_LIBS} >green_fmpi.log 2>&1; then
      note "FAIL skill: templates/fortran/komega_green.F90 -DUSE_MPI: build failed"; cat green_fmpi.log; fail=1; built=0
    fi
    if [ ${built} = 1 ]; then
      for exe in green_mpi green_fmpi; do
        bad=0
        nrun=0
        rm -f ref_12 ref_2
        for np in ${KI_NPROCS:-1 2 3}; do
          # 12 sites; and 2 sites, which leaves processes without any site
          for ns in 12 2; do
            if out=$(${TIMEOUT} ${KI_RUN} "${MPIRUN}" ${MPIRUN_FLAGS:-} -np "${np}" ./${exe}.x ${ns} 2>&1) &&
               [ "$(printf '%s\n' "${out}" | tail -n 1)" = "OK" ]; then
              # Re G, Im G of all the shifts must not depend on np (1e-9)
              printf '%s\n' "${out}" | awk 'NF == 6 { print $3, $4 }' >"val_${ns}_${np}"
              nrun=$((nrun + 1))
              if [ ! -s "val_${ns}_${np}" ]; then
                bad=1; note "  ${exe}: no values in the output with ${np} processes (${ns} sites)"
              elif [ ! -f "ref_${ns}" ]; then cp "val_${ns}_${np}" "ref_${ns}"
              elif ! paste "ref_${ns}" "val_${ns}_${np}" | awk '
                     { d1 = $1 - $3; d2 = $2 - $4; n++
                       if (NF != 4 || d1 > 1e-9 || d1 < -1e-9 || d2 > 1e-9 || d2 < -1e-9) bad = 1 }
                     END { exit (bad || n == 0) ? 1 : 0 }'; then
                bad=1; note "  ${exe}: values differ with ${np} processes (${ns} sites)"
              fi
            else
              bad=1
              note "  ${exe}: failed with ${np} processes, ${ns} sites (exit status 124 = timeout = hang)"
              printf '%s\n' "${out}" | tail -n 10
            fi
          done
        done
        if [ ${nrun} = 0 ]; then
          note "FAIL skill: ${exe}: nothing was run (KI_NPROCS = '${KI_NPROCS:-}')"; fail=1
        elif [ ${bad} = 0 ]; then
          note "PASS skill: ${exe} (processes: ${KI_NPROCS:-1 2 3}; 12 and 2 sites): same G for every number of processes"
        else
          note "FAIL skill: ${exe}"; fail=1
        fi
      done
    fi
  fi
fi

# 8. The "before" host projects of the manual evaluation still build and run
#    (they do not use Komega; see tests/README.md).
# (the sources may be read-only, as in "make distcheck")
if cp -r "${here}/fixtures/host_c" "${here}/fixtures/host_fortran" . &&
   chmod -R u+w host_c host_fortran &&
   (cd host_c && make CC="${CC}" >make.log 2>&1 && ./spinchain >run.log 2>&1) &&
   (cd host_fortran && make FC="${FC}" >make.log 2>&1 && ./ring >run.log 2>&1); then
  note "PASS skill: tests/fixtures/host_c and host_fortran build and run"
else
  note "FAIL skill: tests/fixtures/host_c or host_fortran"
  cat host_c/make.log host_c/run.log host_fortran/make.log host_fortran/run.log 2>/dev/null | tail -n 20
  fail=1
fi

# 9. Build files for a consumer project (need an installed prefix).
if [ -n "${KOMEGA:-}" ]; then
  mkdir consumer && cp "${tc}/komega_green.c" "${tc}/komega_host_checks.h" \
    "${tf}/komega_green.F90" "${tf}/komega_host_checks.F90" \
    "${skill}/templates/build/Makefile" consumer/
  # no loader path for libkomega here: the Makefile must have set the rpath
  # (an inherited loader path is kept, because BLAS may need it; if it names
  # the Komega directory itself, the run does not prove the rpath)
  case ":${LD_LIBRARY_PATH:-}:${DYLD_LIBRARY_PATH:-}:" in
    *":${KOMEGA}/lib:"*|*":${KOMEGA}/lib64:"*)
      note "NOTE skill: the loader path already contains ${KOMEGA}/lib: the rpath of the consumer builds is not tested by this run" ;;
  esac
  if (cd consumer && make KOMEGA="${KOMEGA}" CC="${CC}" FC="${FC}" \
        BLAS_LIBS="${BLAS_LIBS}" komega_green komega_green_f >make.log 2>&1 &&
        make KOMEGA="${KOMEGA}" run >run.log 2>&1 &&
        [ "$(tail -n 1 run.log)" = "OK" ] &&
        ./komega_green_f >run_f.log 2>&1 && [ "$(tail -n 1 run_f.log)" = "OK" ]); then
    note "PASS skill: templates/build/Makefile against the installed prefix"
  else
    note "FAIL skill: templates/build/Makefile"; cat consumer/make.log consumer/run.log 2>/dev/null | tail -n 20; fail=1
  fi
  # the same with a prefix whose name contains a space
  mkdir consumer_sp && ln -s "${KOMEGA}" "prefix dir" && cp "${tc}/komega_green.c" \
    "${tc}/komega_host_checks.h" "${tf}/komega_green.F90" "${tf}/komega_host_checks.F90" \
    "${skill}/templates/build/Makefile" consumer_sp/
  if (cd consumer_sp && make KOMEGA="${work}/prefix dir" CC="${CC}" FC="${FC}" \
        BLAS_LIBS="${BLAS_LIBS}" komega_green komega_green_f >make.log 2>&1 &&
        ./komega_green >run.log 2>&1 && [ "$(tail -n 1 run.log)" = "OK" ] &&
        ./komega_green_f >run_f.log 2>&1 && [ "$(tail -n 1 run_f.log)" = "OK" ]); then
    note "PASS skill: templates/build/Makefile with a space in the prefix"
  else
    note "FAIL skill: templates/build/Makefile with a space in the prefix"
    cat consumer_sp/make.log consumer_sp/run.log 2>/dev/null | tail -n 20; fail=1
  fi
  # the pkg-config route of the Makefile, when the installation has the file
  if [ -f "${libdir}/pkgconfig/komega.pc" ] && command -v "${PKG_CONFIG:-pkg-config}" >/dev/null 2>&1; then
    if (cd consumer_sp && make KOMEGA="${work}/prefix dir" CC="${CC}" FC="${FC}" \
          PKG_CONFIG="${PKG_CONFIG:-pkg-config}" komega_green_pc >make_pc.log 2>&1 &&
          ./komega_green_pc >run_pc.log 2>&1 && [ "$(tail -n 1 run_pc.log)" = "OK" ]); then
      note "PASS skill: templates/build/Makefile, pkg-config route (komega_green_pc, space in the prefix)"
    else
      note "FAIL skill: templates/build/Makefile, pkg-config route"
      cat consumer_sp/make_pc.log consumer_sp/run_pc.log 2>/dev/null | tail -n 20; fail=1
    fi
  else
    note "NOTE skill: no lib/pkgconfig/komega.pc in ${KOMEGA} (or no pkg-config): the pkg-config route of templates/build/Makefile is not tested"
  fi
  if command -v cmake >/dev/null 2>&1 && [ "${KI_MPI}" != 1 ]; then
    mkdir consumer_cmake && cp "${tc}/komega_green.c" "${tc}/komega_host_checks.h" consumer_cmake/ &&
      cp "${skill}/templates/build/CMakeLists.txt" consumer_cmake/
    if (cd consumer_cmake && cmake -S . -B build -DKOMEGA_ROOT="${KOMEGA}" \
          -DCMAKE_C_COMPILER="${CC}" -DCMAKE_Fortran_COMPILER="${FC}" \
          ${KI_CMAKE_ARGS:-} >cmake.log 2>&1 &&
        cmake --build build >>cmake.log 2>&1 &&
        out=$(./build/komega_green 2>&1) &&   # no loader path: BUILD_RPATH must do
        [ "$(printf '%s\n' "${out}" | tail -n 1)" = "OK" ]); then
      if grep -q "CMake package in" consumer_cmake/cmake.log; then
        note "PASS skill: templates/build/CMakeLists.txt against the installed prefix (CMake package of the installation)"
      else
        note "PASS skill: templates/build/CMakeLists.txt against the installed prefix (searched by hand)"
      fi
    else
      note "FAIL skill: templates/build/CMakeLists.txt"; tail -n 20 consumer_cmake/cmake.log; fail=1
    fi
    # The search by hand (Komega 2.0.0 / 3.0.0) must keep working: the same
    # project with the package file of the installation hidden.
    if grep -q "CMake package in" consumer_cmake/cmake.log 2>/dev/null; then
      hidden_ok=yes
      mkdir hidden_prefix hidden_prefix/lib && ln -s "${KOMEGA}/include" hidden_prefix/include || hidden_ok=no
      for f in "${libdir}"/libkomega*; do
        [ -e "${f}" ] && ln -s "${f}" hidden_prefix/lib/ || hidden_ok=no
      done
      mkdir consumer_cmake_hand && cp "${tc}/komega_green.c" "${tc}/komega_host_checks.h" \
        "${skill}/templates/build/CMakeLists.txt" consumer_cmake_hand/
      if [ "${hidden_ok}" = yes ] &&
         (cd consumer_cmake_hand && cmake -S . -B build -DKOMEGA_ROOT="${work}/hidden_prefix" \
            -DCMAKE_C_COMPILER="${CC}" -DCMAKE_Fortran_COMPILER="${FC}" \
            ${KI_CMAKE_ARGS:-} >cmake.log 2>&1 &&
          cmake --build build >>cmake.log 2>&1 &&
          ! grep -q "CMake package in" cmake.log &&
          out=$(./build/komega_green 2>&1) &&
          [ "$(printf '%s\n' "${out}" | tail -n 1)" = "OK" ]); then
        note "PASS skill: templates/build/CMakeLists.txt without a package file (searched by hand)"
      else
        note "FAIL skill: templates/build/CMakeLists.txt without a package file"; tail -n 20 consumer_cmake_hand/cmake.log; fail=1
      fi
    fi
  else
    note "SKIP skill: templates/build/CMakeLists.txt (no cmake, or an MPI build)"
  fi
else
  # not a skipped test of this mode: the build files are for an installation
  note "NOTE skill: templates/build (Makefile, CMakeLists.txt) is tested against an installed prefix only (KOMEGA=...)"
fi

if [ ${fail} -ne 0 ]; then
  note "RESULT skill: FAIL"
  exit 1
fi
note "RESULT skill: PASS"
exit 0
