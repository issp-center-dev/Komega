#!/bin/sh
#
# Use of the installed libraries from other projects ("make check" runs this
# after run_tests.sh): the pkg-config files (komega.pc, komega-block.pc,
# komega-ss.pc, komega-expm.pc) and the CMake package (find_package(Komega
# CONFIG), targets Komega::komega, Komega::block, Komega::ss, Komega::expm).
#
# The libraries, headers, module files and these files are installed from
# the build tree into a temporary directory (make install DESTDIR=...), i.e.
# to another place than the configured prefix: the CMake package finds its
# directories from its own location, pkg-config is given the new prefix.
# Small projects in a directory outside the source and build trees are then
# configured, built and run. Their programs are the example programs
# (example/c, example/fortran), which compare their results with direct
# solutions and return a non-zero status on a disagreement.
#
#   1. C program, CMake, core library
#   2. Fortran program, CMake, core library (module files)
#   3. C program, pkg-config, core library
#   4. Fortran program, pkg-config, core library
#   5. the programs of 1 and 3 are linked without LAPACK and without the
#      libraries that need it
#   6. block, ss and expm (CMake components and komega-*.pc)
#   7. static libraries (Komega_USE_STATIC_LIBS, pkg-config --static)
#   8. the installation moved to another directory
#   9. an unknown component and an incompatible version are refused with a
#      message that says why; an optional request for an MPI build is
#      "not found" without an error when MPI can not be found
#  10. MPI build: "make run_mpi" of the Makefile of the C examples
#
# Steps for which cmake or pkg-config is missing, and the checks of the
# libraries a program loads when neither readelf nor otool can list them, are
# reported as SKIP (the CI does not allow a SKIP line). Environment: srcdir, top_builddir, FC, FCFLAGS,
# CC, CFLAGS, LAPACK_LIBS, MAKE (set by test/Makefile.am); CMAKE, PKG_CONFIG
# choose the commands. KOMEGA_CONSUMER_KEEP=1 keeps the temporary directory.
# Step 10 also uses BLAS_LIBS, MPICC, MPIRUN, MPIRUN_FLAGS and
# KOMEGA_TEST_NPROCS, as test/run_tests.sh does.
#
srcdir=${srcdir:-.}
top_builddir=${top_builddir:-..}
FC=${FC:-gfortran}
CC=${CC:-cc}
MAKE=${MAKE:-make}
CMAKE=${CMAKE:-cmake}
# CC and FC may be commands with arguments ("gcc -std=c99"): the shell splits
# them where they are run, and CMake takes them from the environment, where
# it accepts such a command (not in CMAKE_C_COMPILER).
export CC FC
PKG_CONFIG=${PKG_CONFIG:-pkg-config}

fail=0
note() { printf '%s\n' "$*"; }
# pass_or_fail STATUS NAME LOG: report, and show the end of the log on failure.
pass_or_fail() {
  if [ "$1" -eq 0 ]; then
    note "PASS consumer: $2"
  else
    note "FAIL consumer: $2"
    [ -n "$3" ] && [ -f "$3" ] && tail -n 30 "$3"
    fail=1
  fi
}

have_cmake=no
have_pc=no
command -v "${CMAKE}" >/dev/null 2>&1 && have_cmake=yes
command -v "${PKG_CONFIG}" >/dev/null 2>&1 && have_pc=yes
if [ ${have_cmake} = no ] && [ ${have_pc} = no ]; then
  note "SKIP consumer tests (neither cmake nor pkg-config found)"
  exit 0
fi

srcdir=$(cd "${srcdir}" && pwd)
top_builddir=$(cd "${top_builddir}" && pwd)
# The installation step (libtool --mode=install with DESTDIR) and the plain
# $(pkg-config ...) expansions below need a directory without white space.
# (Step 8 moves the installation into a directory with a space on purpose.)
tmpbase=${TMPDIR:-/tmp}
case "${tmpbase}" in
  *[[:space:]]*)
    note "NOTE consumer tests: TMPDIR contains white space, /tmp is used instead"
    tmpbase=/tmp ;;
esac
work=$(mktemp -d "${tmpbase}/komega_consumer.XXXXXX") || exit 1
# The physical path, without "//" or symbolic links (TMPDIR of macOS has
# both): the paths below are compared and cut as strings.
work=$(cd "${work}" && pwd -P)
cleanup() {
  if [ "${KOMEGA_CONSUMER_KEEP:-0}" = 1 ]; then
    note "consumer tests: files kept in ${work}"
  else
    rm -rf "${work}"
  fi
}
trap cleanup EXIT

# --- Install into a temporary directory ------------------------------------
stage="${work}/stage"
if ! (cd "${top_builddir}/src" && ${MAKE} install DESTDIR="${stage}") \
     >"${work}/install.log" 2>&1; then
  pass_or_fail 1 "make install DESTDIR=<tmp> in src" "${work}/install.log"
  exit 1
fi
config=$(find "${stage}" -name KomegaConfig.cmake | head -n 1)
pcfile=$(find "${stage}" -name komega.pc | head -n 1)
if [ -z "${config}" ] || [ -z "${pcfile}" ]; then
  pass_or_fail 1 "KomegaConfig.cmake and komega.pc are installed" "${work}/install.log"
  exit 1
fi
cmakedir=$(dirname "${config}")
libdir=$(cd "${cmakedir}/../.." && pwd -P)
pcdir=$(dirname "${pcfile}")
conf_prefix=$(sed -n 's/^prefix=//p' "${pcfile}")
root="${stage}${conf_prefix}"
with_mpi=$(sed -n 's/^with_mpi=//p' "${pcfile}")

# Nothing of the build or source tree may be written into the installed files.
# (The prefix itself may be below the build tree, as in "make distcheck".)
if cat "${cmakedir}"/*.cmake "${pcdir}"/komega*.pc | sed "s|${conf_prefix}||g" |
     grep -F -e "${top_builddir}" -e "${srcdir%/test}" >"${work}/paths.log" 2>&1; then
  pass_or_fail 1 "no path of the build tree in the installed files" "${work}/paths.log"
else
  pass_or_fail 0 "no path of the build tree in the installed files"
fi

# The installed files are used from the temporary directory, which needs
# libdir and includedir below the prefix (the configure default; the files
# then have no absolute directory). With another layout the files name the
# configured directories, where nothing is installed yet.
reloc=yes
grep -q '^exec_prefix=\${prefix}' "${pcfile}" || reloc=no
grep -q '^libdir=\${exec_prefix}' "${pcfile}" || reloc=no
grep -q '^includedir=\${prefix}' "${pcfile}" || reloc=no
if [ ${reloc} = no ]; then
  note "SKIP consumer tests (exec_prefix, libdir or includedir is not below the prefix: the installed files can not be used from the temporary directory)"
  if [ ${fail} -ne 0 ]; then
    note "RESULT (consumer tests): FAIL"
    exit 1
  fi
  note "RESULT (consumer tests): PASS"
  exit 0
fi

have_static=no
[ -f "${libdir}/libkomega.a" ] && have_static=yes
have_shared=no
for f in "${libdir}"/libkomega.so "${libdir}"/libkomega.dylib; do
  [ -f "$f" ] && have_shared=yes
done

# The shared libraries of the temporary directory at run time (pkg-config
# builds have no run path; CMake writes one).
LD_LIBRARY_PATH="${libdir}${LD_LIBRARY_PATH:+:${LD_LIBRARY_PATH}}"
DYLD_LIBRARY_PATH="${libdir}${DYLD_LIBRARY_PATH:+:${DYLD_LIBRARY_PATH}}"
export LD_LIBRARY_PATH DYLD_LIBRARY_PATH

exc="${srcdir}/../example/c"
exf="${srcdir}/../example/fortran"

# Shared libraries a program is linked with (one name per line). Status 2
# when no tool can read the program: an empty list then says nothing.
needed() {
  if command -v readelf >/dev/null 2>&1 && readelf -d "$1" >/dev/null 2>&1; then
    readelf -d "$1" | sed -n 's/.*(NEEDED).*\[\(.*\)\].*/\1/p'
  elif command -v otool >/dev/null 2>&1 && otool -L "$1" >/dev/null 2>&1; then
    otool -L "$1" | sed -n '2,$s/^[[:space:]]*\([^ ]*\).*/\1/p'
  else
    return 2
  fi
}
# core_only PROGRAM LINKLINE NAME: case 5.
core_only() {
  st=0
  : >"${work}/needed.log"
  if needed "$1" >"${work}/needed.all" 2>&1; then
    if grep -e komega_ss -e komega_expm -e komega_block -e lapack \
         "${work}/needed.all" >"${work}/needed.log" 2>&1; then
      st=1
    fi
  else
    note "SKIP consumer: $3: the libraries of the program can not be listed (no readelf or otool); only the link line is checked"
  fi
  for t in ${LAPACK_LIBS}; do
    case " ${BLAS_LIBS} " in *" $t "*) continue;; esac
    case " $2 " in *" $t "*) st=1; echo "link line has $t" >>"${work}/needed.log";; esac
  done
  case "$2" in *komega_ss*|*komega_expm*|*komega_block*)
    st=1; echo "link line: $2" >>"${work}/needed.log";; esac
  pass_or_fail ${st} "$3" "${work}/needed.log"
}
# static_only PROGRAM NAME: the program does not load a shared libkomega.
static_only() {
  if ! needed "$1" >"${work}/needed.all" 2>&1; then
    note "SKIP consumer: $2 (no readelf or otool to list the libraries of the program)"
  elif grep komega "${work}/needed.all" >"${work}/needed.log" 2>&1; then
    pass_or_fail 1 "$2" "${work}/needed.log"
  else
    pass_or_fail 0 "$2"
  fi
}

# --- CMake ------------------------------------------------------------------
# cmake_project DIR: configure and build the project in DIR/src into
# DIR/build; further arguments go to cmake. Output in DIR/log.
# (The functions of a sh script share their variables with the caller: these
# two do not use the name "d" of the callers.)
cmake_project() {
  cp_d=$1; shift
  mkdir -p "${cp_d}/build"
  (cd "${cp_d}/build" &&
   "${CMAKE}" "${cp_d}/src" -DCMAKE_BUILD_TYPE=Release "$@" &&
   "${CMAKE}" --build .) >"${cp_d}/log" 2>&1
}
# run_all DIR PROGRAM...: run the programs of DIR/build.
run_all() {
  ra_d=$1; shift
  for p in "$@"; do
    "${ra_d}/build/$p" >>"${ra_d}/log" 2>&1 || return 1
  done
}

# The languages of the C projects: with the static libraries of an MPI build
# the project also enables Fortran, as the manual says (the MPI libraries of
# Fortran are then found and the Fortran compiler links).
clangs="C"
if [ "${with_mpi}" = yes ] && [ ${have_shared} = no ]; then clangs="C Fortran"; fi

if [ ${have_cmake} = yes ]; then
  # 1. C, core library
  d="${work}/cmake_c"; mkdir -p "$d/src"; cp "${exc}/green_chain.c" "${exc}/dos_kpm.c" "$d/src"
  sed "s/@LANGS@/${clangs}/" >"$d/src/CMakeLists.txt" <<'EOF'
cmake_minimum_required(VERSION 3.10)
project(consumer_c @LANGS@)
find_package(Komega 3.0 CONFIG REQUIRED)
message(STATUS "Komega ${Komega_VERSION}: ${Komega_LIBRARIES}; MPI ${Komega_WITH_MPI}")
add_executable(green_chain green_chain.c)
target_link_libraries(green_chain PRIVATE Komega::komega m)
add_executable(dos_kpm dos_kpm.c)
target_link_libraries(dos_kpm PRIVATE ${Komega_LIBRARIES} m)
EOF
  cmake_project "$d" -DKomega_DIR="${cmakedir}" && run_all "$d" green_chain dos_kpm
  pass_or_fail $? "1. C program with CMake (Komega::komega): $(grep 'max |G - G_direct|' "$d/log" | tail -n 1)" "$d/log"
  if [ -f "$d/build/green_chain" ]; then
    core_only "$d/build/green_chain" "$(cat "$d/build/CMakeFiles/green_chain.dir/link.txt" 2>/dev/null)" \
      "5. CMake: the core library is linked without LAPACK"
  fi

  # 2. Fortran, core library
  d="${work}/cmake_f"; mkdir -p "$d/src"; cp "${exf}/green_chain.F90" "$d/src"
  cat >"$d/src/CMakeLists.txt" <<'EOF'
cmake_minimum_required(VERSION 3.10)
project(consumer_f Fortran)
find_package(Komega CONFIG REQUIRED COMPONENTS komega)
add_executable(green_chain green_chain.F90)
target_link_libraries(green_chain PRIVATE Komega::komega)
EOF
  cmake_project "$d" -DKomega_DIR="${cmakedir}" && run_all "$d" green_chain
  pass_or_fail $? "2. Fortran program with CMake (module files): $(grep 'max |G - G_direct|' "$d/log" | tail -n 1)" "$d/log"

  # 6. the libraries that need LAPACK
  d="${work}/cmake_more"; mkdir -p "$d/src"
  cp "${exc}/eigen_ss.c" "${exc}/evolve_chain.c" "${exc}/eigen_block.c" "$d/src"
  sed "s/@LANGS@/${clangs}/" >"$d/src/CMakeLists.txt" <<'EOF'
cmake_minimum_required(VERSION 3.10)
project(consumer_more @LANGS@)
find_package(Komega CONFIG REQUIRED COMPONENTS block ss expm)
add_executable(eigen_ss eigen_ss.c)
target_link_libraries(eigen_ss PRIVATE Komega::ss Komega::komega m)
add_executable(evolve_chain evolve_chain.c)
target_link_libraries(evolve_chain PRIVATE Komega::expm m)
add_executable(eigen_block eigen_block.c)
target_link_libraries(eigen_block PRIVATE Komega::block Komega::ss m)
EOF
  cmake_project "$d" -DKomega_DIR="${cmakedir}" && run_all "$d" eigen_ss evolve_chain eigen_block
  pass_or_fail $? "6. CMake components block, ss, expm (eigen_ss, evolve_chain, eigen_block)" "$d/log"

  # The CMake project installed with the examples (example/cmake): all
  # the example programs in C and in Fortran, run by ctest.
  d="${work}/cmake_example"; mkdir -p "$d/build"
  cp -R "${srcdir}/../example" "$d/example"
  (cd "$d/build" &&
   "${CMAKE}" "$d/example/cmake" -DCMAKE_BUILD_TYPE=Release \
     -DKomega_DIR="${cmakedir}" &&
   "${CMAKE}" --build . && ctest --output-on-failure) >"$d/log" 2>&1
  pass_or_fail $? "example/cmake (C and Fortran examples, ctest): $(grep 'tests passed' "$d/log" | tail -n 1)" "$d/log"

  # 7. static libraries. A C project links with the C compiler (the package
  # adds the Fortran run-time libraries). For an MPI build the project also
  # enables Fortran: its programs are then linked by the MPI Fortran compiler.
  if [ ${have_static} = yes ]; then
    d="${work}/cmake_static"; mkdir -p "$d/src"
    cp "${exc}/green_chain.c" "${exc}/eigen_block.c" "$d/src"
    if [ "${with_mpi}" = yes ]; then langs="C Fortran"; else langs="C"; fi
    cat >"$d/src/CMakeLists.txt" <<EOF
cmake_minimum_required(VERSION 3.10)
project(consumer_static ${langs})
set(Komega_USE_STATIC_LIBS ON)
find_package(Komega CONFIG REQUIRED COMPONENTS block ss)
add_executable(green_chain green_chain.c)
target_link_libraries(green_chain PRIVATE Komega::komega m)
add_executable(eigen_block eigen_block.c)
target_link_libraries(eigen_block PRIVATE Komega::block Komega::ss m)
EOF
    cmake_project "$d" -DKomega_DIR="${cmakedir}" && run_all "$d" green_chain eigen_block
    pass_or_fail $? "7. CMake with Komega_USE_STATIC_LIBS (project in ${langs}: core, block + ss)" "$d/log"
    df="${work}/cmake_static_f"; mkdir -p "$df/src"; cp "${exf}/green_chain.F90" "$df/src"
    cat >"$df/src/CMakeLists.txt" <<'EOF'
cmake_minimum_required(VERSION 3.10)
project(consumer_static_f Fortran)
set(Komega_USE_STATIC_LIBS ON)
find_package(Komega CONFIG REQUIRED)
add_executable(green_chain green_chain.F90)
target_link_libraries(green_chain PRIVATE Komega::komega)
EOF
    cmake_project "$df" -DKomega_DIR="${cmakedir}" && run_all "$df" green_chain
    pass_or_fail $? "7. CMake with Komega_USE_STATIC_LIBS (Fortran project)" "$df/log"
    [ -f "$d/build/green_chain" ] &&
      static_only "$d/build/green_chain" "7. CMake: the static C program does not load libkomega"
    [ -f "$df/build/green_chain" ] &&
      static_only "$df/build/green_chain" "7. CMake: the static Fortran program does not load libkomega"
  else
    note "PASS consumer: 7. no static libraries in this build (--disable-static): nothing to test with CMake"
  fi

  # 9. requests that must be refused, with the reason
  d="${work}/cmake_bad"; mkdir -p "$d/src"
  cat >"$d/src/CMakeLists.txt" <<'EOF'
cmake_minimum_required(VERSION 3.10)
project(consumer_bad NONE)
if(BAD STREQUAL "component")
  find_package(Komega CONFIG REQUIRED COMPONENTS block nosuch)
elseif(BAD STREQUAL "major")
  find_package(Komega 2.0 CONFIG REQUIRED)
elseif(BAD STREQUAL "newer")
  find_package(Komega 3.99 CONFIG REQUIRED)
endif()
EOF
  st=0
  if cmake_project "$d" -DKomega_DIR="${cmakedir}" -DBAD=component; then st=1; fi
  grep -q 'Komega has no component "nosuch"' "$d/log" || st=1
  grep -q 'block, ss, expm' "$d/log" || st=1
  pass_or_fail ${st} "9. CMake: an unknown component is refused and the components are listed" "$d/log"
  st=0
  for bad in major newer; do
    : >"$d/log"
    # The build directory is new each time: no cached result.
    mv "$d/build" "$d/build_$$_${bad}" 2>/dev/null
    if cmake_project "$d" -DKomega_DIR="${cmakedir}" -DBAD=${bad}; then st=1; fi
    grep -q -i 'version' "$d/log" || st=1
  done
  pass_or_fail ${st} "9. CMake: versions 2.0 (other major) and 3.99 (newer) are refused" "$d/log"

  # 9. the package of an MPI build where MPI can not be found: an optional
  # request (not REQUIRED) is answered with "not found", and CMake goes
  # on without an error. A copy of the package marked as an MPI build is used,
  # so that every build tests this; the file returns before it looks for the
  # libraries.
  # (Without the libraries the copy would be "not found" in any case: the
  # reason that CMake prints must name MPI.)
  d="${work}/cmake_nompi"; mkdir -p "$d/src" "$d/pkg"
  cp "${cmakedir}"/*.cmake "$d/pkg"
  sed 's/^set(Komega_WITH_MPI .*/set(Komega_WITH_MPI ON)/' "${cmakedir}/KomegaConfig.cmake" >"$d/pkg/KomegaConfig.cmake"
  cat >"$d/src/CMakeLists.txt" <<'EOF'
cmake_minimum_required(VERSION 3.10)
project(consumer_nompi C)
find_package(Komega CONFIG)
if(Komega_FOUND)
  message(FATAL_ERROR "Komega was found without MPI")
endif()
message(STATUS "optional Komega: not found")
EOF
  st=0
  grep -q '^set(Komega_WITH_MPI ON)' "$d/pkg/KomegaConfig.cmake" || st=1
  cmake_project "$d" -DKomega_DIR="$d/pkg" -DCMAKE_DISABLE_FIND_PACKAGE_MPI=TRUE || st=1
  grep -q 'optional Komega: not found' "$d/log" || st=1
  grep -q 'dependency MPI could not be found' "$d/log" || st=1
  pass_or_fail ${st} "9. CMake: an optional request for an MPI build without MPI gives \"not found\", no error" "$d/log"
else
  note "SKIP consumer tests with CMake (cmake not found)"
fi

# --- pkg-config -------------------------------------------------------------
# The files are relocated with --define-variable=prefix=...
pc() {
  PKG_CONFIG_PATH="${pcdir}" "${PKG_CONFIG}" --define-variable=prefix="${pc_prefix}" "$@"
}
# pc_c NAME SOURCE PACKAGES [--static]: compile with CC, link with LINKER.
pc_c() {
  ${CC} ${CFLAGS} $(pc --cflags $3) -c "$2" -o "${pcw}/$1.o" &&
  ${pc_linker} -o "${pcw}/$1" "${pcw}/$1.o" $(pc $4 --libs $3) -lm &&
  "${pcw}/$1"
}

if [ ${have_pc} = yes ]; then
  pc_prefix="${root}"
  pcw="${work}/pc"; mkdir -p "${pcw}"
  # The C compiler links the programs; the shared libkomega brings the
  # Fortran run-time libraries with it.
  pc_linker="${CC}"

  st=0
  [ "$(pc --modversion komega)" = "$(pc --modversion komega-block)" ] || st=1
  [ "$(pc --variable=moddir komega)" = "$(pc --variable=includedir komega)" ] || st=1
  ls "$(pc --variable=moddir komega)"/komega_bicg.* >/dev/null 2>&1 || st=1
  pass_or_fail ${st} "pkg-config: version $(pc --modversion komega), module directory with the module files"

  if [ ${have_shared} = yes ] || [ "${with_mpi}" != yes ]; then
    # 3. C, core library
    pc_c green_chain "${exc}/green_chain.c" komega >"${pcw}/c.log" 2>&1
    pass_or_fail $? "3. C program with pkg-config (komega): $(grep 'max |G - G_direct|' "${pcw}/c.log" | tail -n 1)" "${pcw}/c.log"
    [ -f "${pcw}/green_chain" ] &&
      core_only "${pcw}/green_chain" "$(pc --libs komega)" "5. pkg-config: the core library is linked without LAPACK"

    # 6. the libraries that need LAPACK
    { pc_c eigen_ss "${exc}/eigen_ss.c" "komega-ss komega" &&
      pc_c evolve_chain "${exc}/evolve_chain.c" komega-expm &&
      pc_c eigen_block "${exc}/eigen_block.c" "komega-block komega-ss"; } >"${pcw}/more.log" 2>&1
    pass_or_fail $? "6. pkg-config komega-ss, komega-expm, komega-block (eigen_ss, evolve_chain, eigen_block)" "${pcw}/more.log"
  fi

  # 4. Fortran, core library
  (cd "${pcw}" &&
   ${FC} ${FCFLAGS} $(pc --cflags komega) -o green_chain_f "${exf}/green_chain.F90" $(pc --libs komega) &&
   ./green_chain_f) >"${pcw}/f.log" 2>&1
  pass_or_fail $? "4. Fortran program with pkg-config (komega): $(grep 'max |G - G_direct|' "${pcw}/f.log" | tail -n 1)" "${pcw}/f.log"

  # 7. static: a copy of the installation that has the static libraries
  # only, so that -lkomega can not be the shared one. In an MPI build the
  # MPI Fortran compiler links (it adds the MPI libraries).
  if [ ${have_static} = yes ]; then
    sroot="${work}/static_root"
    slib="${sroot}${libdir#"${root}"}"
    mkdir -p "${slib}/pkgconfig"
    cp "${libdir}"/libkomega*.a "${slib}"
    cp "${pcdir}"/komega*.pc "${slib}/pkgconfig"
    inc=$(pc --variable=includedir komega)
    sinc="${sroot}${inc#"${root}"}"
    mkdir -p "$(dirname "${sinc}")"
    cp -R "${inc}" "${sinc}"
    pcdir_save="${pcdir}"; pcdir="${slib}/pkgconfig"; pc_prefix="${sroot}"
    pcw="${work}/pc_static"; mkdir -p "${pcw}"
    [ "${with_mpi}" = yes ] && pc_linker="${FC}"
    { pc_c green_chain "${exc}/green_chain.c" komega --static &&
      pc_c eigen_block "${exc}/eigen_block.c" "komega-block komega-ss" --static &&
      pc_c evolve_chain "${exc}/evolve_chain.c" komega-expm --static; } >"${pcw}/static.log" 2>&1
    pass_or_fail $? "7. pkg-config --static (C: komega, komega-block + komega-ss, komega-expm)" "${pcw}/static.log"
    [ -f "${pcw}/green_chain" ] &&
      static_only "${pcw}/green_chain" "7. pkg-config: the static program does not load libkomega"
    pcdir="${pcdir_save}"; pc_prefix="${root}"; pc_linker="${CC}"
  else
    note "PASS consumer: 7. no static libraries in this build (--disable-static): nothing to test with pkg-config"
  fi
else
  note "SKIP consumer tests with pkg-config (pkg-config not found)"
fi

# --- 10. the Makefile of the examples in an MPI build ------------------------
# The command of the tutorial "Vectors distributed over MPI processes", in a
# copy of example/c: "make ... run_mpi" builds green_chain_mpi.c with the MPI C
# compiler, links it with the MPI Fortran compiler (FC) and starts it on
# KOMEGA_TEST_NPROCS processes (under "timeout" or "gtimeout" when one of
# them exists: a hang is then a failure). The
# Makefile needs the layout prefix/include and prefix/lib.
if [ "${with_mpi}" = yes ]; then
  MPICC=${MPICC:-mpicc}
  MPIRUN=${MPIRUN:-mpirun}
  if ! command -v "${MPICC}" >/dev/null 2>&1 || ! command -v "${MPIRUN}" >/dev/null 2>&1; then
    note "SKIP consumer: 10. example/c/Makefile, make run_mpi (${MPICC} or ${MPIRUN} not found)"
  elif [ ! -f "${root}/include/komega.h" ] || [ "${libdir}" != "$(cd "${root}/lib" 2>/dev/null && pwd -P)" ]; then
    note "SKIP consumer: 10. example/c/Makefile, make run_mpi (the installation is not prefix/include and prefix/lib)"
  else
    d="${work}/make_mpi"; mkdir -p "$d"
    cp "${exc}/green_chain_mpi.c" "${exc}/Makefile" "$d"
    # "gtimeout" is the name of GNU timeout on macOS (Homebrew coreutils).
    TIMEOUT=""
    for cand in timeout gtimeout; do
      if command -v "${cand}" >/dev/null 2>&1; then TIMEOUT="${cand} 120"; break; fi
    done
    (cd "$d" &&
     ${MAKE} KOMEGA="${root}" MPICC="${MPICC}" FC="${FC}" FCFLAGS="${FCFLAGS}" CFLAGS="${CFLAGS}" \
       ${BLAS_LIBS:+"BLAS_LIBS=${BLAS_LIBS}"} MPIRUN="${TIMEOUT} ${MPIRUN} ${MPIRUN_FLAGS:-}" \
       NPROCS="${KOMEGA_TEST_NPROCS:-2}" run_mpi) >"$d/log" 2>&1
    pass_or_fail $? "10. example/c/Makefile, make run_mpi: $(grep 'max |G - G_direct|' "$d/log" | tail -n 1)" "$d/log"
  fi
fi

# --- 8. the whole installation moved ----------------------------------------
# The new directory has a space in its name: the package and the pkg-config
# files must give such paths as one argument each. (The shell splits the
# output of pkg-config again, which eval does with its quoting.)
moved="${work}/moved dir/opt"
mkdir -p "${work}/moved dir"
if mv "${root}" "${moved}"; then
  mlib="${moved}${libdir#"${root}"}"
  LD_LIBRARY_PATH="${mlib}:${LD_LIBRARY_PATH}"
  DYLD_LIBRARY_PATH="${mlib}:${DYLD_LIBRARY_PATH}"
  if [ ${have_cmake} = yes ]; then
    d="${work}/cmake_moved"; mkdir -p "$d/src"
    cp "${exc}/green_chain.c" "${exc}/dos_kpm.c" "${work}/cmake_c/src/CMakeLists.txt" "$d/src"
    cmake_project "$d" -DCMAKE_PREFIX_PATH="${moved}" -DKomega_DIR="${mlib}/cmake/Komega" &&
      run_all "$d" green_chain &&
      grep -q -F "${mlib}/libkomega" "$d/build/CMakeFiles/green_chain.dir/link.txt"
    pass_or_fail $? "8. CMake after moving the installation (directory with a space)" "$d/log"
  fi
  if [ ${have_pc} = yes ]; then
    pcdir="${mlib}/pkgconfig"; pc_prefix="${moved}"
    pcw="${work}/pc_moved"; mkdir -p "${pcw}"
    cp "${exf}/green_chain.F90" "${pcw}"
    (cd "${pcw}" &&
     eval "${FC} ${FCFLAGS} $(pc --cflags komega) -o green_chain_f green_chain.F90 $(pc --libs komega)" &&
     ./green_chain_f &&
     pc --libs komega | grep -q -F 'moved\ dir') >"${pcw}/log" 2>&1
    pass_or_fail $? "8. pkg-config after moving the installation (--define-variable=prefix, directory with a space)" "${pcw}/log"
  fi
else
  pass_or_fail 1 "8. move the installation"
fi

if [ ${fail} -ne 0 ]; then
  note "RESULT (consumer tests): FAIL"
  exit 1
fi
note "RESULT (consumer tests): PASS"
exit 0
