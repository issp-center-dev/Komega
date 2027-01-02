#!/bin/sh
# komega_probe.sh - report what an installed Komega provides, from the files
# themselves (nothing is assumed from a version number).
#
#   sh komega_probe.sh PREFIX            (PREFIX/include and PREFIX/lib, lib64)
#   sh komega_probe.sh INCLUDEDIR LIBDIR (e.g. the source and the build src/
#                                         directory of a build tree; module
#                                         files are looked for in both)
#
# Set FC to the Fortran compiler of the host project to have its module
# format compared with the installed .mod files (default: gfortran).
#
# Output: "key = value" lines on stdout. Exit status: 0 if komega.h and
# libkomega were found, 1 otherwise. Nothing is changed (one empty module is
# compiled in a temporary directory, which is removed).
# Public domain (CC0).

if [ $# -eq 1 ]; then
  inc="$1/include"
  libdir1="$1/lib"
  libdir2="$1/lib64"
  moddir2=""
elif [ $# -eq 2 ]; then
  inc="$1"
  libdir1="$2"
  libdir2="$2/.libs"
  moddir2="$2"
else
  echo "usage: $0 PREFIX | $0 INCLUDEDIR LIBDIR" >&2
  exit 2
fi

found() { [ -f "$1" ] && echo yes || echo no; }
has() { # has PATTERN FILE
  [ -f "$2" ] && grep -q "$1" "$2" 2>/dev/null && echo yes || echo no
}

h="${inc}/komega.h"
echo "include_dir = ${inc}"
echo "komega.h = $(found "${h}")"
echo "komega_wrap.h = $(found "${inc}/komega_wrap.h")"
echo "komega_expm_wrap.h = $(found "${inc}/komega_expm_wrap.h")"
echo "shiftk.h = $(found "${inc}/shiftk.h")"

# Routines declared in the header: the only reliable list of the C interface.
for f in komega_bicg_init komega_cocg_init komega_cg_c_init komega_cg_r_init \
         komega_bicg_getdiag komega_kpm_init komega_ss_eig komega_ss_diagnose \
         komega_expm_init komega_bbicg_init komega_bbicg_init_defl; do
  echo "declares ${f} = $(has "${f}" "${h}")"
done
echo "documents status code 5 (NaN/Inf) = $(has 'NaN or Inf appeared' "${h}")"

# Fortran module files (they belong to one compiler and one of its versions).
mods=""
moddir=""
# (The directories are kept in separate variables and always quoted: a
# path may contain spaces.)
for d in "${inc}" "${moddir2}"; do
  [ -n "${d}" ] || continue
  for m in "${d}"/komega_*.mod "${d}"/KOMEGA_*.mod; do
    [ -f "${m}" ] && mods="${mods} $(basename "${m}")" && moddir="${d}"
  done
  [ -n "${mods}" ] && break
done
echo "fortran_modules =${mods:- none}"
first_mod=$(set -- ${mods}; echo "${1:-}")
if [ -n "${first_mod}" ]; then
  echo "module_dir = ${moddir}"
  stamp=$( (gzip -dc "${moddir}/${first_mod}" 2>/dev/null || cat "${moddir}/${first_mod}") \
           | head -c 200 | tr -d '\000' | head -n 1 | cut -c1-70)
  # Only the text header of gfortran is a stamp; the first bytes of a binary
  # module file of another compiler are not.
  case "${stamp}" in "GFORTRAN module version"*) ;; *) stamp="" ;; esac
  echo "module_stamp = ${stamp:-unknown}"
  # The stamp is the FORMAT of the module file, not the compiler release:
  # several gfortran releases share one number (e.g. gfortran 13 writes
  # '15'). What matters is whether the host compiler writes the same one, so
  # compile an empty module with it (FC, default gfortran) and compare.
  hostfc=${FC:-gfortran}
  if command -v "${hostfc}" >/dev/null 2>&1 &&
     tmp=$(mktemp -d "${TMPDIR:-/tmp}/komega_probe.XXXXXX" 2>/dev/null); then
    printf 'module komega_probe_m\nend module komega_probe_m\n' >"${tmp}/p.f90"
    hmod="${tmp}/komega_probe_m.mod"
    (cd "${tmp}" && "${hostfc}" -c p.f90 >/dev/null 2>&1)
    [ -f "${hmod}" ] || hmod="${tmp}/KOMEGA_PROBE_M.mod" # some compilers write upper case
    if [ -f "${hmod}" ]; then
      hstamp=$( (gzip -dc "${hmod}" 2>/dev/null || cat "${hmod}") \
                | head -c 200 | tr -d '\000' | head -n 1 | sed 's/ created from.*//' | cut -c1-70)
      echo "host_compiler = ${hostfc} ($("${hostfc}" --version 2>/dev/null | head -n 1))"
      case "${hstamp}" in "GFORTRAN module version"*) ;; *) hstamp="" ;; esac
      echo "host_compiler_module_stamp = ${hstamp:-unknown}"
      a=$(printf '%s' "${stamp}" | sed 's/ created from.*//')
      b=$(printf '%s' "${hstamp}" | sed 's/ created from.*//')
      if [ -z "${a}" ] || [ -z "${b}" ]; then
        echo "modules_usable_by_host_compiler = unknown (no readable stamp: compile a one-line program with USE komega_bicg)"
      elif [ "${a}" = "${b}" ]; then
        echo "modules_usable_by_host_compiler = yes (same module format)"
      else
        echo "modules_usable_by_host_compiler = no (different format: rebuild Komega with ${hostfc}, or see references/fortran-interface.md)"
      fi
    fi
    rm -rf "${tmp}" # the directory made above by mktemp, nothing else
  fi
fi

# Libraries.
libdir=""
for d in "${libdir1}" "${libdir2}"; do
  for f in "${d}"/libkomega.so "${d}"/libkomega.dylib "${d}"/libkomega.a; do
    if [ -f "${f}" ] || [ -L "${f}" ]; then libdir="${d}"; break 2; fi
  done
done
echo "lib_dir = ${libdir:-not found}"
core=""
if [ -n "${libdir}" ]; then
  for l in komega komega_ss komega_expm komega_block shiftk; do
    kinds=""
    [ -e "${libdir}/lib${l}.so" ] && kinds="${kinds} shared"
    [ -e "${libdir}/lib${l}.dylib" ] && kinds="${kinds} shared"
    [ -e "${libdir}/lib${l}.a" ] && kinds="${kinds} static"
    echo "lib${l} =${kinds:- no}"
  done
  for f in "${libdir}"/libkomega.so "${libdir}"/libkomega.dylib "${libdir}"/libkomega.a; do
    [ -e "${f}" ] && { core="${f}"; break; }
  done
  # pkg-config / CMake package files (installed after 3.0.0, not by 2.0.0 or
  # 3.0.0); templates/build uses them when they are there
  pc=no
  [ -f "${libdir}/pkgconfig/komega.pc" ] && pc=yes
  echo "pkg-config file = ${pc}"
  cm=no
  for f in "${libdir}"/cmake/*omega*/*onfig.cmake; do [ -f "${f}" ] && cm=yes; done
  echo "cmake package = ${cm}"
fi

# The file behind the shared library. Its numbers are the libtool interface
# version, not the release (2.0.0: libkomega.so.0.0.0, 3.0.0: .so.0.1.0);
# no release number is stored in the installed files.
if [ -n "${libdir}" ]; then
  for f in "${libdir}"/libkomega.so.*.*.* "${libdir}"/libkomega.*.dylib; do
    [ -f "${f}" ] && [ ! -L "${f}" ] && echo "shared_library_file = $(basename "${f}")"
  done
fi

# What the library needs at link time, from its symbols: MPI (it then refers
# to MPI_Allreduce), OpenMP (GOMP_* / omp_* / __kmpc_*), BLAS (zdotc, ...).
# BLAS is NOT recorded as a dependency of libkomega: the consumer must name it.
mpi=unknown
omp=unknown
if [ -n "${core}" ] && command -v nm >/dev/null 2>&1; then
  syms=$(nm -D "${core}" 2>/dev/null; nm "${core}" 2>/dev/null)
  if [ -n "${syms}" ]; then
    if printf '%s\n' "${syms}" | grep -qi 'mpi_allreduce'; then mpi=yes; else mpi=no; fi
    if printf '%s\n' "${syms}" | grep -Eq 'GOMP_|omp_get_|__kmpc_'; then omp=yes; else omp=no; fi
    blas=$(printf '%s\n' "${syms}" | awk '$1 == "U" { print $2 }' | sed 's/^_//' \
           | grep -Ei '^[sdcz](dot[cu]*|axpy|scal|copy|nrm2|gemv|gemm)_*$' | sort -u | tr '\n' ' ')
    echo "undefined_blas_symbols = ${blas:-none found}"
    if printf '%s\n' "${syms}" | grep -q ' [TtW] _*komega_bicg_getdiag'; then
      echo "library defines komega_bicg_getdiag = yes"
    else
      echo "library defines komega_bicg_getdiag = no"
    fi
  fi
fi
echo "built_with_mpi = ${mpi}"
echo "uses_openmp = ${omp}"
# Libraries recorded in the shared library (run-time of the Fortran compiler,
# OpenMP, MPI): they tell which compiler built it.
shared=""
for f in "${libdir}"/libkomega.so "${libdir}"/libkomega.dylib; do
  [ -n "${libdir}" ] && [ -e "${f}" ] && { shared="${f}"; break; }
done
if [ -n "${shared}" ]; then
  deps=""
  if command -v objdump >/dev/null 2>&1 && objdump -p "${shared}" 2>/dev/null | grep -q NEEDED; then
    # direct dependencies only
    deps=$(objdump -p "${shared}" 2>/dev/null | awk '$1 == "NEEDED" { print $2 }' | tr '\n' ' ')
  elif command -v ldd >/dev/null 2>&1; then
    deps=$(ldd "${shared}" 2>/dev/null | awk '{ print $1 }' | grep -Ev 'linux-vdso|ld-linux|^/' | tr '\n' ' ')
  elif command -v otool >/dev/null 2>&1; then
    deps=$(otool -L "${shared}" 2>/dev/null | awk 'NR > 2 { n = split($1, a, "/"); print a[n] }' | tr '\n' ' ')
  fi
  echo "shared_library_needs = ${deps:-unknown}"
fi
if [ -n "${libdir}" ]; then
  fcw="FC"
  [ "${mpi}" = yes ] && fcw="MPIFC (e.g. mpif90)"
  flag=""
  # gfortran spelling. Needed only when the library calls the OpenMP
  # run-time library itself (3.0.0 and 2.0.0 built with gfortran do not).
  [ "${omp}" = yes ] && flag=" -fopenmp"
  echo "suggested_link_line = ${fcw}${flag} objects -L\"${libdir}\" -lkomega BLAS -lm -Wl,-rpath,\"${libdir}\""
  echo "  (FC = the Fortran compiler that built the library; BLAS = the BLAS of this machine,"
  echo "   e.g. -lblas, -lopenblas or -L/dir -lopenblas; add LAPACK only for -lkomega_ss/_expm/_block)"
fi

# Summary: which interface generation is this?
if [ "$(found "${inc}/komega_wrap.h")" = yes ] && [ "$(has komega_bicg_getdiag "${h}")" = yes ]; then
  echo "interface = 3.x (komega_wrap.h, status code 5, komega_bicg_getdiag, KPM/SS/expm/block as listed above)"
elif [ "$(found "${h}")" = yes ]; then
  echo "interface = before 3.0.0 (low-level routines of the four shifted solvers only; no komega_wrap.h, no NaN/Inf status)"
else
  echo "interface = not found"
fi

[ "$(found "${h}")" = yes ] && [ -n "${libdir}" ]
