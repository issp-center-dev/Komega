#!/bin/sh
# komega_probe.sh - report what an installed Komega provides, from the files
# themselves (nothing is assumed from a version number).
#
#   sh komega_probe.sh PREFIX            (PREFIX/include and PREFIX/lib, lib64)
#   sh komega_probe.sh INCLUDEDIR LIBDIR (e.g. the source and the build src/
#                                         directory of a build tree; module
#                                         files are looked for in both)
#
# Output: "key = value" lines on stdout. Exit status: 0 if komega.h and
# libkomega were found, 1 otherwise. Nothing is written or changed.
# Public domain (CC0).

if [ $# -eq 1 ]; then
  inc="$1/include"
  libdirs="$1/lib $1/lib64"
  moddirs=""
elif [ $# -eq 2 ]; then
  inc="$1"
  libdirs="$2 $2/.libs"
  moddirs="$2"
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
         komega_bicg_getdiag komega_kpm_init komega_ss_eig komega_expm_init \
         komega_bbicg_init; do
  echo "declares ${f} = $(has "${f}" "${h}")"
done
echo "documents status code 5 (NaN/Inf) = $(has 'NaN or Inf appeared' "${h}")"

# Fortran module files (they belong to one compiler and one of its versions).
mods=""
moddir=""
for d in "${inc}" ${moddirs}; do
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
  echo "module_stamp = ${stamp:-unknown}"
fi

# Libraries.
libdir=""
for d in ${libdirs}; do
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
  # pkg-config / CMake package files (not installed by 3.0.0)
  pc=no
  [ -f "${libdir}/pkgconfig/komega.pc" ] && pc=yes
  echo "pkg-config file = ${pc}"
  cm=no
  for f in "${libdir}"/cmake/*omega*/*onfig.cmake; do [ -f "${f}" ] && cm=yes; done
  echo "cmake package = ${cm}"
fi

# Was the library built with MPI? It then refers to MPI_Allreduce.
mpi=unknown
if [ -n "${core}" ] && command -v nm >/dev/null 2>&1; then
  syms=$(nm -D "${core}" 2>/dev/null; nm "${core}" 2>/dev/null)
  if [ -n "${syms}" ]; then
    if printf '%s\n' "${syms}" | grep -qi 'mpi_allreduce'; then mpi=yes; else mpi=no; fi
    if printf '%s\n' "${syms}" | grep -q ' [TtW] _*komega_bicg_getdiag'; then
      echo "library defines komega_bicg_getdiag = yes"
    else
      echo "library defines komega_bicg_getdiag = no"
    fi
  fi
fi
echo "built_with_mpi = ${mpi}"

# Summary: which interface generation is this?
if [ "$(found "${inc}/komega_wrap.h")" = yes ] && [ "$(has komega_bicg_getdiag "${h}")" = yes ]; then
  echo "interface = 3.x (komega_wrap.h, status code 5, komega_bicg_getdiag, KPM/SS/expm/block as listed above)"
elif [ "$(found "${h}")" = yes ]; then
  echo "interface = before 3.0.0 (low-level routines of the four shifted solvers only; no komega_wrap.h, no NaN/Inf status)"
else
  echo "interface = not found"
fi

[ "$(found "${h}")" = yes ] && [ -n "${libdir}" ]
