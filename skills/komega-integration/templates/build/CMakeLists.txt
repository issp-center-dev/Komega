# CMake build of a consumer of an installed Komega 3.0.0, which installs no
# CMake package file: the library and the header are searched by hand.
#
#   cmake -S . -B build -DKOMEGA_ROOT=/path/to/prefix
#   cmake --build build
#
# When the installed Komega does provide a package file (check with
# scripts/komega_probe.sh: "cmake package = yes"), use that instead of this
# search.  Public domain (CC0).
cmake_minimum_required(VERSION 3.13)
# Fortran is enabled so that the executable is linked with the Fortran
# run-time library that libkomega needs, even if all the sources are C.
project(komega_consumer LANGUAGES C Fortran)

set(KOMEGA_ROOT "/usr/local" CACHE PATH "Installation prefix of Komega")
find_path(KOMEGA_INCLUDE_DIR komega.h HINTS "${KOMEGA_ROOT}/include" NO_DEFAULT_PATH)
find_library(KOMEGA_LIBRARY komega HINTS "${KOMEGA_ROOT}/lib" "${KOMEGA_ROOT}/lib64" NO_DEFAULT_PATH)
if(NOT KOMEGA_INCLUDE_DIR OR NOT KOMEGA_LIBRARY)
  message(FATAL_ERROR "Komega not found below KOMEGA_ROOT=${KOMEGA_ROOT} "
                      "(looked for include/komega.h and lib/libkomega)")
endif()
if(NOT EXISTS "${KOMEGA_INCLUDE_DIR}/komega_wrap.h")
  message(FATAL_ERROR "${KOMEGA_INCLUDE_DIR} has no komega_wrap.h: this Komega is older "
                      "than 3.0.0. Use templates/c/komega_green_lowlevel.c instead.")
endif()
find_package(BLAS REQUIRED)
find_package(OpenMP COMPONENTS Fortran)

add_library(Komega_komega UNKNOWN IMPORTED)
set_target_properties(Komega_komega PROPERTIES
  IMPORTED_LOCATION "${KOMEGA_LIBRARY}"
  INTERFACE_INCLUDE_DIRECTORIES "${KOMEGA_INCLUDE_DIR}"
  IMPORTED_LINK_INTERFACE_LANGUAGES "Fortran")
target_link_libraries(Komega_komega INTERFACE ${BLAS_LIBRARIES})
if(OpenMP_Fortran_FOUND)
  target_link_libraries(Komega_komega INTERFACE OpenMP::OpenMP_Fortran)
endif()

add_executable(komega_green komega_green.c)
target_link_libraries(komega_green PRIVATE Komega_komega m)
# Link with the Fortran compiler (libkomega is Fortran)
set_target_properties(komega_green PROPERTIES LINKER_LANGUAGE Fortran)
# Find the shared library at run time
set_target_properties(komega_green PROPERTIES BUILD_RPATH "${KOMEGA_ROOT}/lib;${KOMEGA_ROOT}/lib64")
