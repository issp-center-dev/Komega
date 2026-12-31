# Builds the example programs of Komega with CMake, against an installed
# Komega found through its CMake package (lib/cmake/Komega):
#
#   cmake -S . -B build -DCMAKE_PREFIX_PATH=/path/to/install_dir
#   cmake --build build
#   ctest --test-dir build        (or: cd build && ctest)
#
# Give CMake the compilers that built the library, e.g.
# -DCMAKE_Fortran_COMPILER=mpif90 for a library built with MPI.
# The sources are those of ../c and ../fortran (see the tutorials of the
# manual); every program compares its result with a direct solution and
# returns a non-zero status on a disagreement.
cmake_minimum_required(VERSION 3.10)
project(komega_examples C Fortran)

# The core library is always part of the package; block, ss and expm are the
# libraries that need LAPACK.
find_package(Komega 3.0 CONFIG REQUIRED COMPONENTS block ss expm)
message(STATUS "Komega ${Komega_VERSION} in ${Komega_LIBRARY_DIR} (MPI: ${Komega_WITH_MPI})")

# Shifted BiCG and the kernel polynomial method: the core library only (BLAS).
add_executable(green_chain ../c/green_chain.c)
target_link_libraries(green_chain PRIVATE Komega::komega m)
add_executable(dos_kpm ../c/dos_kpm.c)
target_link_libraries(dos_kpm PRIVATE Komega::komega m)

# Fortran: the target also gives the directory of the module files.
add_executable(green_chain_f ../fortran/green_chain.F90)
target_link_libraries(green_chain_f PRIVATE Komega::komega)

# Sakurai-Sugiura method, time evolution, shifted block BiCG.
add_executable(eigen_ss ../c/eigen_ss.c)
target_link_libraries(eigen_ss PRIVATE Komega::ss Komega::komega m)
add_executable(evolve_chain ../c/evolve_chain.c)
target_link_libraries(evolve_chain PRIVATE Komega::expm m)
add_executable(eigen_block ../c/eigen_block.c)
target_link_libraries(eigen_block PRIVATE Komega::block Komega::ss m)

enable_testing()
foreach(example green_chain dos_kpm green_chain_f eigen_ss evolve_chain eigen_block)
  add_test(NAME ${example} COMMAND ${example})
endforeach()
