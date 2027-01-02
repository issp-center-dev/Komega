# Builds the example programs of Komega with CMake, against an installed
# Komega found through its CMake package (lib/cmake/Komega):
#
#   cmake -S . -B build -DCMAKE_PREFIX_PATH=/path/to/install_dir
#   cmake --build build
#   cd build && ctest --output-on-failure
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

# Solver objects: two solves in one process (C and Fortran).
add_executable(green_pair ../c/green_pair.c)
target_link_libraries(green_pair PRIVATE Komega::komega m)
add_executable(green_pair_f ../fortran/green_pair.F90)
target_link_libraries(green_pair_f PRIVATE Komega::komega)
# The other three shifted solvers in Fortran (shifted CG for a real symmetric
# and for a complex Hermitian matrix, shifted COCG).
foreach(example green_cg_r green_cg_c green_cocg)
  add_executable(${example} ../fortran/${example}.F90)
  target_link_libraries(${example} PRIVATE Komega::komega)
endforeach()

# Sakurai-Sugiura method, time evolution, shifted block BiCG.
add_executable(eigen_ss ../c/eigen_ss.c)
target_link_libraries(eigen_ss PRIVATE Komega::ss Komega::komega m)
add_executable(residue_rank ../c/residue_rank.c)
target_link_libraries(residue_rank PRIVATE Komega::ss Komega::komega m)
add_executable(evolve_chain ../c/evolve_chain.c)
target_link_libraries(evolve_chain PRIVATE Komega::expm m)
add_executable(eigen_block ../c/eigen_block.c)
target_link_libraries(eigen_block PRIVATE Komega::block Komega::ss m)
add_executable(spin_block ../c/spin_block.c)
target_link_libraries(spin_block PRIVATE Komega::block m)

# Product H v written with OpenMP target directives (tutorial "A
# matrix-vector product on a GPU (C, OpenMP target)"), built here for the host: the directives are compiled
# when the C compiler has OpenMP, and no offload option is given, so only
# "green_square cpu" can be run. For a GPU build see ../c/Makefile.
add_executable(green_square ../c/green_square.c)
target_link_libraries(green_square PRIVATE Komega::komega m)
find_package(OpenMP QUIET COMPONENTS C)
if(OpenMP_C_FOUND)
  target_link_libraries(green_square PRIVATE OpenMP::OpenMP_C)
endif()

# Vectors distributed over MPI processes (tutorial "Vectors distributed over
# MPI processes"): only with a library built with MPI. The test starts one
# process with the launcher CMake found (MPIEXEC_EXECUTABLE); for more
# processes run it by hand: mpirun -np 4 ./green_chain_mpi
# (Komega::komega carries the MPI targets of the enabled languages.)
if(Komega_WITH_MPI)
  add_executable(green_chain_mpi ../c/green_chain_mpi.c)
  target_link_libraries(green_chain_mpi PRIVATE Komega::komega m)
endif()

enable_testing()
foreach(example green_chain dos_kpm green_chain_f green_pair green_pair_f
                green_cg_r green_cg_c green_cocg
                eigen_ss residue_rank evolve_chain eigen_block spin_block)
  add_test(NAME ${example} COMMAND ${example})
endforeach()
add_test(NAME green_square COMMAND green_square cpu 8)
if(Komega_WITH_MPI)
  if(MPIEXEC_EXECUTABLE)
    add_test(NAME green_chain_mpi
             COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1 ${MPIEXEC_PREFLAGS}
                     $<TARGET_FILE:green_chain_mpi> ${MPIEXEC_POSTFLAGS})
  else()
    add_test(NAME green_chain_mpi COMMAND green_chain_mpi)
  endif()
  set_tests_properties(green_chain_mpi PROPERTIES TIMEOUT 120)
endif()
