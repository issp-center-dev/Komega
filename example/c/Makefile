# Builds the examples against an installed Komega:
#
#   make KOMEGA=/path/to/install_dir            (green_chain)
#   make KOMEGA=/path/to/install_dir green_pair (solver objects, komega_bicg_green)
#   make KOMEGA=/path/to/install_dir eigen_ss   (needs LAPACK: LAPACK_LIBS=...)
#   make KOMEGA=/path/to/install_dir residue_rank   (needs LAPACK as well)
#   make KOMEGA=/path/to/install_dir dos_kpm
#   make KOMEGA=/path/to/install_dir evolve_chain   (needs LAPACK as well)
#   make KOMEGA=/path/to/install_dir eigen_block    (needs LAPACK as well)
#   make KOMEGA=/path/to/install_dir spin_block     (needs LAPACK as well)
#   make KOMEGA=/path/to/install_dir shiftk_green   (libshiftk; needs LAPACK as well)
#   make KOMEGA=/path/to/install_dir green_square   (product H v with OpenMP target;
#                                                    for a GPU see OFFLOAD_FLAGS below)
#   make KOMEGA=/path/to/install_dir MPICC=mpicc FC=mpif90 green_chain_mpi
#                                                   (vectors distributed over MPI
#                                                    processes; library built with MPI)
#
# The object is compiled with the C compiler and linked with the Fortran
# compiler that built libkomega, which adds the Fortran run-time libraries.
# For an MPI build of the library use e.g. "make FC=mpif90".

KOMEGA = /usr/local
CC = cc
CFLAGS = -O2
FC = gfortran
FCFLAGS = -fopenmp
BLAS_LIBS = -lblas
# eigen_ss, residue_rank, evolve_chain, eigen_block, spin_block and shiftk_green only (libkomega_ss,
# libkomega_expm, libkomega_block and libshiftk need LAPACK)
LAPACK_LIBS = -llapack
# green_chain_mpi only: the MPI C compiler, the launcher and the number of
# processes of "make run_mpi". Link with the MPI Fortran compiler (FC=mpif90).
MPICC = mpicc
MPIRUN = mpirun
NPROCS = 2
# green_square only: options of the C compiler and of the link step which
# enable OpenMP offloading to a GPU.  Empty: the product H v runs on the host
# and "green_square gpu" is refused.  Examples (see the tutorial):
#   GCC          OFFLOAD_FLAGS="-fopenmp -foffload=nvptx-none"
#   Clang        CC=clang OFFLOAD_FLAGS="-fopenmp --offload-arch=native"   and
#                SQUARE_LD, SQUARE_LIBS below
#   NVIDIA HPC   CC=nvc FC=nvfortran FCFLAGS= OFFLOAD_FLAGS=-mp=gpu   (not tried)
# make does not rebuild when only these variables change: remove green_square
# and green_square.o first.
OFFLOAD_FLAGS =
# Link command of green_square.  With a C compiler of another family than the
# Fortran compiler which built libkomega, link with the C compiler and name the
# Fortran run-time libraries, e.g. SQUARE_LD="clang" SQUARE_LIBS="-lgfortran -lgomp".
SQUARE_LD = $(FC) $(FCFLAGS)
SQUARE_LIBS =
# Linear size of the lattice in "make run_square" / "make run_square_gpu"
SQUARE_L = 64

green_chain: green_chain.o
	$(FC) $(FCFLAGS) -o $@ green_chain.o -L$(KOMEGA)/lib -lkomega $(BLAS_LIBS) -lm

green_chain.o: green_chain.c
	$(CC) $(CFLAGS) -I$(KOMEGA)/include -c green_chain.c

run: green_chain
	LD_LIBRARY_PATH=$(KOMEGA)/lib:$$LD_LIBRARY_PATH ./green_chain

# Solver objects, two solves in one process: "make green_pair" / "make run_pair"
green_pair: green_pair.o
	$(FC) $(FCFLAGS) -o $@ green_pair.o -L$(KOMEGA)/lib -lkomega $(BLAS_LIBS) -lm

green_pair.o: green_pair.c
	$(CC) $(CFLAGS) -I$(KOMEGA)/include -c green_pair.c

run_pair: green_pair
	LD_LIBRARY_PATH=$(KOMEGA)/lib:$$LD_LIBRARY_PATH ./green_pair

# Sakurai-Sugiura example: "make eigen_ss" / "make run_ss"
eigen_ss: eigen_ss.o
	$(FC) $(FCFLAGS) -o $@ eigen_ss.o -L$(KOMEGA)/lib -lkomega_ss -lkomega \
	  $(LAPACK_LIBS) $(BLAS_LIBS) -lm

eigen_ss.o: eigen_ss.c
	$(CC) $(CFLAGS) -I$(KOMEGA)/include -c eigen_ss.c

run_ss: eigen_ss
	LD_LIBRARY_PATH=$(KOMEGA)/lib:$$LD_LIBRARY_PATH ./eigen_ss

# Diagnosis of the poles (komega_ss_diagnose): "make residue_rank" / "make run_rank"
residue_rank: residue_rank.o
	$(FC) $(FCFLAGS) -o $@ residue_rank.o -L$(KOMEGA)/lib -lkomega_ss -lkomega \
	  $(LAPACK_LIBS) $(BLAS_LIBS) -lm

residue_rank.o: residue_rank.c
	$(CC) $(CFLAGS) -I$(KOMEGA)/include -c residue_rank.c

run_rank: residue_rank
	LD_LIBRARY_PATH=$(KOMEGA)/lib:$$LD_LIBRARY_PATH ./residue_rank

# Kernel polynomial method example: "make dos_kpm" / "make run_kpm"
dos_kpm: dos_kpm.o
	$(FC) $(FCFLAGS) -o $@ dos_kpm.o -L$(KOMEGA)/lib -lkomega $(BLAS_LIBS) -lm

dos_kpm.o: dos_kpm.c
	$(CC) $(CFLAGS) -I$(KOMEGA)/include -c dos_kpm.c

run_kpm: dos_kpm
	LD_LIBRARY_PATH=$(KOMEGA)/lib:$$LD_LIBRARY_PATH ./dos_kpm

# Time evolution example: "make evolve_chain" / "make run_expm"
evolve_chain: evolve_chain.o
	$(FC) $(FCFLAGS) -o $@ evolve_chain.o -L$(KOMEGA)/lib -lkomega_expm -lkomega \
	  $(LAPACK_LIBS) $(BLAS_LIBS) -lm

evolve_chain.o: evolve_chain.c
	$(CC) $(CFLAGS) -I$(KOMEGA)/include -c evolve_chain.c

run_expm: evolve_chain
	LD_LIBRARY_PATH=$(KOMEGA)/lib:$$LD_LIBRARY_PATH ./evolve_chain

# Block solver + Sakurai-Sugiura example: "make eigen_block" / "make run_block"
eigen_block: eigen_block.o
	$(FC) $(FCFLAGS) -o $@ eigen_block.o -L$(KOMEGA)/lib -lkomega_block \
	  -lkomega_ss -lkomega $(LAPACK_LIBS) $(BLAS_LIBS) -lm

eigen_block.o: eigen_block.c
	$(CC) $(CFLAGS) -I$(KOMEGA)/include -c eigen_block.c

run_block: eigen_block
	LD_LIBRARY_PATH=$(KOMEGA)/lib:$$LD_LIBRARY_PATH ./eigen_block

# Block solver with deflation (dependent right-hand sides):
# "make spin_block" / "make run_spin_block"
spin_block: spin_block.o
	$(FC) $(FCFLAGS) -o $@ spin_block.o -L$(KOMEGA)/lib -lkomega_block \
	  -lkomega $(LAPACK_LIBS) $(BLAS_LIBS) -lm

spin_block.o: spin_block.c
	$(CC) $(CFLAGS) -I$(KOMEGA)/include -c spin_block.c

run_spin_block: spin_block
	LD_LIBRARY_PATH=$(KOMEGA)/lib:$$LD_LIBRARY_PATH ./spin_block

# Library of the sample program ShiftK.out called from C (shiftk.h):
# "make shiftk_green" / "make run_shiftk"
shiftk_green: shiftk_green.o
	$(FC) $(FCFLAGS) -o $@ shiftk_green.o -L$(KOMEGA)/lib -lshiftk -lkomega \
	  $(LAPACK_LIBS) $(BLAS_LIBS) -lm

shiftk_green.o: shiftk_green.c
	$(CC) $(CFLAGS) -I$(KOMEGA)/include -c shiftk_green.c

run_shiftk: shiftk_green
	LD_LIBRARY_PATH=$(KOMEGA)/lib:$$LD_LIBRARY_PATH ./shiftk_green

# Product H v with OpenMP target, the solver on the host: "make green_square" /
# "make run_square" (host) / "make run_square_gpu" (needs OFFLOAD_FLAGS)
green_square: green_square.o
	$(SQUARE_LD) $(OFFLOAD_FLAGS) -o $@ green_square.o -L$(KOMEGA)/lib -lkomega \
	  $(BLAS_LIBS) $(SQUARE_LIBS) -lm

green_square.o: green_square.c
	$(CC) $(CFLAGS) $(OFFLOAD_FLAGS) -I$(KOMEGA)/include -c green_square.c

run_square: green_square
	LD_LIBRARY_PATH=$(KOMEGA)/lib:$$LD_LIBRARY_PATH ./green_square cpu $(SQUARE_L)

# OMP_TARGET_OFFLOAD=MANDATORY: the OpenMP run time stops the program instead
# of running a target region on the host.
run_square_gpu: green_square
	LD_LIBRARY_PATH=$(KOMEGA)/lib:$$LD_LIBRARY_PATH OMP_TARGET_OFFLOAD=MANDATORY \
	  ./green_square gpu $(SQUARE_L)

# Shifted BiCG with vectors distributed over MPI processes (the library must
# have been built with --with-mpi): "make FC=mpif90 green_chain_mpi" /
# "make FC=mpif90 run_mpi"
green_chain_mpi: green_chain_mpi.o
	$(FC) $(FCFLAGS) -o $@ green_chain_mpi.o -L$(KOMEGA)/lib -lkomega $(BLAS_LIBS) -lm

green_chain_mpi.o: green_chain_mpi.c
	$(MPICC) $(CFLAGS) -I$(KOMEGA)/include -c green_chain_mpi.c

run_mpi: green_chain_mpi
	LD_LIBRARY_PATH=$(KOMEGA)/lib:$$LD_LIBRARY_PATH $(MPIRUN) -np $(NPROCS) ./green_chain_mpi

clean:
	rm -f green_chain_mpi green_chain_mpi.o green_chain green_chain.o green_pair green_pair.o \
	  eigen_ss eigen_ss.o dos_kpm dos_kpm.o \
	  evolve_chain evolve_chain.o eigen_block eigen_block.o spin_block spin_block.o \
	  shiftk_green shiftk_green.o shiftk_green.log green_square green_square.o \
	  residue_rank residue_rank.o

.PHONY: run run_pair run_ss run_rank run_kpm run_expm run_block run_spin_block run_shiftk run_square run_square_gpu run_mpi clean
