# Builds the examples against an installed Komega:
#
#   make KOMEGA=/path/to/install_dir            (green_chain)
#   make KOMEGA=/path/to/install_dir eigen_ss   (needs LAPACK: LAPACK_LIBS=...)
#   make KOMEGA=/path/to/install_dir dos_kpm
#   make KOMEGA=/path/to/install_dir evolve_chain   (needs LAPACK as well)
#   make KOMEGA=/path/to/install_dir eigen_block    (needs LAPACK as well)
#   make KOMEGA=/path/to/install_dir shiftk_green   (libshiftk; needs LAPACK as well)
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
# eigen_ss, evolve_chain, eigen_block and shiftk_green only (libkomega_ss,
# libkomega_expm, libkomega_block and libshiftk need LAPACK)
LAPACK_LIBS = -llapack

green_chain: green_chain.o
	$(FC) $(FCFLAGS) -o $@ green_chain.o -L$(KOMEGA)/lib -lkomega $(BLAS_LIBS) -lm

green_chain.o: green_chain.c
	$(CC) $(CFLAGS) -I$(KOMEGA)/include -c green_chain.c

run: green_chain
	LD_LIBRARY_PATH=$(KOMEGA)/lib:$$LD_LIBRARY_PATH ./green_chain

# Sakurai-Sugiura example: "make eigen_ss" / "make run_ss"
eigen_ss: eigen_ss.o
	$(FC) $(FCFLAGS) -o $@ eigen_ss.o -L$(KOMEGA)/lib -lkomega_ss -lkomega \
	  $(LAPACK_LIBS) $(BLAS_LIBS) -lm

eigen_ss.o: eigen_ss.c
	$(CC) $(CFLAGS) -I$(KOMEGA)/include -c eigen_ss.c

run_ss: eigen_ss
	LD_LIBRARY_PATH=$(KOMEGA)/lib:$$LD_LIBRARY_PATH ./eigen_ss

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

# Library of the sample program ShiftK.out called from C (shiftk.h):
# "make shiftk_green" / "make run_shiftk"
shiftk_green: shiftk_green.o
	$(FC) $(FCFLAGS) -o $@ shiftk_green.o -L$(KOMEGA)/lib -lshiftk -lkomega \
	  $(LAPACK_LIBS) $(BLAS_LIBS) -lm

shiftk_green.o: shiftk_green.c
	$(CC) $(CFLAGS) -I$(KOMEGA)/include -c shiftk_green.c

run_shiftk: shiftk_green
	LD_LIBRARY_PATH=$(KOMEGA)/lib:$$LD_LIBRARY_PATH ./shiftk_green

clean:
	rm -f green_chain green_chain.o eigen_ss eigen_ss.o dos_kpm dos_kpm.o \
	  evolve_chain evolve_chain.o eigen_block eigen_block.o \
	  shiftk_green shiftk_green.o shiftk_green.log

.PHONY: run run_ss run_kpm run_expm run_block run_shiftk clean
