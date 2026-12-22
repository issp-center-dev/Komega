# Builds the examples against an installed Komega:
#
#   make KOMEGA=/path/to/install_dir            (green_chain)
#   make KOMEGA=/path/to/install_dir eigen_ss   (needs LAPACK: LAPACK_LIBS=...)
#   make KOMEGA=/path/to/install_dir eigen_block   (the same)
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
# eigen_ss and eigen_block only (libkomega_ss and libkomega_block need LAPACK)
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

# Block solver + Sakurai-Sugiura example: "make eigen_block" / "make run_block"
eigen_block: eigen_block.o
	$(FC) $(FCFLAGS) -o $@ eigen_block.o -L$(KOMEGA)/lib -lkomega_block \
	  -lkomega_ss -lkomega $(LAPACK_LIBS) $(BLAS_LIBS) -lm

eigen_block.o: eigen_block.c
	$(CC) $(CFLAGS) -I$(KOMEGA)/include -c eigen_block.c

run_block: eigen_block
	LD_LIBRARY_PATH=$(KOMEGA)/lib:$$LD_LIBRARY_PATH ./eigen_block

clean:
	rm -f green_chain green_chain.o eigen_ss eigen_ss.o eigen_block eigen_block.o

.PHONY: run run_ss run_block clean
