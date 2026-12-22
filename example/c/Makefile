# Builds the example against an installed Komega:
#
#   make KOMEGA=/path/to/install_dir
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

green_chain: green_chain.o
	$(FC) $(FCFLAGS) -o $@ green_chain.o -L$(KOMEGA)/lib -lkomega $(BLAS_LIBS) -lm

green_chain.o: green_chain.c
	$(CC) $(CFLAGS) -I$(KOMEGA)/include -c green_chain.c

run: green_chain
	LD_LIBRARY_PATH=$(KOMEGA)/lib:$$LD_LIBRARY_PATH ./green_chain

clean:
	rm -f green_chain green_chain.o

.PHONY: run clean
