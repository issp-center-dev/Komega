# Builds the examples against an installed Komega:
#
#   make KOMEGA=/path/to/install_dir
#   make KOMEGA=/path/to/install_dir run
#   make KOMEGA=/path/to/install_dir green_pair   (solver objects, komega_bicg_green)
#   make KOMEGA=/path/to/install_dir run_pair
#
# Use the Fortran compiler that built libkomega: the module file
# komega_bicg.mod in install_dir/include belongs to that compiler.
# For an MPI build of the library use e.g. "make FC=mpif90".

KOMEGA = /usr/local
FC = gfortran
FCFLAGS = -O2 -fopenmp
BLAS_LIBS = -lblas

.PHONY: run run_pair clean

green_chain: green_chain.F90
	$(FC) $(FCFLAGS) -I$(KOMEGA)/include -o $@ green_chain.F90 \
	  -L$(KOMEGA)/lib -lkomega $(BLAS_LIBS)

run: green_chain
	LD_LIBRARY_PATH=$(KOMEGA)/lib:$$LD_LIBRARY_PATH ./green_chain

green_pair: green_pair.F90
	$(FC) $(FCFLAGS) -I$(KOMEGA)/include -o $@ green_pair.F90 \
	  -L$(KOMEGA)/lib -lkomega $(BLAS_LIBS)

run_pair: green_pair
	LD_LIBRARY_PATH=$(KOMEGA)/lib:$$LD_LIBRARY_PATH ./green_pair

clean:
	rm -f green_chain chain.mod chain.MOD CHAIN.mod green_pair chain_pair.mod chain_pair.MOD CHAIN_PAIR.mod
