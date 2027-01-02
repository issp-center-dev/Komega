# Builds the examples against an installed Komega:
#
#   make KOMEGA=/path/to/install_dir               (green_chain: shifted BiCG)
#   make KOMEGA=/path/to/install_dir run
#   make KOMEGA=/path/to/install_dir green_pair   (solver objects, komega_bicg_green)
#   make KOMEGA=/path/to/install_dir run_pair
#   make KOMEGA=/path/to/install_dir solvers       (green_cg_r, green_cg_c, green_cocg:
#   make KOMEGA=/path/to/install_dir run_solvers    the other three solvers)
#
# Use the Fortran compiler that built libkomega: the module files
# (komega_bicg.mod, ...) in install_dir/include belong to that compiler.
# For an MPI build of the library use e.g. "make FC=mpif90".

KOMEGA = /usr/local
FC = gfortran
FCFLAGS = -O2 -fopenmp
BLAS_LIBS = -lblas

SOLVERS = green_cg_r green_cg_c green_cocg

.PHONY: run run_pair solvers run_solvers clean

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

# The short examples of shifted CG (real symmetric, complex Hermitian) and
# shifted COCG: "make solvers" / "make run_solvers"
solvers: $(SOLVERS)

green_cg_r: green_cg_r.F90
	$(FC) $(FCFLAGS) -I$(KOMEGA)/include -o $@ green_cg_r.F90 \
	  -L$(KOMEGA)/lib -lkomega $(BLAS_LIBS)

green_cg_c: green_cg_c.F90
	$(FC) $(FCFLAGS) -I$(KOMEGA)/include -o $@ green_cg_c.F90 \
	  -L$(KOMEGA)/lib -lkomega $(BLAS_LIBS)

green_cocg: green_cocg.F90
	$(FC) $(FCFLAGS) -I$(KOMEGA)/include -o $@ green_cocg.F90 \
	  -L$(KOMEGA)/lib -lkomega $(BLAS_LIBS)

run_solvers: $(SOLVERS)
	for p in $(SOLVERS); do \
	  LD_LIBRARY_PATH=$(KOMEGA)/lib:$$LD_LIBRARY_PATH ./$$p || exit 1; \
	done

clean:
	rm -f green_chain $(SOLVERS) chain.mod chain.MOD CHAIN.mod green_pair chain_pair.mod chain_pair.MOD CHAIN_PAIR.mod
