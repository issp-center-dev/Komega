# Build file for a consumer of an installed Komega (3.0.0 installs no
# pkg-config or CMake package file: the paths are given by hand).
#
#   make KOMEGA=/path/to/prefix          builds ./komega_green
#   make KOMEGA=/path/to/prefix run
#
# Rules that matter:
#   - C objects are LINKED WITH THE FORTRAN COMPILER that built libkomega:
#     it adds the Fortran run-time library (and, for an MPI build, use
#     FC=mpif90 so that the MPI libraries are added as well).
#   - -lkomega needs BLAS only. Add, before -lkomega, only what is used:
#       -lkomega_ss     (Sakurai-Sugiura)   + LAPACK
#       -lkomega_expm   (time evolution)    + LAPACK
#       -lkomega_block  (block BiCG)        + LAPACK
#   - Fortran sources need -I$(KOMEGA)/include for the module files, which
#     can only be read by the compiler (and version) that wrote them.
# Public domain (CC0).

KOMEGA = /usr/local
CC = cc
CFLAGS = -O2
FC = gfortran
FCFLAGS = -fopenmp
BLAS_LIBS = -lblas
LAPACK_LIBS =

KOMEGA_LIBDIR = $(KOMEGA)/lib
KOMEGA_LIBS = -L$(KOMEGA_LIBDIR) -lkomega $(LAPACK_LIBS) $(BLAS_LIBS) -lm

komega_green: komega_green.o
	$(FC) $(FCFLAGS) -o $@ komega_green.o $(KOMEGA_LIBS)

komega_green.o: komega_green.c komega_host_checks.h
	$(CC) $(CFLAGS) -I$(KOMEGA)/include -c komega_green.c

# Fortran: "make komega_green_f"
komega_green_f: komega_green.F90
	$(FC) $(FCFLAGS) -I$(KOMEGA)/include -o $@ komega_green.F90 $(KOMEGA_LIBS)

# The shared library is found at run time through the loader path (or link
# with -Wl,-rpath,$(KOMEGA_LIBDIR)).
run: komega_green
	LD_LIBRARY_PATH=$(KOMEGA_LIBDIR):$$LD_LIBRARY_PATH DYLD_LIBRARY_PATH=$(KOMEGA_LIBDIR):$$DYLD_LIBRARY_PATH ./komega_green

clean:
	rm -f komega_green komega_green.o komega_green_f host.mod

.PHONY: run clean
