# Build file for a consumer of an installed Komega. The paths are given by
# hand, which works with every release (2.0.0 and 3.0.0 install no pkg-config
# or CMake package file):
#
#   make KOMEGA=/path/to/prefix          builds ./komega_green
#   make KOMEGA=/path/to/prefix run
#   make KOMEGA=/path/to/prefix BLAS_LIBS="-L/opt/OpenBLAS/lib -lopenblas"
#
# An installation made after 3.0.0 has lib/pkgconfig/komega.pc
# ("sh scripts/komega_probe.sh PREFIX" prints "pkg-config file = yes"). It
# records the BLAS link line of the library, so that BLAS_LIBS is not needed:
#
#   make KOMEGA=/path/to/prefix komega_green_pc      builds ./komega_green_pc
#
# "sh scripts/komega_probe.sh PREFIX" prints a suggested link line for the
# installation (MPI or not, OpenMP or not, which symbols of BLAS it needs).
#
# Rules that matter:
#   - C objects are LINKED WITH THE FORTRAN COMPILER that built libkomega:
#     it adds the Fortran run-time library (and, for an MPI build, use
#     FC=mpif90 so that the MPI libraries are added as well).
#   - BLAS is not recorded in libkomega: BLAS_LIBS must name the BLAS of
#     this machine (-lblas, -lopenblas, "-L/dir -lopenblas", MKL, ...),
#     preferably the one the library was built and tested with.
#   - FCFLAGS = -fopenmp at link time is a precaution: Komega is configured
#     with the OpenMP flag by default, and a library which calls the OpenMP
#     run-time needs it at link time. The probe tells ("uses_openmp"): a
#     libkomega 2.0.0 or 3.0.0 built with gfortran reports "no", and the
#     flag can then be dropped; with "yes" it is required. Other compilers
#     spell it differently (-qopenmp, -mp).
#   - The executable records where libkomega is (rpath), so that it runs
#     without LD_LIBRARY_PATH. Remove RPATH_FLAGS for a static libkomega.a
#     or when the loader path is managed otherwise.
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
# e.g. -lopenblas, or "-L/opt/OpenBLAS/lib -lopenblas"
BLAS_LIBS = -lblas
LAPACK_LIBS =

# (the paths are quoted: a prefix may contain spaces)
KOMEGA_LIBDIR = $(KOMEGA)/lib
RPATH_FLAGS = -Wl,-rpath,"$(KOMEGA_LIBDIR)"
KOMEGA_LIBS = -L"$(KOMEGA_LIBDIR)" -lkomega $(LAPACK_LIBS) $(BLAS_LIBS) -lm $(RPATH_FLAGS)

komega_green: komega_green.o
	$(FC) $(FCFLAGS) -o $@ komega_green.o $(KOMEGA_LIBS)

komega_green.o: komega_green.c komega_host_checks.h
	$(CC) $(CFLAGS) -I"$(KOMEGA)/include" -c komega_green.c

# The same program through pkg-config (see the top of this file). eval lets
# the shell read the quotes pkg-config writes around directories with spaces.
# For an MPI build ("pkg-config --variable=with_mpi komega" is yes) use
# CC=mpicc FC=mpif90. This rule writes its own -Wl,-rpath (RPATH_FLAGS is
# not used: its quotes are for the shell of the other rules); remove it
# there for a static libkomega.a.
PKG_CONFIG = pkg-config
KOMEGA_PC = PKG_CONFIG_PATH="$(KOMEGA_LIBDIR)/pkgconfig:$$PKG_CONFIG_PATH" $(PKG_CONFIG) \
            --define-variable=prefix="$(KOMEGA)"
komega_green_pc: komega_green.c komega_host_checks.h
	pc_cflags=`$(KOMEGA_PC) --cflags komega` && \
	  eval "$(CC) $(CFLAGS) $$pc_cflags -c komega_green.c -o komega_green_pc.o"
	pc_libs=`$(KOMEGA_PC) --libs komega` && \
	  eval "$(FC) $(FCFLAGS) -o $@ komega_green_pc.o $$pc_libs -lm -Wl,-rpath,'$(KOMEGA_LIBDIR)'"

# Fortran: "make komega_green_f"
komega_green_f: komega_host_checks.F90 komega_green.F90
	$(FC) $(FCFLAGS) -I"$(KOMEGA)/include" -o $@ komega_host_checks.F90 komega_green.F90 $(KOMEGA_LIBS)

# libkomega is found through the rpath; a BLAS outside the default loader
# path still needs LD_LIBRARY_PATH (or its own -Wl,-rpath in BLAS_LIBS).
run: komega_green
	./komega_green

clean:
	rm -f komega_green komega_green.o komega_green_f host.mod komega_host_checks.mod \
	      komega_green_pc komega_green_pc.o

.PHONY: run clean
