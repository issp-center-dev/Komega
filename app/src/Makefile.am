MAINTAINERCLEANFILES    = Makefile.in

# The computational part of the sample program is the library libshiftk
# (C interface: shiftk.h); ShiftK.out is a thin main program over it, and
# python/shiftk.py loads the same library.
lib_LTLIBRARIES = libshiftk.la
include_HEADERS = shiftk.h

libshiftk_la_SOURCES = dyn_mod.F90 ham_prod.F90 lobpcg_mod.F90 \
                       shiftk_io.F90 shiftk_vals.F90 shiftk_lib.F90
libshiftk_la_LIBADD = $(top_builddir)/src/libkomega.la $(LAPACK_LIBS) $(BLAS_LIBS)
# Shared-library version (libtool -version-info current:revision:age; the
# rule is written in src/Makefile.am). libshiftk is new in 3.0.0.
libshiftk_la_LDFLAGS = -version-info 0:0:0

bin_PROGRAMS = ShiftK.out

ShiftK_out_SOURCES = shiftk.F90

AM_FCFLAGS = -I$(top_builddir) -I$(top_builddir)/src
# libkomega and BLAS are named again: not every linker follows the
# dependencies recorded in the shared libshiftk.
ShiftK_out_LDADD = libshiftk.la $(top_builddir)/src/libkomega.la \
                   $(LAPACK_LIBS) $(BLAS_LIBS)

# Clean up modules (otherwise "make distcheck" finds them after distclean).
clean-local: clean-modules
clean-modules:
	test -z "$(FC_MODEXT)" || $(RM) *.$(FC_MODEXT)

dyn_mod.lo : dyn_mod.F90 ham_prod.lo lobpcg_mod.lo shiftk_vals.lo shiftk_io.lo
ham_prod.lo : ham_prod.F90 shiftk_vals.lo
lobpcg_mod.lo : lobpcg_mod.F90 ham_prod.lo shiftk_vals.lo
shiftk_io.lo : shiftk_io.F90 lobpcg_mod.lo ham_prod.lo shiftk_vals.lo
shiftk_vals.lo : shiftk_vals.F90
shiftk_lib.lo : shiftk_lib.F90 dyn_mod.lo ham_prod.lo lobpcg_mod.lo shiftk_vals.lo shiftk_io.lo
shiftk.o : shiftk.F90 shiftk_lib.lo shiftk_vals.lo
