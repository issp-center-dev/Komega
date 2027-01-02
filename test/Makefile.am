MAINTAINERCLEANFILES    = Makefile.in
noinst_PROGRAMS = solve_rr.x solve_rc.x solve_cr.x solve_cc.x
solve_rr_x_SOURCES = solve_rr.F90
solve_rc_x_SOURCES = solve_rc.F90
solve_cr_x_SOURCES = solve_cr.F90
solve_cc_x_SOURCES = solve_cc.F90

AM_FCFLAGS = -I$(top_builddir) -I$(top_builddir)/src 
solve_rr_x_LDADD = -L$(top_builddir)/src -lkomega $(LAPACK_LIBS) $(BLAS_LIBS)
solve_rc_x_LDADD = -L$(top_builddir)/src -lkomega $(LAPACK_LIBS) $(BLAS_LIBS)
solve_cr_x_LDADD = -L$(top_builddir)/src -lkomega $(LAPACK_LIBS) $(BLAS_LIBS)
solve_cc_x_LDADD = -L$(top_builddir)/src -lkomega $(LAPACK_LIBS) $(BLAS_LIBS)

diagonalize.o : diagonalize.F90
make_ham.o : make_ham.F90 mathlib.o
mathlib.o : mathlib.F90
solve_cc.o : solve_cc.F90 mathlib.o
solve_cr.o : solve_cr.F90 mathlib.o
solve_rc.o : solve_rc.F90 mathlib.o
solve_rr.o : solve_rr.F90 mathlib.o

# Helper sources compiled via the explicit rules below (used by the drivers),
# and the regression tests run by "make check" (see run_tests.sh). All must be
# distributed so the test directory builds and "make check" works from a
# release tarball.
EXTRA_DIST = mathlib.F90 make_ham.F90 diagonalize.F90 \
             run_tests.sh test_lzconv.F90 test_threadsafe.F90 test_wrap.c test_wrap_mpi.c test_shiftk_mpi.c test_bicg_diag.c test_solver_guards.c test_frozen_shift.c test_ss.c test_kpm.c \
             test_expm.c test_expm_mpi.c \
             test_block.c test_block_mpi.c test_block_defl.c \
             test_solver_object.c test_solver_object_f.F90 test_solver_object_mpi.c \
             regression_real.in regression_complex.in \
             real_freq.in complex_freq.in \
             check_configure_zdot.sh bad_zdot.f90 check_blas_kernel.sh \
             test_cxx.cpp
# Use of the installed libraries from other projects (CMake package and
# pkg-config files), run by "make check" after run_tests.sh.
EXTRA_DIST += check_consumers.sh

# Clean up modules (otherwise "make distcheck" finds them after distclean).
clean-local: clean-modules
clean-modules:
	test -z "$(FC_MODEXT)" || $(RM) *.$(FC_MODEXT)

check-local: all-am
	srcdir='$(srcdir)' top_builddir='$(top_builddir)' \
	FC='$(FC)' FCFLAGS='$(FCFLAGS)' \
	CC='$(CC)' CFLAGS='$(CFLAGS)' \
	LAPACK_LIBS='$(LAPACK_LIBS)' BLAS_LIBS='$(BLAS_LIBS)' \
	LIBTOOL='$(top_builddir)/libtool' \
	$(SHELL) $(srcdir)/run_tests.sh
	$(MAKE) $(AM_MAKEFLAGS) check-consumers

# The second part of "make check", also a target of its own: use of the
# installed libraries from other projects (CMake package, pkg-config files).
.PHONY: check-consumers
check-consumers:
	srcdir='$(srcdir)' top_builddir='$(top_builddir)' \
	FC='$(FC)' FCFLAGS='$(FCFLAGS)' \
	CC='$(CC)' CFLAGS='$(CFLAGS)' \
	LAPACK_LIBS='$(LAPACK_LIBS)' BLAS_LIBS='$(BLAS_LIBS)' \
	MAKE='$(MAKE)' \
	$(SHELL) $(srcdir)/check_consumers.sh
