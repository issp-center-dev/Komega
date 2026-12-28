#
# Komega library
#
MAINTAINERCLEANFILES = Makefile.in

include_HEADERS = komega.h komega_wrap.h komega_expm_wrap.h
nodist_include_HEADERS = komega_bicg.$(FC_MODEXT) komega_cg_c.$(FC_MODEXT) \
						 komega_cg_r.$(FC_MODEXT) komega_cocg.$(FC_MODEXT) \
						 komega_ss.$(FC_MODEXT) komega_kpm.$(FC_MODEXT) \
						 komega_expm.$(FC_MODEXT) komega_bbicg.$(FC_MODEXT)

# komega_ss needs LAPACK, which libkomega does not: it is a library of its
# own, so that programs using only the solvers link as before.
lib_LTLIBRARIES = libkomega.la libkomega_ss.la libkomega_expm.la libkomega_block.la

libkomega_la_SOURCES = komega_bicg.F90 komega_cg_r.F90 komega_cg_c.F90 komega_cocg.F90 \
                       komega_math.F90 komega_vals.F90 komega_kpm.F90
libkomega_ss_la_SOURCES = komega_ss.F90
# komega_expm needs LAPACK as well, and the inner products of libkomega
# (link with -lkomega_expm -lkomega; no LIBADD, as for BLAS and LAPACK, so
# that "make install prefix=..." needs no relinking).
libkomega_expm_la_SOURCES = komega_expm.F90
# The block solver needs LAPACK too, and libkomega (komega_math).
libkomega_block_la_SOURCES = komega_bbicg.F90

# Shared-library versions (libtool -version-info current:revision:age; this
# is not the package version). Rule for each library at a release:
#   - only the implementation changed:           revision + 1
#   - routines were added, none changed/removed: current + 1, revision = 0, age + 1
#   - a routine was removed or its arguments changed (old programs break):
#                                                current + 1, revision = 0, age = 0
# 2.0.0 had no -version-info, i.e. libkomega 0:0:0 (libkomega.so.0). 3.0.0
# only adds routines to libkomega, so that its soname stays libkomega.so.0;
# the three other libraries are new.
libkomega_la_LDFLAGS = -version-info 1:0:1
libkomega_ss_la_LDFLAGS = -version-info 0:0:0
libkomega_expm_la_LDFLAGS = -version-info 0:0:0
libkomega_block_la_LDFLAGS = -version-info 0:0:0

# Clean up modules.
clean-local: clean-modules
clean-modules:
	test -z "$(FC_MODEXT)" || $(RM) *.$(FC_MODEXT)

# The installed module files are by-products of compiling the sources. Tell
# make so, or a parallel build has no rule for them ("make -j").
komega_bicg.$(FC_MODEXT) : komega_bicg.lo
	@:
komega_cg_c.$(FC_MODEXT) : komega_cg_c.lo
	@:
komega_cg_r.$(FC_MODEXT) : komega_cg_r.lo
	@:
komega_cocg.$(FC_MODEXT) : komega_cocg.lo
	@:
komega_ss.$(FC_MODEXT) : komega_ss.lo
	@:
komega_kpm.$(FC_MODEXT) : komega_kpm.lo
	@:
komega_expm.$(FC_MODEXT) : komega_expm.lo
	@:
komega_bbicg.$(FC_MODEXT) : komega_bbicg.lo
	@:

komega_bicg.lo : komega_bicg.F90 komega_math.lo komega_vals.lo komega_vals.lo komega_vals.lo 
komega_cg_c.lo : komega_cg_c.F90 komega_math.lo komega_vals.lo komega_vals.lo komega_vals.lo 
komega_cg_r.lo : komega_cg_r.F90 komega_math.lo komega_vals.lo komega_vals.lo komega_vals.lo 
komega_cocg.lo : komega_cocg.F90 komega_math.lo komega_vals.lo komega_vals.lo komega_vals.lo 
komega_math.lo : komega_math.F90 komega_vals.lo 
komega_vals.lo : komega_vals.F90 
komega_ss.lo : komega_ss.F90 
komega_kpm.lo : komega_kpm.F90 komega_math.lo 
komega_expm.lo : komega_expm.F90 komega_math.lo 
komega_bbicg.lo : komega_bbicg.F90 komega_math.lo komega_vals.lo 

