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
# the three other libraries are new (libkomega 1:0:1 in 3.0.0).
# After 3.0.0 routines were added to libkomega (solver objects of the shifted
# BiCG method, komega_bicg_green) and none was changed or removed: 2:0:2 for
# the next release, whatever the number of additions; the soname stays
# libkomega.so.0. komega_ss_diagnose was added to libkomega_ss (0:0:0 ->
# 1:0:1, the soname stays libkomega_ss.so.0).
# libkomega_block 1:0:1 (komega_bbicg_init_defl, komega_bbicg_getdefl and
# komega_bbicg_getresidual_col were added).
libkomega_la_LDFLAGS = -version-info 2:0:2
libkomega_ss_la_LDFLAGS = -version-info 1:0:1
libkomega_expm_la_LDFLAGS = -version-info 0:0:0
libkomega_block_la_LDFLAGS = -version-info 1:0:1

# Files that let other projects find the installed libraries: pkg-config
# files (komega.pc for the core library; komega-block.pc, komega-ss.pc and
# komega-expm.pc add the libraries that need LAPACK) and the CMake package
# (find_package(Komega CONFIG); targets Komega::komega, Komega::block,
# Komega::ss, Komega::expm). They are written by make, not by configure, from
# the *.in files below. Nothing of the build directory goes into them.
pkgconfigdir = $(libdir)/pkgconfig
nodist_pkgconfig_DATA = komega.pc komega-block.pc komega-ss.pc komega-expm.pc
cmakeconfigdir = $(libdir)/cmake/Komega
nodist_cmakeconfig_DATA = KomegaConfig.cmake KomegaConfigVersion.cmake
METADATA_IN = komega.pc.in komega-block.pc.in komega-ss.pc.in komega-expm.pc.in \
              KomegaConfig.cmake.in KomegaConfigVersion.cmake.in
EXTRA_DIST = $(METADATA_IN)
CLEANFILES = $(nodist_pkgconfig_DATA) $(nodist_cmakeconfig_DATA)

# What a program needs besides the libraries themselves:
#   blas, lapack: BLAS_LIBS / LAPACK_LIBS of configure, with the -L options
#                 of LDFLAGS (where configure found them). LIBS of
#                 configure is added to blas: BLAS and LAPACK may have
#                 been found there, with BLAS_LIBS / LAPACK_LIBS empty;
#   priv:         for a static libkomega only: the Fortran run-time libraries
#                 (FLIBS) and the OpenMP flag. They go to Libs.private, or to
#                 Libs when no shared library is built (--disable-shared).
# The directories are written relative to ${prefix} / ${exec_prefix} when
# they are below them, so that "pkg-config --define-variable=prefix=..."
# and a moved CMake package work.
# The values are escaped for the sed replacement (\, & and the delimiter |),
# and the prefix is cut off as a string, not as a regular expression.
$(nodist_pkgconfig_DATA) $(nodist_cmakeconfig_DATA): Makefile libkomega.la
	$(AM_V_GEN)ldirs=; for f in $(LDFLAGS) ''; do \
	  case $$f in -L*) ldirs="$$ldirs $$f";; esac; \
	done; \
	omp=; mpi=no; cmpi=OFF; \
	for f in $(FCFLAGS) ''; do \
	  case $$f in \
	    -D__MPI) mpi=yes; cmpi=ON;; \
	    -fopenmp|-fopenmp=*|-qopenmp|-openmp|-mp|-mp=*|-xopenmp|-homp|-Kopenmp|-qsmp=omp) omp=$$f;; \
	  esac; \
	done; \
	if test -n "$$omp"; then womp=yes; cwomp=ON; else womp=no; cwomp=OFF; fi; \
	blas=`echo $$ldirs $(BLAS_LIBS) $(LIBS)`; \
	lapack=`echo $(LAPACK_LIBS)`; \
	test -z "$$lapack" || lapack=`echo $$ldirs $$lapack`; \
	priv=`echo $(FLIBS) $$omp`; \
	library_names=; . ./libkomega.la; \
	if test -n "$$library_names"; then always=; else always=$$priv; fi; \
	pc_exec_prefix='$(exec_prefix)'; pc_libdir='$(libdir)'; pc_includedir='$(includedir)'; \
	reloc=yes; \
	p='$(prefix)'; ep='$(exec_prefix)'; \
	case $$pc_exec_prefix in \
	  "$$p") pc_exec_prefix='$${prefix}';; \
	  "$$p"/*) pc_exec_prefix='$${prefix}'$${pc_exec_prefix#"$$p"};; \
	  *) reloc=no;; \
	esac; \
	case $$pc_libdir in \
	  "$$ep"/*) pc_libdir='$${exec_prefix}'$${pc_libdir#"$$ep"};; \
	  *) reloc=no;; \
	esac; \
	case $$pc_includedir in \
	  "$$p"/*) pc_includedir='$${prefix}'$${pc_includedir#"$$p"};; \
	  *) reloc=no;; \
	esac; \
	case $@ in \
	  *.cmake) v_exec_prefix='$(exec_prefix)'; v_libdir='$(libdir)'; v_includedir='$(includedir)';; \
	  *) v_exec_prefix=$$pc_exec_prefix; v_libdir=$$pc_libdir; v_includedir=$$pc_includedir;; \
	esac; \
	esc='s/[\\&|]/\\&/g'; \
	s_prefix=`printf '%s\n' "$$p" | $(SED) "$$esc"`; \
	s_exec_prefix=`printf '%s\n' "$$v_exec_prefix" | $(SED) "$$esc"`; \
	s_libdir=`printf '%s\n' "$$v_libdir" | $(SED) "$$esc"`; \
	s_includedir=`printf '%s\n' "$$v_includedir" | $(SED) "$$esc"`; \
	s_fc=`printf '%s\n' '$(FC)' | $(SED) "$$esc"`; \
	s_blas=`printf '%s\n' "$$blas" | $(SED) "$$esc"`; \
	s_lapack=`printf '%s\n' "$$lapack" | $(SED) "$$esc"`; \
	s_always=`printf '%s\n' "$$always" | $(SED) "$$esc"`; \
	s_priv=`printf '%s\n' "$$priv" | $(SED) "$$esc"`; \
	$(SED) \
	  -e 's|@VERSION[@]|$(VERSION)|g' \
	  -e "s|@prefix[@]|$$s_prefix|g" \
	  -e "s|@exec_prefix[@]|$$s_exec_prefix|g" \
	  -e "s|@libdir[@]|$$s_libdir|g" \
	  -e "s|@includedir[@]|$$s_includedir|g" \
	  -e "s|@FC[@]|$$s_fc|g" \
	  -e "s|@KOMEGA_WITH_MPI[@]|$$mpi|g" \
	  -e "s|@KOMEGA_WITH_OPENMP[@]|$$womp|g" \
	  -e "s|@KOMEGA_CMAKE_WITH_MPI[@]|$$cmpi|g" \
	  -e "s|@KOMEGA_CMAKE_WITH_OPENMP[@]|$$cwomp|g" \
	  -e "s|@KOMEGA_RELOCATABLE[@]|$$reloc|g" \
	  -e "s|@KOMEGA_BLAS_LIBS[@]|$$s_blas|g" \
	  -e "s|@KOMEGA_LAPACK_LIBS[@]|$$s_lapack|g" \
	  -e "s|@KOMEGA_LIBS_ALWAYS[@]|$$s_always|g" \
	  -e "s|@KOMEGA_LIBS_PRIVATE[@]|$$s_priv|g" \
	  -e 's|[ 	]*$$||' \
	  $(srcdir)/$@.in > $@.tmp && mv -f $@.tmp $@
komega.pc: komega.pc.in
komega-block.pc: komega-block.pc.in
komega-ss.pc: komega-ss.pc.in
komega-expm.pc: komega-expm.pc.in
KomegaConfig.cmake: KomegaConfig.cmake.in
KomegaConfigVersion.cmake: KomegaConfigVersion.cmake.in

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

