ACLOCAL_AMFLAGS         = -I config/m4
MAINTAINERCLEANFILES    = Makefile.in aclocal.m4 configure

EXTRA_DIST = doc app/sample README.md README_ja.md NEWS.md \
             python/komega.py python/test_komega.py \
             python/shiftk_tool.py python/README.md \
             python/test_shiftk.py $(SHIFTK_FILES) \
             python/test_green.py python/test_install.sh $(PYTHON_FILES) \
             $(EXAMPLE_FILES) $(SKILL_FILES)
SUBDIRS = src app/src test

# Sample inputs (and reference outputs) of ShiftK.out. They are shipped in the
# release tarball and installed to $(pkgdatadir)/sample (i.e.
# PREFIX/share/komega/sample) so that users of a pre-installed Komega can run
# the samples without the source tree. chain_real / chain_complex are small
# samples written by "python/shiftk_tool.py generate".
sampledir = $(pkgdatadir)/sample
SAMPLE_FILES = denovo/namelist.def \
               denovo/output/ResVec.dat0 \
               denovo/output/TriDiagComp.dat \
               denovo/output/dynamicalG.dat \
               from_file/namelist.def \
               from_file/zvo_Excited.dat \
               from_file/zvo_Ham.dat \
               from_file/output/ResVec.dat0 \
               from_file/output/TriDiagComp.dat \
               from_file/output/dynamicalG.dat \
               chain_real/namelist.def \
               chain_real/zvo_Excited.dat \
               chain_real/zvo_Ham.dat \
               chain_complex/namelist.def \
               chain_complex/zvo_Excited.dat \
               chain_complex/zvo_Ham.dat \
               restart/step1.def restart/step2.def restart/step3.def \
               restart/zvo_Excited.dat restart/zvo_Ham.dat \
               denovo/output/RHSVec.dat0
SAMPLE_DIRS = denovo/output denovo from_file/output from_file \
              chain_real chain_complex restart

# Example programs (C: the convenience layer komega_wrap.h and the other
# methods; Fortran: the reverse-communication loop; Python: komega.py,
# which the script finds in ../../python), installed to
# $(pkgdatadir)/example (see the tutorial in the library manual).
exampledir = $(pkgdatadir)/example
EXAMPLE_FILES = example/c/green_chain.c example/c/eigen_ss.c example/c/dos_kpm.c \
                example/c/green_pair.c example/fortran/green_pair.F90 \
                example/c/evolve_chain.c example/c/eigen_block.c example/c/green_square.c \
                example/c/residue_rank.c example/python/residue_rank.py \
                example/python/green_chain.py \
                example/c/Makefile \
                example/fortran/green_chain.F90 example/fortran/Makefile \
                example/c/green_chain_mpi.c \
                example/fortran/green_cg_r.F90 example/fortran/green_cg_c.F90 \
                example/fortran/green_cocg.F90 \
                example/c/spin_block.c python/spin_block.py
# (python/spin_block.py goes to $(pkgdatadir)/python: relative paths are kept)

# Front ends of libshiftk (the library of ShiftK.out): the Python command and
# module with the loader of libkomega it uses, installed to
# $(pkgdatadir)/python, and the example of the C interface (shiftk.h).
# Installed by the loop of EXAMPLE_FILES below (relative paths are kept).
SHIFTK_FILES = python/shiftk.py python/komega.py example/c/shiftk_green.c

# The Python interface of the library is python/komega.py (in SHIFTK_FILES).
# pyproject.toml is installed next to it, so that "pip install
# $(pkgdatadir)/python" puts the module into a Python environment (a pure
# Python module: the libraries are found at run time, see python/README.md).
PYTHON_FILES = python/pyproject.toml

# The Claude Code skill for integrating Komega into another application
# (skills/komega-integration/README.md). It is installed as plain data to
# $(pkgdatadir)/skills; nothing is written to a home directory or to the
# settings of Claude Code: users copy it into their own project.
SKILL_FILES = skills/komega-integration/README.md \
             skills/komega-integration/README_ja.md \
             skills/komega-integration/SKILL.md \
             skills/komega-integration/references/c-interface.md \
             skills/komega-integration/references/fortran-interface.md \
             skills/komega-integration/references/mpi-integration.md \
             skills/komega-integration/references/recipes.md \
             skills/komega-integration/references/solver-selection.md \
             skills/komega-integration/references/troubleshooting.md \
             skills/komega-integration/references/validation.md \
             skills/komega-integration/scripts/komega_probe.sh \
             skills/komega-integration/templates/build/CMakeLists.txt \
             skills/komega-integration/templates/build/Makefile \
             skills/komega-integration/templates/c/komega_green.c \
             skills/komega-integration/templates/c/komega_green_lowlevel.c \
             skills/komega-integration/templates/c/komega_green_mpi.c \
             skills/komega-integration/templates/c/komega_host_checks.h \
             skills/komega-integration/templates/fortran/komega_green.F90 \
             skills/komega-integration/templates/fortran/komega_host_checks.F90 \
             skills/komega-integration/tests/README.md \
             skills/komega-integration/tests/fixtures/README.md \
             skills/komega-integration/tests/fixtures/host_c/Makefile \
             skills/komega-integration/tests/fixtures/host_c/hamiltonian.c \
             skills/komega-integration/tests/fixtures/host_c/hamiltonian.h \
             skills/komega-integration/tests/fixtures/host_c/main.c \
             skills/komega-integration/tests/fixtures/host_fortran/Makefile \
             skills/komega-integration/tests/fixtures/host_fortran/main.f90 \
             skills/komega-integration/tests/fixtures/host_fortran/ring_ham.f90 \
             skills/komega-integration/tests/fixtures/komega-2.0.0-include/komega.h \
             skills/komega-integration/tests/nonhermitian_check.c \
             skills/komega-integration/tests/run_template_tests.sh
# Directories of SKILL_FILES, deepest first (for uninstall)
SKILL_DIRS = skills/komega-integration/tests/fixtures/komega-2.0.0-include \
             skills/komega-integration/tests/fixtures/host_c \
             skills/komega-integration/tests/fixtures/host_fortran \
             skills/komega-integration/templates/c \
             skills/komega-integration/templates/fortran \
             skills/komega-integration/templates/build \
             skills/komega-integration/tests/fixtures \
             skills/komega-integration/references \
             skills/komega-integration/templates \
             skills/komega-integration/scripts skills/komega-integration/tests \
             skills/komega-integration skills

# A CMake project that builds the example programs against the installed
# libraries through the CMake package of Komega (lib/cmake/Komega, written
# in src/). Installed by the same loop.
CONSUMER_FILES = example/cmake/CMakeLists.txt
EXTRA_DIST += $(CONSUMER_FILES)

install-data-local:
	@for f in $(SAMPLE_FILES); do \
	  d=`dirname "$$f"`; \
	  $(MKDIR_P) "$(DESTDIR)$(sampledir)/$$d" || exit 1; \
	  echo " $(INSTALL_DATA) $(srcdir)/app/sample/$$f $(DESTDIR)$(sampledir)/$$f"; \
	  $(INSTALL_DATA) "$(srcdir)/app/sample/$$f" "$(DESTDIR)$(sampledir)/$$f" || exit 1; \
	done
	@$(MKDIR_P) "$(DESTDIR)$(exampledir)/c" "$(DESTDIR)$(exampledir)/fortran" \
	  "$(DESTDIR)$(exampledir)/cmake" "$(DESTDIR)$(exampledir)/python" \
	  "$(DESTDIR)$(pkgdatadir)/python" || exit 1; \
	for f in $(EXAMPLE_FILES) $(SHIFTK_FILES) $(PYTHON_FILES) $(CONSUMER_FILES); do \
	  echo " $(INSTALL_DATA) $(srcdir)/$$f $(DESTDIR)$(pkgdatadir)/$$f"; \
	  $(INSTALL_DATA) "$(srcdir)/$$f" "$(DESTDIR)$(pkgdatadir)/$$f" || exit 1; \
	done
	@for f in $(SKILL_FILES); do \
	  d=`dirname "$$f"`; \
	  $(MKDIR_P) "$(DESTDIR)$(pkgdatadir)/$$d" || exit 1; \
	  echo " $(INSTALL_DATA) $(srcdir)/$$f $(DESTDIR)$(pkgdatadir)/$$f"; \
	  $(INSTALL_DATA) "$(srcdir)/$$f" "$(DESTDIR)$(pkgdatadir)/$$f" || exit 1; \
	done

uninstall-local:
	@for f in $(SAMPLE_FILES); do \
	  rm -f "$(DESTDIR)$(sampledir)/$$f"; \
	done; \
	for d in $(SAMPLE_DIRS); do \
	  rmdir "$(DESTDIR)$(sampledir)/$$d" 2>/dev/null || :; \
	done; \
	rmdir "$(DESTDIR)$(sampledir)" 2>/dev/null || :; \
	for f in $(EXAMPLE_FILES) $(SHIFTK_FILES) $(PYTHON_FILES) $(CONSUMER_FILES); do \
	  rm -f "$(DESTDIR)$(pkgdatadir)/$$f"; \
	done; \
	for f in $(SKILL_FILES); do \
	  rm -f "$(DESTDIR)$(pkgdatadir)/$$f"; \
	done; \
	for d in $(SKILL_DIRS); do \
	  rmdir "$(DESTDIR)$(pkgdatadir)/$$d" 2>/dev/null || :; \
	done; \
	rmdir "$(DESTDIR)$(pkgdatadir)/python" 2>/dev/null || :; \
	rmdir "$(DESTDIR)$(exampledir)/c" 2>/dev/null || :; \
	rmdir "$(DESTDIR)$(exampledir)/fortran" 2>/dev/null || :; \
	rmdir "$(DESTDIR)$(exampledir)/cmake" 2>/dev/null || :; \
	rmdir "$(DESTDIR)$(exampledir)/python" 2>/dev/null || :; \
	rmdir "$(DESTDIR)$(exampledir)" 2>/dev/null || :; \
	rmdir "$(DESTDIR)$(pkgdatadir)" 2>/dev/null || :

# The manuals are built below the build directory (doc/_build), so that an
# out-of-tree build does not write into the source tree.
docs:
	$(MAKE) -C $(srcdir)/doc html pdf BUILDDIR=$(abs_builddir)/doc/_build

docs-clean:
	$(MAKE) -C $(srcdir)/doc clean BUILDDIR=$(abs_builddir)/doc/_build

# "EXTRA_DIST = doc" copies the whole directory: leave the built manuals out.
dist-hook:
	rm -rf $(distdir)/doc/_build
	find $(distdir)/doc -name __pycache__ -prune -exec rm -rf {} \;
