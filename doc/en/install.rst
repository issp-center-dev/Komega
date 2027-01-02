.. _install:

Install
=======

Overall procedure
-----------------

First, please type

.. code-block:: bash

   $ ./configure --prefix=install_dir

Then, this script checks the compiler and the libraries required for the installation,
and creates Makefiles.
``install_dir`` indicates the full path of the directory where the library is installed
(you should replace it according to your case).
If none is specified, ``/usr/local/`` is chosen for storing libraries
by ``make install``  (Therefore, if one is not the admin, ``install_dir`` must be specified to
the different directory).
``configure`` has many options, and they are used according to the environment etc.
For more details, please see :ref:`configoption`.

After ``configure`` finishes successfully and Makefiles are generated,
please type

.. code-block:: bash

   $ make

to build libraries.

You can optionally run the regression tests with

.. code-block:: bash

   $ make check

which runs the test drivers of the four solvers, C tests of every solver and of the other
methods against dense solutions, a C++ program which includes the headers (when a C++ compiler is found),
the example programs, multi-process tests in MPI builds
and, when Python 3 and NumPy are available, tests through the Python interface and the sample
program ``ShiftK.out`` (it returns a non-zero status on failure).
When ``cmake`` or ``pkg-config`` is found, it also builds small projects with the CMake package and the
pkg-config files of :ref:`consumer` (``make -C test check-consumers`` runs this part alone).

Then please type

.. code-block:: bash

   $ make install

to store libraries and the sample program to ``install_dir/lib`` and ``install_dir/bin``, respectively.
The header files for C/C++ (``komega.h``, ``komega_wrap.h``, ``komega_expm_wrap.h``) and the Fortran module files
are stored in ``install_dir/include``.
The library of the sample program (``libshiftk``) and its header ``shiftk.h`` are stored with them,
and its Python front end ``shiftk.py`` to ``install_dir/share/komega/python`` (see :ref:`shiftklib`),
together with ``komega.py``, the Python interface of the library, and the ``pyproject.toml`` for pip (see :ref:`pythonapi`).
The sample inputs of the sample program (the directories in ``app/sample``: ``denovo``, ``from_file``, ``chain_real``, ``chain_complex`` and ``restart``)
are stored to ``install_dir/share/komega/sample``,
and the example programs of :ref:`tutorial` to ``install_dir/share/komega/example``.
Although one can use libraries and the sample program without ``make install``,
they are a little different to the installed one.

Add the :math:`K\omega` library directory (``install_dir/lib``) to the
search path of the dynamically linked program (environment variable ``LD_LIBRARY_PATH``).

.. code-block:: bash

   $ export LD_LIBRARY_PATH=${LD_LIBRARY_PATH}:install_dir/lib

The routines of the Sakurai-Sugiura method (:ref:`ss`) are built into a separate library,
``libkomega_ss``, because they need LAPACK while the solvers in ``libkomega`` need only BLAS.
A program using them is linked with ``-lkomega_ss -lkomega`` followed by LAPACK and BLAS;
a program using only the solvers is linked as before.
The routines of the kernel polynomial method (:ref:`kpm`) need only BLAS and are in ``libkomega``.

In the same way the routines of the Krylov-subspace time evolution (:ref:`expm`) are in the library
``libkomega_expm``, which needs LAPACK and ``libkomega``:
link with ``-lkomega_expm -lkomega`` followed by LAPACK and BLAS.

The shifted block BiCG method (:ref:`block`) is likewise in its own library, ``libkomega_block``,
which needs LAPACK: link with ``-lkomega_block -lkomega`` followed by LAPACK and BLAS
(``-lkomega_block -lkomega_ss -lkomega`` when it is used together with ``libkomega_ss``).

.. _consumer:

Using the installed libraries from another project
--------------------------------------------------

``make install`` also writes the files with which another project finds the libraries,
so that the link line and the order of the libraries need not be written by hand:
a CMake package (``install_dir/lib/cmake/Komega``) and pkg-config files
(``install_dir/lib/pkgconfig``).
Both give the directory of the header files and of the Fortran module files
(``install_dir/include``), the libraries, and BLAS and LAPACK as ``configure`` found them
when :math:`K\omega` was built.

.. list-table::
   :header-rows: 1
   :widths: 22 20 20 38

   * - Library
     - CMake target
     - pkg-config
     - Needs
   * - ``libkomega``
     - ``Komega::komega``
     - ``komega``
     - BLAS
   * - ``libkomega_block``
     - ``Komega::block``
     - ``komega-block``
     - ``libkomega``, LAPACK, BLAS
   * - ``libkomega_ss``
     - ``Komega::ss``
     - ``komega-ss``
     - LAPACK, BLAS
   * - ``libkomega_expm``
     - ``Komega::expm``
     - ``komega-expm``
     - ``libkomega``, LAPACK, BLAS

A program that uses only ``libkomega`` is not linked with LAPACK.
The library of the sample program (``libshiftk``, :ref:`shiftklib`) is not part of these files.

CMake
~~~~~

.. code-block:: cmake

   cmake_minimum_required(VERSION 3.10)
   project(myapp C)             # or Fortran, or both

   find_package(Komega 3.0 CONFIG REQUIRED)
   add_executable(myapp main.c)
   target_link_libraries(myapp PRIVATE Komega::komega)

.. code-block:: bash

   $ cmake -S . -B build -DCMAKE_PREFIX_PATH=install_dir
   $ cmake --build build

The other libraries are requested as components:

.. code-block:: cmake

   find_package(Komega 3.0 CONFIG REQUIRED COMPONENTS block ss expm)
   target_link_libraries(myapp PRIVATE Komega::block Komega::ss)

The package needs CMake 3.10 or newer (the commands with ``-S`` and ``-B`` shown here need 3.13).
``Komega::komega`` is always defined. A name that is not a component
(``komega``, ``block``, ``ss``, ``expm``) stops CMake with a message that lists the components.
A requested version is accepted when it has the same major number as the installed one and is not newer.

Variables that can be set before ``find_package``:

- ``Komega_USE_STATIC_LIBS``: ``ON`` links the static libraries (``libkomega.a``).
  The default is the shared libraries when they are installed.
  The Fortran run-time libraries are then added, so that a C program can be linked by the C compiler
  (see the note at the end of this section when ``FC`` and the C compiler are of different vendors).
- ``Komega_BLAS_LIBRARIES``, ``Komega_LAPACK_LIBRARIES``: replace the BLAS and LAPACK
  link lines recorded at build time.
  Use a BLAS with the same calling convention as the one :math:`K\omega` was configured with
  (see ``--enable-zdot`` in :ref:`configoption`).
  Libraries given to ``configure`` in the variable ``LIBS`` are recorded on the BLAS link line,
  that is, for every library of :math:`K\omega`; this also holds for the pkg-config files.

Variables set by the package: ``Komega_VERSION``, ``Komega_INCLUDE_DIRS``, ``Komega_MODULE_DIR``
(the Fortran module files), ``Komega_LIBRARY_DIR``, ``Komega_LIBRARIES`` (the targets of the requested components),
``Komega_WITH_MPI``, ``Komega_WITH_OPENMP`` and ``Komega_Fortran_COMPILER``.

- The Fortran module files can only be read by the compiler that wrote them
  (``Komega_Fortran_COMPILER``); give the same compiler to CMake
  (``-DCMAKE_Fortran_COMPILER=...``).
- When :math:`K\omega` was built with MPI (``Komega_WITH_MPI``), the package looks for MPI
  (``find_package(MPI)``) for the languages of the project and adds it to ``Komega::komega``.
  When MPI is not found, :math:`K\omega` is reported as not found.
  A C project that links the static libraries of such a build must also enable Fortran
  (``project(myapp C Fortran)``): its programs are then linked by the MPI Fortran compiler,
  which adds the MPI libraries of Fortran.
- The package finds its directories from its own location:
  the installation directory can be moved as a whole.
  This holds when the directories of the libraries and of the header files are below the
  installation directory, as they are by default
  (not with, for example, ``--libdir`` or ``--includedir`` outside of ``--prefix``;
  the files then keep the directories given to ``configure``).
- CMake looks for the package in ``lib/cmake/Komega`` below the directories of ``CMAKE_PREFIX_PATH``.
  When the libraries are in another directory (for example ``--libdir=install_dir/lib64`` on a system
  where CMake does not search ``lib64``), give the directory of the package itself:
  ``-DKomega_DIR=install_dir/lib64/cmake/Komega``.

``install_dir/share/komega/example/cmake`` is a CMake project that builds the example programs
of :ref:`tutorial` in this way (the program of :ref:`tutorialgpu` for the host, without a GPU):

.. code-block:: bash

   $ cp -r install_dir/share/komega/example work
   $ cd work/cmake
   $ cmake -S . -B build -DCMAKE_PREFIX_PATH=install_dir
   $ cmake --build build
   $ cd build && ctest --output-on-failure

pkg-config
~~~~~~~~~~

.. code-block:: bash

   $ export PKG_CONFIG_PATH=install_dir/lib/pkgconfig:${PKG_CONFIG_PATH}
   $ cc $(pkg-config --cflags komega) -c main.c
   $ cc main.o $(pkg-config --libs komega) -lm -o myapp
   $ gfortran $(pkg-config --cflags komega) main.F90 $(pkg-config --libs komega) -o myapp

``--cflags`` gives ``-Iinstall_dir/include``, which is also where the Fortran compiler finds the module files
(``pkg-config --variable=moddir komega``).
For the other libraries name their files, for example
``pkg-config --libs komega-block komega-ss`` or ``pkg-config --libs komega-expm``;
``komega-block`` and ``komega-expm`` bring ``komega`` with them, ``komega-ss`` does not
(a program that also calls a shifted solver names both: ``pkg-config --libs komega-ss komega``).

- Static linking: ``pkg-config --static --libs komega`` adds the Fortran run-time libraries
  (``Libs.private``). The linker still prefers a shared ``libkomega`` when both are installed.
- ``pkg-config --variable=with_mpi komega`` is ``yes`` for a library built with MPI:
  compile and link the program with the MPI compilers (``mpicc``, ``mpif90``).
  A statically linked C program is then linked with ``mpif90``.
- ``pkg-config --define-variable=prefix=new_dir ...`` uses an installation that was moved to ``new_dir``
  (under the same condition as for the CMake package: the directories of the libraries and of the
  header files are below the installation directory).
- pkg-config does not write a run path: add ``install_dir/lib`` to ``LD_LIBRARY_PATH`` to run a program
  linked with the shared libraries, as above.

.. note::

   This applies to CMake and to pkg-config.
   The Fortran run-time libraries for static linking are those of the Fortran 77 compiler
   that ``configure`` found (``F77``). When ``FC`` is a compiler of another vendor,
   give the same one as ``F77`` (``./configure FC=ifx F77=ifx``), or link the program with the Fortran compiler.
   The OpenMP flag of ``FC`` (for example ``-fopenmp``) is on the same link line:
   a C compiler of another vendor may not accept it, and the program is then linked with the Fortran compiler as well.

.. _configoption:

Options for configure
---------------------

``configure`` has many options and environment variables.
They can be specified at once. E.g.

.. code-block:: bash

  $ ./configure --prefix=/home/komega/ --with-mpi=yes FC=mpif90

All options and variables have default values.
We show a part of them as follows:

``--prefix``

   Default: ``--prefix=/usr/local/``.
   Specify the directory where the library etc. are installed.

``--with-mpi``

   Default: ``--with-mpi=no`` (without MPI).
   Whether use MPI (``--with-mpi=yes``), or not.
   With gfortran 10 or later, add ``-fallow-argument-mismatch`` to ``FCFLAGS``
   (for example ``FCFLAGS="-O2 -fallow-argument-mismatch"``):
   the library calls ``MPI_Allreduce`` with buffers of different types (real, complex and integer),
   which these compilers otherwise reject when the MPI library has no explicit interface for it.

``--with-openmp``

   Default: ``--with-openmp=yes`` (with OpenMP).
   Whether use OpenMP or not (``--with-openmp=no``).

``--enable-shared``

   Default: ``--enable-shared``.
   Whether generate shared library.

``--enable-static``

   Default: ``--enable-static``.
   Whether generate static library.

``--enable-zdot`` / ``--disable-zdot``

   Default: autodetection.
   Controls whether the BLAS ``ZDOTC`` / ``ZDOTU`` functions are used.
   With some BLAS libraries (notably the standard BLAS and the Accelerate
   framework on macOS) these functions return their complex result through a
   hidden first argument (the ``f2c``/``g77`` calling convention) instead of in
   registers as :math:`K\omega` expects, which makes the program crash.
   By default ``configure`` autodetects this by compiling and running a small
   test program: if the BLAS ``ZDOTC`` works it is used, otherwise the library
   falls back to the Fortran intrinsics ``DOT_PRODUCT`` / ``SUM`` (equivalent to
   defining the ``-D__NO_ZDOT`` macro).
   A second test program then compares the values of ``ZDOTC`` and ``ZDOTU``
   for the vector lengths 1 to 67 with sums written in Fortran, and the
   fallback is also chosen when they differ
   (``configure`` prints ``BLAS zdotc/zdotu give wrong values; using DOT_PRODUCT``);
   see :ref:`zdot_wrong_values`.
   Pass ``--enable-zdot`` to force the use of the BLAS functions, or
   ``--disable-zdot`` to force the intrinsic fallback; either option replaces
   the automatic choice. With ``--disable-zdot`` no test program is run.
   With ``--enable-zdot`` the values are still compared,
   but a difference only gives a warning and the BLAS functions are used.
   By default, when cross-compiling (the test programs cannot be run), the safe
   fallback (``--disable-zdot``) is chosen automatically.

``--enable-threadsafe``

   Default: ``--disable-threadsafe``.
   If you want to call :math:`K\omega` routine in the parallel region
   (i.e. plan to solve different equations among threads),
   please use this option (**Experimental**).
   The solver objects of the shifted BiCG method (:ref:`solverobjects`) need no option for this.

   The state of the solvers then belongs to the OpenMP thread (``!$OMP THREADPRIVATE``).
   Each thread can have at most one calculation among the four shifted solvers and the block solver together
   and, independently of it, one set of moments of the kernel polynomial method, at a time.
   All the routines of a calculation (``*_init`` or ``*_restart``, ``*_update``, ``*_get...``, ``*_finalize``)
   must be called by the same OpenMP thread.

   The library must be compiled with OpenMP: do not combine this option with ``--with-openmp=no``
   (the directives would be ignored, and the library would not be thread-safe although the option was given;
   ``make check`` then reports the test below as skipped).
   The BLAS library must be thread-safe.
   In an MPI build, a thread that passes a communicator calls MPI from the library.
   ``MPI_THREAD_FUNNELED`` is enough only if the thread that initialised MPI is the only one that calls MPI
   (in the library or elsewhere); if other threads call MPI too, ``MPI_THREAD_MULTIPLE`` is needed,
   and threads whose calculations run at the same time must pass different communicators
   (for instance from ``MPI_Comm_dup``): two threads must not call a reduction on one communicator at the same time.

   With this option ``make check`` also runs one calculation per thread (``test/test_threadsafe.F90``):
   the four shifted solvers on four threads at the same time and, in an MPI build,
   a calculation with a communicator and one without on two threads of each process.
   The block solver and the moments are not part of that test.

   Up to version 3.0.0 the choice "with or without a communicator" was shared by the threads
   in spite of this option: a thread that passed a communicator and one that did not
   disturbed the inner products of each other (wrong results, or MPI called with an invalid communicator).
   Threads that all made the same choice were not affected.

``FC``

   Default: The fortran compiler chosen automatically from those in the system.
   When ``--with-mpi`` is specified, the corresponding MPI compiler
   (such as ``mpif90``) is searched.
   If ``FC`` printed the end of the standard-output of ``configure`` is not
   what you want, please set it manually as ``./configure FC=gfortran``.

``--help``

   Display all options including above, and stop without configuration.

.. _zdot_wrong_values:

BLAS libraries whose ZDOTC / ZDOTU give wrong values
----------------------------------------------------

A BLAS library can use the calling convention that :math:`K\omega` expects
and still return wrong numbers.
This was found with OpenBLAS 0.3.26 as packaged for Ubuntu 24.04 on an
aarch64 machine, with the kernel named ``armv8sve``.
OpenBLAS selects its kernel at run time: it selected ``armv8sve`` by itself on
a processor with SVE for which it has no kernel of its own, and the fault was
seen only with this kernel. On another aarch64 processor with SVE (Neoverse N2)
the same package selected the kernel ``neoversen2``, and the values were
correct.
With the kernel ``armv8sve`` and random vectors the real part of ``ZDOTC`` and ``ZDOTU`` was wrong for
every length from 1 to 260 that was tried, while the imaginary part,
``DDOT`` and ``DZNRM2`` were correct.
For one element, the conjugated product of :math:`2+3i` and :math:`5+7i`
comes out as :math:`29-i` instead of :math:`31-i`.
With such a library the solvers for complex shifts
(``komega_cocg``, ``komega_bicg`` and everything built on them) do not
converge, or stop with a result that is wrong, and no error is reported.
The other routines that work on complex vectors
(``komega_cg_c``, ``komega_bbicg``, ``komega_kpm``, ``komega_expm`` and the
sample program ``ShiftK.out`` with its library) call ``ZDOTC`` as well;
of these, the test of ``komega_cg_c`` was run with the faulty kernel and passed.
``komega_cg_r`` does not call these routines.
OpenBLAS 0.3.26 and 0.3.27 built from the original source with
``DYNAMIC_ARCH=1`` showed the same fault on that processor, 0.3.28 and 0.3.34
did not (the list of changes of 0.3.28 has the entry
"fixed potential miscompilation of the non-SVE CDOT and ZDOT kernels").

What ``configure`` does
   Without ``--enable-zdot`` / ``--disable-zdot``, ``configure`` compares the
   values of ``ZDOTC`` and ``ZDOTU`` with sums written in Fortran and uses
   ``DOT_PRODUCT`` / ``SUM`` when they differ. For the calls made by
   :math:`K\omega` itself nothing has to be done by hand in that case
   (for LAPACK see below). The line of the test is

   .. code-block:: none

      checking whether BLAS zdotc and zdotu return correct values... no

   followed by the warning
   ``BLAS zdotc/zdotu give wrong values; using DOT_PRODUCT instead (-D__NO_ZDOT)``,
   and ``FCFLAGS`` printed at the end of ``configure`` then contains
   ``-D__NO_ZDOT``. When ``FCFLAGS`` does not contain ``-D__NO_ZDOT``, the
   BLAS functions are used.

Doing it by hand
   Any of the following avoids the problem:

   * ``./configure --disable-zdot`` (the library does not call ``ZDOTC`` /
     ``ZDOTU`` at all), or
   * for OpenBLAS on aarch64, the environment variable
     ``OPENBLAS_CORETYPE=ARMV8`` **at run time**, which selects a kernel
     without the fault.
     It has to be set in every job, and the other BLAS routines then also use
     the kernel for generic processors, or
   * a version of the BLAS library without the fault
     (OpenBLAS 0.3.28 and 0.3.34 were checked, see above).

   ``--disable-zdot`` changes only the calls made by :math:`K\omega` itself.
   LAPACK routines call the inner products of their BLAS library internally:
   with the faulty kernel, ``ZHEEV`` of the same OpenBLAS package returned
   eigenpairs with a residual of 0.3 for a Hermitian matrix of dimension 8
   (:math:`10^{-15}` with ``OPENBLAS_CORETYPE=ARMV8``).
   The parts of :math:`K\omega` that call LAPACK (the libraries
   ``libkomega_ss``, ``libkomega_expm`` and ``libkomega_block``, the sample
   program ``ShiftK.out`` with its library ``libshiftk``, and the tests) are
   therefore not protected by ``--disable-zdot``, and neither by the automatic
   choice of ``configure``: use one of the other two ways for them.

Limit of the test
   The test runs on the machine where ``configure`` runs, with the kernel that
   the BLAS library selects there. A library that selects its kernel at run
   time (OpenBLAS built with ``DYNAMIC_ARCH``, as distributions build it)
   can select another one later: on compute nodes with another processor than
   the login node, with another setting of ``OPENBLAS_CORETYPE``, or after the
   library has been replaced by another version.
   :math:`K\omega` does not repeat the test at run time.
   If the machines differ, run ``configure`` (or at least ``make check``) on the
   machine where the program will run, or pass ``--disable-zdot``, with which
   :math:`K\omega` itself calls neither ``ZDOTC`` nor ``ZDOTU``, whatever the
   BLAS library is. Its cost is the speed of the inner
   products of complex vectors, which are then computed by code generated by
   the Fortran compiler instead of the BLAS library.
