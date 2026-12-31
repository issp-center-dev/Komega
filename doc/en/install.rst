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
methods against dense solutions, the example programs, multi-process tests in MPI builds
and, when Python 3 and NumPy are available, tests through the Python interface and the sample
program ``ShiftK.out`` (it returns a non-zero status on failure).

Then please type

.. code-block:: bash

   $ make install

to store libraries and the sample program to ``install_dir/lib`` and ``install_dir/bin``, respectively.
The header files for C/C++ (``komega.h``, ``komega_wrap.h``, ``komega_expm_wrap.h``) and the Fortran module files
are stored in ``install_dir/include``.
The library of the sample program (``libshiftk``) and its header ``shiftk.h`` are stored with them,
and its Python front end ``shiftk.py`` with ``komega.py`` to ``install_dir/share/komega/python``
(see :ref:`shiftklib`).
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
   ``--disable-zdot`` to force the intrinsic fallback; either choice bypasses
   the autodetection. With ``--enable-zdot`` the values are still compared,
   but a difference only gives a warning.
   When cross-compiling (the test program cannot be run) the safe fallback
   (``--disable-zdot``) is chosen automatically.

``--enable-threadsafe``

   Default: ``--disable-threadsafe``.
   If you want to call :math:`K\omega` routine in the parallel region
   (i.e. plan to solve different equations among threads),
   please use this option (**Experimental**).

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
This was found with OpenBLAS 0.3.26 as packaged for Ubuntu 24.04 on
aarch64 processors that have SVE (the kernel named ``armv8sve``, which that
library selects by itself on such a processor):
with random vectors the real part of ``ZDOTC`` and ``ZDOTU`` was wrong for
every length from 1 to 260 that was tried, while the imaginary part,
``DDOT`` and ``DZNRM2`` were correct.
For one element, the conjugated product of :math:`2+3i` and :math:`5+7i`
comes out as :math:`29-i` instead of :math:`31-i`.
With such a library the solvers for complex shifts
(``komega_cocg``, ``komega_bicg`` and everything built on them) do not
converge, or stop with a result that is wrong, and no error is reported.
``komega_cg_r`` does not call these routines; the test of ``komega_cg_c``
passed, but it calls ``ZDOTC`` too.
OpenBLAS 0.3.26 and 0.3.27 built from the original source with
``DYNAMIC_ARCH=1`` showed the same fault on that processor, 0.3.28 and 0.3.34
did not (the list of changes of 0.3.28 has the entry
"fixed potential miscompilation of the non-SVE CDOT and ZDOT kernels").

What ``configure`` does
   Without ``--enable-zdot`` / ``--disable-zdot``, ``configure`` compares the
   values of ``ZDOTC`` and ``ZDOTU`` with sums written in Fortran and uses
   ``DOT_PRODUCT`` / ``SUM`` when they differ. Nothing has to be done by hand
   in that case; ``FCFLAGS`` printed at the end of ``configure`` then contains
   ``-D__NO_ZDOT``.

Doing it by hand
   Either of the following avoids the problem:

   * ``./configure --disable-zdot`` (the library does not call ``ZDOTC`` /
     ``ZDOTU`` at all), or
   * for OpenBLAS, the environment variable ``OPENBLAS_CORETYPE=ARMV8``
     **at run time**, which selects a kernel without the fault.
     It has to be set in every job, and the other BLAS routines then also use
     the kernel for generic processors.

Limit of the test
   The test runs on the machine where ``configure`` runs, with the kernel that
   the BLAS library selects there. A library that selects its kernel at run
   time (OpenBLAS built with ``DYNAMIC_ARCH``, as distributions build it)
   can select another one later: on compute nodes with another processor than
   the login node, with another setting of ``OPENBLAS_CORETYPE``, or after the
   library has been replaced by another version.
   :math:`K\omega` does not repeat the test at run time.
   If the machines differ, run ``configure`` (or at least ``make check``) on the
   machine where the program will run, or pass ``--disable-zdot``, which is
   correct with every BLAS library. Its cost is the speed of the inner
   products of complex vectors, which are then computed by code generated by
   the Fortran compiler instead of the BLAS library.
