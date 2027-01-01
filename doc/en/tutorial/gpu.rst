.. _tutorialgpu:

A matrix-vector product on a GPU (C, OpenMP target)
---------------------------------------------------

A program which already computes its product :math:`{\hat H}{\boldsymbol v}` on a GPU
can use this library as it is: the library never sees the matrix,
it only asks the caller for products.
The example ``example/c/green_square.c``
(installed to ``install_dir/share/komega/example/c/``) shows this with OpenMP ``target`` directives
and the interface of :ref:`tutorialgreen` (``komega_wrap.h``; reference: :ref:`cwrapper`).
Only the product runs on the device.
The vectors of the iteration and the inner products stay on the host;
what this costs is described in :ref:`tutorialgpucost`.
The library itself is not changed, and it is built as usual, without any GPU option.

The model is the tight-binding model on the :math:`L \times L` square lattice
with periodic boundary conditions,

.. math::

   ({\hat H}{\boldsymbol v})(x,y) = -v(x+1,y) - v(x-1,y) - v(x,y+1) - v(x,y-1),

and the program computes the local Green's function at the origin and the local density of states,

.. math::

   G_{00}(z) = \langle 0 | (z - {\hat H})^{-1} | 0 \rangle, \qquad
   \rho_0(\omega) = -\frac{1}{\pi} {\rm Im}\, G_{00}(\omega + i\eta),

at the 41 frequencies :math:`\omega = -5, -4.75, \cdots, 5` with :math:`\eta = 0.25`
by one run of the shifted BiCG method.
The result is compared with the exact one of the finite lattice,

.. math::

   G_{00}(z) = \frac{1}{L^2} \sum_{\boldsymbol k} \frac{1}{z - \varepsilon_{\boldsymbol k}}, \qquad
   \varepsilon_{\boldsymbol k} = -2 (\cos k_x + \cos k_y), \qquad
   {\boldsymbol k} = \frac{2\pi}{L} (n_x, n_y).

Building and running on the host
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``install_dir`` stands for the absolute path of the installation prefix.

.. code-block:: bash

   $ cp -r install_dir/share/komega/example/c work
   $ cd work
   $ make KOMEGA=install_dir BLAS_LIBS=-lopenblas run_square

``BLAS_LIBS`` names the BLAS library (``-lblas`` if it is not given), and ``FC`` the Fortran compiler
which links the program (``FC=mpif90`` for an MPI build of the library), as in :ref:`tutorialgreen`.
This compiles the program without any OpenMP option, so that the directives are ignored,
and runs ``./green_square cpu 64``.
No GPU and no particular compiler is needed;
``make check`` in the build directory of the library builds and runs the example in this way.
The arguments are

.. code-block:: none

   green_square [cpu|gpu [L [file.csv]]]

``cpu`` (the default) computes the product on the host and ``gpu`` on the default device of OpenMP.
``L`` is the linear size (default 64). The table is written to ``file.csv`` if it is given,
to the standard output otherwise. The output is

.. code-block:: none

   # device               : cpu
   # lattice              : 64 x 64, dimension 4096
   # frequencies          : 41, omega = -5 ... 5, eta = 0.25
   # product alone        : max |H v - reference| = 0.00e+00 (30 products)
   # status               : converged
   # iterations           : 359
   # products H v, H^+ v  : 718 (718 on the host)
   # time of the solver   : 0.044419 s (0.027563 s in the products)
   # max |G - G_exact|    : 1.70e-12
   omega,re_g,im_g,ldos,abs_error
   -5.00,-2.513112955093909e-01,-2.213884094432165e-02,7.047011941228068e-03,8.328e-16
   -4.75,-2.753435898316406e-01,-2.900377041770072e-02,9.232186860559110e-03,1.222e-15
   ...
   5.00,2.513112955093910e-01,-2.213884094432162e-02,7.047011941228061e-03,7.241e-16
   OK

The times and the last digits depend on the machine, the compiler and the libraries.
In a program compiled without OpenMP, as here, the times are processor times (``clock()``);
with OpenMP they are elapsed times (``omp_get_wtime()``).
The lines which begin with ``#`` are the record of the run;
the columns of the table are :math:`\omega`, :math:`{\rm Re}\,G_{00}`, :math:`{\rm Im}\,G_{00}`,
:math:`\rho_0` and the absolute deviation from the exact value.
The exit status is 0 only if the product agrees with the reference, the solver has converged,
no value is NaN or Inf, and the largest deviation does not exceed :math:`10^{-8}`.
It is 1 if one of these checks fails, 2 for wrong arguments,
and 3 if ``gpu`` was requested but the product does not run on a device.

Step 1: the product
~~~~~~~~~~~~~~~~~~~

.. literalinclude:: ../../../example/c/green_square.c
   :language: c
   :start-after: [model]
   :end-before: [model-end]

.. literalinclude:: ../../../example/c/green_square.c
   :language: c
   :start-after: [matvec]
   :end-before: [matvec-end]

The matrix is not stored; the four neighbours are computed from the site index
:math:`i = x + L y`, and the index never leaves the lattice
because ``L`` is added before the remainder is taken.
``main`` accepts only :math:`L \le 32767`, so that :math:`2 L^2` fits in an ``int`` of 32 bits:
the dimension :math:`L^2` is an ``int`` in the library,
and the loop above addresses the vectors as arrays of :math:`2 L^2` real numbers with ``int`` indices.

-  ``map(to: ...)`` copies the input vector to the device before the loop
   and ``map(from: ...)`` copies the result back after it.
   The lengths are given explicitly because the arrays are known only through pointers.
-  The complex vectors are accessed as arrays of ``2 n`` real numbers.
   C guarantees that a complex number is stored as its real part followed by its imaginary part,
   and the loop then needs nothing but double precision arithmetic on the device.
   How far complex arithmetic is supported in a ``target`` region differs among compilers;
   written in this way the example does not depend on it.
-  ``if(target: use_gpu)`` chooses at run time: with ``cpu`` the same loop runs on the host.
-  The loop asks ``omp_is_initial_device()`` once, at ``i = 0``, and returns the answer
   through the reduction. This is the only reliable way to know where the loop ran:
   without a device, or when the device can not be used, an OpenMP program normally runs
   the region on the host without any message.

The model is real and symmetric, hence Hermitian,
and the same function is given to the solver as the product with :math:`{\hat H}^\dagger`.
For a non-Hermitian matrix a second kernel is needed (see :ref:`tutorialgreen`).

Before the solver is called, the program checks the product alone, on the selected device,
against a second implementation written from the coordinates with explicit tests at the boundaries.
The test vectors are a complex vector without any symmetry and the unit vectors at the four corners,
for :math:`L = 2, 3, 4, 5, 8, 9`. A wrong index at a periodic boundary is found here
and not in the Green's function, where it would be harder to recognize.

Step 2: is there a device, and is it used?
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. literalinclude:: ../../../example/c/green_square.c
   :language: c
   :start-after: [device]
   :end-before: [device-end]

.. literalinclude:: ../../../example/c/green_square.c
   :language: c
   :start-after: [refuse]
   :end-before: [refuse-end]

With ``gpu`` the program stops with exit status 3 unless ``omp_get_num_devices()`` is positive
and a ``target`` region really runs on a device.
After the run it also compares the number of products which ran on the host
(counted in step 1) with zero.
A run on the host is therefore never reported as a run on a GPU.
In addition, the environment variable ``OMP_TARGET_OFFLOAD=MANDATORY`` makes the OpenMP run time
stop the program when a region can not be offloaded; ``make run_square_gpu`` sets it.

Step 3: the solver
~~~~~~~~~~~~~~~~~~

.. literalinclude:: ../../../example/c/green_square.c
   :language: c
   :start-after: [solve]
   :end-before: [solve-end]

.. literalinclude:: ../../../example/c/green_square.c
   :language: c
   :start-after: [project]
   :end-before: [project-end]

This is the call of :ref:`tutorialgreen`; nothing in it knows about the device.
The right-hand side is the unit vector at the origin, and only the component at the origin
of the solutions is kept (``nl = 1``).
The 41 frequencies are solved by one sequence of products.

The number of iterations measured on the host (GCC 13.3, OpenBLAS; threshold :math:`10^{-10}`) is

.. list-table::
   :header-rows: 1

   * - :math:`L`
     - 8
     - 9
     - 64
     - 256
     - 1024
   * - dimension :math:`L^2`
     - 64
     - 81
     - 4096
     - 65536
     - 1048576
   * - iterations
     - 13
     - 15
     - 359
     - 381
     - 382
   * - products
     - 26
     - 30
     - 718
     - 762
     - 764

For the small lattices the iteration ends when the Krylov subspace is exhausted:
the right-hand side has the full symmetry of the lattice and the spectrum is highly degenerate,
so that the subspace is much smaller than :math:`L^2`.
For the large ones the number of iterations is set by :math:`\eta` and the threshold
and no longer depends on the size.
The last digit of these counts depends on the rounding of the machine:
on the machine of :ref:`tutorialgpurun` (another processor and another build of OpenBLAS)
:math:`L = 64` needs 358 iterations (716 products) and the other sizes the numbers of the table.

.. _tutorialgpucost:

What is transferred, and what it costs
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: none

            host (CPU)                                   device (GPU)
   +-------------------------------+
   | Komega: vectors of the BiCG   |
   | iteration, inner products,    |
   | solutions at the 41 shifts    |
   +-------------------------------+
        |  v  (16 N bytes)                         +---------------------+
        +----------------------------------------> |  out = H v          |
        <----------------------------------------+ |  (stencil loop)     |
        |  out (16 N bytes)                        +---------------------+
        |
        |  ... the same for H^dagger v: two products per iteration
        v
     next iteration

In this arrangement every product copies its input to the device and its output back:
about :math:`32 N` bytes for a vector of dimension :math:`N` in complex double precision,
and :math:`64 N` bytes per iteration, since each iteration needs two products.
For :math:`L = 1024` this is about 34 MB per product and, with the 764 products of the table,
about 26 GB in the whole run.
These numbers are estimates from the sizes of the arrays, not measurements.
Whether the device helps depends on how the time of these copies compares
with the time the host needs for the product itself;
for a product as cheap as this one a large gain is not to be expected.
:ref:`tutorialgpurun` gives the times measured on one machine.
The record gives the time of the solver and the part of it spent in the products
(transfers included), so that the two modes can be compared on one machine.

The example is meant as a check that an existing GPU kernel can be connected,
and as a baseline for a version of the library which keeps the vectors on the device.
Such a version does not exist yet.

Building for a GPU
~~~~~~~~~~~~~~~~~~

The options which enable offloading are given in ``OFFLOAD_FLAGS``;
they are used for compiling ``green_square.c`` and for linking.
``make`` does not notice that the options have changed:
remove the program built for the host first, as in the first line below
(and again when changing the compiler).
With GCC built with support for NVIDIA devices:

.. code-block:: bash

   $ rm -f green_square green_square.o
   $ make KOMEGA=install_dir BLAS_LIBS=-lopenblas \
       OFFLOAD_FLAGS="-fopenmp -foffload=nvptx-none" green_square
   $ make KOMEGA=install_dir run_square_gpu SQUARE_L=1024

``gcc -v`` shows ``--enable-offload-targets=nvptx-none`` if the compiler was configured for it;
the offloading compiler and the plug-in of the run-time library are often separate packages
(``gcc-13-offload-nvptx`` and ``libgomp-plugin-nvptx1`` on Ubuntu 24.04).
On Ubuntu for x86-64 add ``-fcf-protection=none`` to ``OFFLOAD_FLAGS``:
the compiler of that system enables ``-fcf-protection`` by default,
which is not accepted for the device.
With these options the example has been compiled and linked on x86-64; it has not been run on a GPU.
On an aarch64 host the offloading compiler of the Ubuntu 24.04 packages (GCC 13.3 and 14.2)
ended with an internal error while compiling the ``target`` region
(offloading to NVIDIA devices from this host is reported as not working in GCC bug 96265),
and Clang was used there instead.

With Clang, and ``libkomega`` built with gfortran:

.. code-block:: bash

   $ rm -f green_square green_square.o
   $ make KOMEGA=install_dir BLAS_LIBS=-lopenblas CC=clang \
       OFFLOAD_FLAGS="-fopenmp --offload-arch=native --cuda-path=/usr/local/cuda-13.0" \
       SQUARE_LD=clang SQUARE_LIBS="-lgfortran -lgomp" green_square
   $ make KOMEGA=install_dir run_square_gpu SQUARE_L=1024

These are the commands of the run in :ref:`tutorialgpurun`.
The compiler of that run was not an installation from one package, but was put together by hand
from parts of two LLVM releases, as the second and the third remark below describe.
Three remarks on the commands:

-  ``--cuda-path`` names the CUDA toolkit, whose ``ptxas`` and ``nvlink`` Clang calls.
   ``--offload-arch=native`` asks for the architecture of the GPU of the machine
   on which the program is compiled.
-  The program is linked with ``clang``, and the Fortran run-time library of ``libkomega``
   is named in ``SQUARE_LIBS``. The directory of ``libgfortran.so`` must be in ``LIBRARY_PATH``
   if the linker does not find it.
   Put the directory of the LLVM libraries before those of GCC in ``LIBRARY_PATH`` and ``LD_LIBRARY_PATH``:
   ``libgomp`` in that directory is another name of the OpenMP library of LLVM,
   so that the program and ``libkomega`` use one OpenMP run-time library
   and not the two of LLVM and of GCC together.
   In the run described below this library for the host (``libomp.so.5``) was the one of LLVM 20.1.2
   (package ``libomp5-20`` of Ubuntu 24.04), because the packages of LLVM 22.1.8 which were used
   did not contain it; Clang and the libraries for offloading were those of 22.1.8.
-  Clang needs the OpenMP library for the device (``libompdevice.a``, ``libomptarget-nvptx.bc``)
   of exactly its own version. It was not part of the binary packages used here
   (LLVM 22.1.8 for arm64 from apt.llvm.org)
   and was compiled from ``openmp/device`` in the sources of the same release.
   Clang 20.1 of Ubuntu 24.04, which has this library, compiled a small test program,
   but its run-time library did not accept the result for this device with CUDA 13.

For the NVIDIA HPC compilers the manual gives the following options; they have not been tried with this example:
``CC=nvc FC=nvfortran FCFLAGS= OFFLOAD_FLAGS=-mp=gpu``, with ``libkomega`` built by ``nvfortran``.

When reporting a run on a GPU, record the model of the device, the version of its driver,
the compiler and the options, together with the lines of the record above.

.. _tutorialgpurun:

A run on a GPU
~~~~~~~~~~~~~~

The example was run on 2026-12-31 on an NVIDIA DGX Spark:
aarch64 processor with 20 cores, one NVIDIA GB10 GPU (driver 580.178.04, CUDA 13.0)
which shares its memory with the host, Ubuntu 24.04.
The program was built with Clang 22.1.8 and the commands above.
This is not a standard installation: the OpenMP library for the device was compiled
from the sources of LLVM 22.1.8 and the one for the host was taken from LLVM 20.1.2
(see the remarks in the previous section).
``libkomega`` was built with gfortran 13.3 (``-O2``) and linked with OpenBLAS 0.3.26 of Ubuntu.
All runs were made with the environment variables ``OPENBLAS_NUM_THREADS=1``
and ``OPENBLAS_CORETYPE=ARMV8``.
The second one is needed on this processor: by itself this OpenBLAS selects its ``armv8sve`` kernels,
whose ``zdotc`` and ``zdotu`` return a wrong real part in OpenBLAS 0.3.26 and 0.3.27
(corrected in 0.3.28; `Issue #54 <https://github.com/issp-center-dev/Komega/issues/54>`_).
With them the solvers for complex shifts did not converge and ``make check`` of the library failed;
with ``ARMV8`` all tests which were run pass (the Python tests were not run).
With ``gpu`` and ``OMP_TARGET_OFFLOAD=MANDATORY``, for :math:`L = 8, 9, 64, 256, 1024` and 2048,
the record shows ``gpu (OpenMP target)`` and ``0 on the host`` in the line of the products,
the status is ``converged`` and the exit status 0;
``nvidia-smi`` lists ``green_square`` as a process of the GPU during the run.
The numbers of iterations are those of the ``cpu`` mode on the same machine,
and the table of :math:`G_{00}` is identical to it in all printed digits.

.. list-table::
   :header-rows: 1

   * - :math:`L`
     - 8
     - 9
     - 64
     - 256
     - 1024
     - 2048
   * - iterations
     - 13
     - 15
     - 358
     - 381
     - 382
     - 382
   * - products on the device
     - 26
     - 30
     - 716
     - 762
     - 764
     - 764
   * - max :math:`|G - G_{\rm exact}|`
     - :math:`1.1 \times 10^{-14}`
     - :math:`4.2 \times 10^{-12}`
     - :math:`2.3 \times 10^{-12}`
     - :math:`1.5 \times 10^{-14}`
     - :math:`5.5 \times 10^{-14}`
     - :math:`9.1 \times 10^{-14}`

The times below are those of the record, in seconds:
the median of three runs, with the smallest and the largest one in parentheses.
All three columns are the same executable;
"host" is the ``cpu`` mode, in which the loop of the product runs on the host
with the number of threads given by ``OMP_NUM_THREADS``.
OpenBLAS ran on one thread in all cases.

Time of the solver:

.. list-table::
   :header-rows: 1

   * - :math:`L`
     - host, 1 thread
     - host, 4 threads
     - GPU
   * - 64
     - 0.028 (0.028 -- 0.028)
     - 0.021 (0.021 -- 0.021)
     - 0.23 (0.22 -- 0.28)
   * - 256
     - 0.46 (0.46 -- 0.46)
     - 0.27 (0.27 -- 0.27)
     - 1.57 (1.41 -- 2.04)
   * - 1024
     - 8.56 (8.55 -- 8.56)
     - 4.66 (4.57 -- 5.11)
     - 7.22 (7.19 -- 7.34)
   * - 2048
     - 35.8 (35.7 -- 35.9)
     - 20.2 (20.2 -- 20.3)
     - 25.0 (25.0 -- 25.1)

Part of it spent in the products (for the GPU: transfers included):

.. list-table::
   :header-rows: 1

   * - :math:`L`
     - host, 1 thread
     - host, 4 threads
     - GPU
   * - 64
     - 0.020 (0.020 -- 0.020)
     - 0.0095 (0.0095 -- 0.0096)
     - 0.21 (0.20 -- 0.26)
   * - 256
     - 0.33 (0.33 -- 0.33)
     - 0.089 (0.089 -- 0.090)
     - 1.41 (1.25 -- 1.88)
   * - 1024
     - 5.22 (5.22 -- 5.22)
     - 1.32 (1.32 -- 1.32)
     - 3.47 (3.31 -- 3.70)
   * - 2048
     - 20.9 (20.9 -- 20.9)
     - 5.22 (5.22 -- 5.22)
     - 9.91 (9.91 -- 9.92)

On this machine the products on the GPU took less time than on one thread of the host
for :math:`L = 1024` and 2048 (factors 1.5 and 2.1), and more for the smaller lattices.
They took more time than on four threads of the host for all sizes.
The time of the whole solver follows only in part,
because the rest of the iteration (3.3 s of the 8.6 s for :math:`L = 1024`) stays on the host.

Where the time of the products on the GPU goes was measured with the profile
of the OpenMP library of LLVM (``LIBOMPTARGET_PROFILE=file.json``), in one run for each size:
for :math:`L = 1024`, of 3.9 s inside the ``target`` regions,
1.8 s were the copy to the device, 1.4 s the copy back and 0.6 s the wait for the loop itself;
for :math:`L = 2048`, of 10.2 s, 5.7 s, 3.0 s and 1.4 s.
(These single runs with the profile switched on took somewhat longer than the runs of the table.)
More than four fifths of the time of a product are thus the transfers of :ref:`tutorialgpucost`,
although the device and the host of this machine share one memory:
the mapped arrays are copied all the same.

The same runs on a second machine of the same model gave
the same iterations, the same table of :math:`G_{00}` and times of the products
within 1 % on the host and within 20 % on the GPU (4.1 s for :math:`L = 1024`, 10.1 s for :math:`L = 2048`).

These are measurements of one model of machine, one compiler and one very cheap product.
They do not say what another GPU, another compiler or a heavier product would give.

.. note::

   What has been checked for this example:
   the product alone and the whole calculation on the host (in ``make check``);
   compiling and linking for NVIDIA devices with GCC 13.3 (``nvptx-none``) on x86-64,
   including the refusal of ``gpu`` when no device is visible;
   and the run on a GPU described above, with Clang 22.1.8 on aarch64
   (a compiler put together by hand, with the OpenMP library for the host from LLVM 20.1.2).
   Not checked: a run of the GCC build on a GPU, the NVIDIA HPC compilers,
   devices of other vendors, and more than one device.
