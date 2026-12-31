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
   5.00,1.110254433307633e-01,-3.084040092521202e-03,9.816804508366711e-04,1.388e-17
   OK

The times and the last digits depend on the machine, the compiler and the libraries.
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
``main`` accepts only :math:`L \le 46340`, so that :math:`L^2` fits in an ``int``,
which is the type of the dimension in the library.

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
for a product as cheap as this one a gain is not to be expected, and none is claimed.
The record gives the time of the solver and the part of it spent in the products
(transfers included), so that the two modes can be compared on one machine.

The example is meant as a check that an existing GPU kernel can be connected,
and as a baseline for a version of the library which keeps the vectors on the device.
Such a version does not exist yet.

Building for a GPU
~~~~~~~~~~~~~~~~~~

The options which enable offloading are given in ``OFFLOAD_FLAGS``;
they are used for compiling ``green_square.c`` and for linking.
With GCC built with support for NVIDIA devices:

.. code-block:: bash

   $ make KOMEGA=install_dir BLAS_LIBS=-lopenblas \
       OFFLOAD_FLAGS="-fopenmp -foffload=nvptx-none" green_square
   $ make KOMEGA=install_dir run_square_gpu SQUARE_L=1024

``gcc -v`` shows ``--enable-offload-targets=nvptx-none`` if the compiler was configured for it;
the offloading compiler and the plug-in of the run-time library are often separate packages
(``gcc-13-offload-nvptx`` and ``libgomp-plugin-nvptx1`` on Ubuntu 24.04).
On Ubuntu add ``-fcf-protection=none`` to ``OFFLOAD_FLAGS``:
the compiler of that system enables ``-fcf-protection`` by default,
which is not accepted for the device.

For other compilers the manuals give the following options; they have not been tried with this example.

-  Clang: ``OFFLOAD_FLAGS="-fopenmp --offload-arch=native"``
   (or ``-fopenmp -fopenmp-targets=nvptx64-nvidia-cuda``).
   If ``libkomega`` was built with gfortran, link with the C compiler and name the Fortran
   run-time library: ``SQUARE_LD=clang SQUARE_LIBS="-lgfortran -lgomp"``.
-  NVIDIA HPC compilers: ``CC=nvc FC=nvfortran FCFLAGS= OFFLOAD_FLAGS=-mp=gpu``,
   with ``libkomega`` built by ``nvfortran``.

When reporting a run on a GPU, record the model of the device, the version of its driver,
the compiler and the options, together with the lines of the record above.

.. note::

   What has been checked for this example:
   the product alone and the whole calculation on the host (in ``make check``),
   and compiling and linking for NVIDIA devices with GCC 13.3 (``nvptx-none``),
   including the refusal of ``gpu`` when no device is visible.
   A run on a GPU and a comparison of the times have not been made yet.
