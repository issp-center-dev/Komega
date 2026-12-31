.. _tutorialfortran:

The same Green's function from Fortran
--------------------------------------

The example ``example/fortran/green_chain.F90``
(installed to ``install_dir/share/komega/example/fortran/``)
computes the Green's function of the tight-binding chain of :ref:`tutorialgreen` by calling the shifted BiCG routines directly.
There is no convenience layer in Fortran, and none is needed:
the loop over the iterations is written in the program,
which computes the two products with the matrix between the calls of the library
(the reverse communication of :ref:`usage`).
The other solvers (``komega_cg_r``, ``komega_cg_c``, ``komega_cocg``) are used in the same way;
they need one product per iteration and no shadow vector.

Building and running
~~~~~~~~~~~~~~~~~~~~

``install_dir`` stands for the absolute path of the installation prefix.

.. code-block:: bash

   $ cp -r install_dir/share/komega/example/fortran work_fortran
   $ cd work_fortran
   $ make KOMEGA=install_dir BLAS_LIBS=-lopenblas run

Use the Fortran compiler which was used for the library:
the module file ``komega_bicg.mod`` in ``install_dir/include`` can be read only by that compiler.
``gfortran`` and ``-O2 -fopenmp`` are only the defaults of this ``Makefile``;
give the compiler and the flags of your build of the library with ``FC=...`` and ``FCFLAGS=...``
(for example ``FC=mpif90`` for a library built with MPI).
``make check`` in the build directory of the library also builds and runs this example.
In a project of your own, CMake or pkg-config can write the compile and link lines instead of this ``Makefile``
(see :ref:`consumer`; ``install_dir/share/komega/example/cmake`` builds the examples with CMake).

The output is

.. code-block:: none

   Converged in 100 iterations
   #    omega       Re G          Im G       residual
      -2.5000 -0.656105E+00 -0.723359E-01   0.7E-10
      ...
   max |G - G_direct| =  0.50E-14
   OK

The last digits depend on the compiler and the BLAS library.

Step 1: the matrix
~~~~~~~~~~~~~~~~~~

.. literalinclude:: ../../../example/fortran/green_chain.F90
   :language: fortran
   :start-after: [model]
   :end-before: [model-end]

The library never sees this module. ``matvec`` computes :math:`{\hat H}{\boldsymbol v}`
or :math:`{\hat H}^\dagger{\boldsymbol v}`; ``direct`` is used only to check the result.

Step 2: initialization
~~~~~~~~~~~~~~~~~~~~~~

.. literalinclude:: ../../../example/fortran/green_chain.F90
   :language: fortran
   :start-after: [use]
   :end-before: [use-end]

.. literalinclude:: ../../../example/fortran/green_chain.F90
   :language: fortran
   :start-after: [setup]
   :end-before: [setup-end]

``v2`` holds the right-hand side vector before the first iteration
and the residual vector afterwards (the library updates it); ``v4`` is the shadow vector,
which can be any vector not orthogonal to the right-hand side (here the same one).
``x(nl,nz)`` receives the projected solutions; ``itermax`` is the upper limit of the iterations,
and with ``itermax > 0`` the library also stores the data for a restart (:ref:`restart`).
In an MPI program the communicator is given as the last, optional, argument.

Step 3: the loop
~~~~~~~~~~~~~~~~

.. literalinclude:: ../../../example/fortran/green_chain.F90
   :language: fortran
   :start-after: [loop]
   :end-before: [loop-end]

Before each call of ``komega_BICG_update`` the program gives the projection ``r_l`` of the
residual vector (here its component at the site :math:`i_0`)
and the products ``v12`` :math:`= {\hat H}` ``v2`` and ``v14`` :math:`= {\hat H}^\dagger` ``v4``.
The iteration ends when ``status(1)`` is negative.

Step 4: the result
~~~~~~~~~~~~~~~~~~

.. literalinclude:: ../../../example/fortran/green_chain.F90
   :language: fortran
   :start-after: [result]
   :end-before: [result-end]

``status(2)`` tells why the iteration ended: ``0`` for convergence, ``1`` when ``itermax`` was reached,
``2`` to ``4`` for a breakdown and ``5`` when NaN or Inf appeared (:ref:`update`).
Test it before using ``x``.
``komega_BICG_finalize`` must be called on every path, also after a failure:
only one calculation can be active at a time, and the next ``*_init`` needs the arrays released.

