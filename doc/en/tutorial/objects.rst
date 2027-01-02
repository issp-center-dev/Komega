.. _tutorialobjects:

Two Green's functions in one process (solver objects)
-----------------------------------------------------

.. warning::

   The routines used in this page are **experimental** (:ref:`solverobjects`):
   their names and arguments may change before the next release.

The routines of the first two tutorials keep the state of the solver inside the library,
so that a program can have one solve at a time.
The examples ``example/c/green_pair.c`` and ``example/fortran/green_pair.F90``
(installed to ``install_dir/share/komega/example/``)
compute the local Green's functions of **two** different chains in one process:

1. with ``komega_bicg_green``, which runs a whole solve from the matrix-vector products given as functions;
2. with two solver objects which are advanced in turn, one iteration each;
3. (C only) with a product which reports an error, to show how it reaches the caller.

The model is the tight-binding chain with an absorbing end of :ref:`tutorialgreen`;
the two chains differ in length, hopping, absorption and site.
Every result is compared with a direct solution of the tridiagonal system.

Building and running
~~~~~~~~~~~~~~~~~~~~

``install_dir`` stands for the absolute path of the installation prefix.

.. code-block:: bash

   $ cp -r install_dir/share/komega/example/c work_c
   $ cd work_c
   $ make KOMEGA=install_dir BLAS_LIBS=-lopenblas run_pair

.. code-block:: none

   1. komega_bicg_green :  100 iterations, max |G - G_direct| = 4.6e-15
   2. two solver objects:  100 and 120 iterations, max |G - G_direct| = 4.6e-15, 7.4e-15
   3. failing product   : code 8 (KOMEGA_SOLVER_CALLBACK_FAILED = 8), code of the product 3, after 4 iterations
      repeated          : code 0, 120 iterations, max |G - G_direct| = 7.4e-15
   green_pair: OK

The last digits depend on the compiler and the BLAS library.
The Fortran program is built in the same way in a copy of ``install_dir/share/komega/example/fortran``
(``make KOMEGA=install_dir BLAS_LIBS=-lopenblas run_pair``) and prints the first two lines and ``green_pair: OK``.
``make check`` in the build directory of the library also builds and runs both.
For a library built with MPI, or with another compiler, give ``FC`` (and ``CC``) to ``make`` as in :ref:`tutorialgreen` and :ref:`tutorialfortran`
(for example ``FC=mpif90``); the CMake project of ``example/cmake`` builds both programs as well.

Step 1: the matrix and the functions
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. literalinclude:: ../../../example/c/green_pair.c
   :language: c
   :start-after: [model]
   :end-before: [model-end]

.. literalinclude:: ../../../example/c/green_pair.c
   :language: c
   :start-after: [callbacks]
   :end-before: [callbacks-end]

The functions receive the pointer ``ctx`` which the program gave to the library, here the address of a ``chain_t``:
the same functions serve both chains, and no global variable is needed.
They return 0, or another value when the product could not be computed.
The output vector must be overwritten, not added to.

Step 2: the whole solve in one call
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. literalinclude:: ../../../example/c/green_pair.c
   :language: c
   :start-after: [green]
   :end-before: [green-end]

``komega_bicg_green`` returns the code of the solve (0: converged) and, in ``ga``, :math:`G(\omega_k)` for all the frequencies.
The last argument is the MPI communicator; see :ref:`solverobjects_mpi` for a library built with MPI.

Step 3: two solves in turn
~~~~~~~~~~~~~~~~~~~~~~~~~~

.. literalinclude:: ../../../example/c/green_pair.c
   :language: c
   :start-after: [objects]
   :end-before: [objects-end]

Each object is created, advanced with ``komega_bicg_solver_step`` and destroyed.
The loop is that of the reverse communication (:ref:`usage`), and the program is free to order the iterations
of the two solves as it likes: here they alternate until both have stopped.
The results are the same numbers as from two separate runs.
Work vectors (``v2``, ``v12``, ``v4``, ``v14``) belong to the program, one set for each solve.

Step 4: a product which fails
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. literalinclude:: ../../../example/c/green_pair.c
   :language: c
   :start-after: [failure]
   :end-before: [failure-end]

The fifth product returns 3. ``komega_bicg_green`` stops and returns ``KOMEGA_SOLVER_CALLBACK_FAILED``,
with the value of the function in ``cb_code``;
``gb`` holds the result of the four completed iterations.
Nothing has to be cleaned up: the same call is simply repeated.
In an MPI program all the processes return this code together, also when the product failed on one of them only.

The same in Fortran
~~~~~~~~~~~~~~~~~~~

.. literalinclude:: ../../../example/fortran/green_pair.F90
   :language: fortran
   :start-after: [use]
   :end-before: [use-end]

The functions given to ``komega_bicg_green`` are ``BIND(C)`` functions;
``ctx`` is a ``TYPE(C_PTR)``, here ``C_LOC`` of the chain, which the functions turn back into a Fortran pointer:

.. literalinclude:: ../../../example/fortran/green_pair.F90
   :language: fortran
   :start-after: [callbacks]
   :end-before: [callbacks-end]

.. literalinclude:: ../../../example/fortran/green_pair.F90
   :language: fortran
   :start-after: [green]
   :end-before: [green-end]

The objects are variables of ``TYPE(komega_bicg_solver)``. The dimension is given as a 64-bit integer.

.. literalinclude:: ../../../example/fortran/green_pair.F90
   :language: fortran
   :start-after: [objects]
   :end-before: [objects-end]
