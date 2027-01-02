.. _tutorialmpi:

Vectors distributed over MPI processes
--------------------------------------

The example ``example/c/green_chain_mpi.c``
(installed to ``install_dir/share/komega/example/c/``)
computes the Green's function of the tight-binding chain of :ref:`tutorialgreen`
with the sites divided into one block per process.
It calls the shifted BiCG routines of ``komega.h`` directly, as the Fortran program of :ref:`tutorialfortran` does.

What the library does with MPI is little:
it sums the inner products of the vectors over the processes of the communicator it is given.
It never sends vector data. Everything else belongs to the program:

*  the distribution of the vectors (``ndim`` is the **local** dimension, and it may differ between the processes),
*  the products with the matrix, including the exchange of the boundary values,
*  the projection ``r_l``, which must be the **same on every process**
   (the projected solutions ``x`` and ``status`` are then the same on every process as well).

The library must have been built with ``--with-mpi=yes`` (:ref:`configoption`).

Building and running
~~~~~~~~~~~~~~~~~~~~

``install_dir`` stands for the absolute path of the installation prefix of a library built with MPI.

.. code-block:: bash

   $ cp -r install_dir/share/komega/example/c work_c
   $ cd work_c
   $ make KOMEGA=install_dir BLAS_LIBS=-lopenblas MPICC=mpicc FC=mpif90 NPROCS=4 run_mpi

The object is compiled with the MPI C compiler and linked with the MPI Fortran compiler,
which adds the run-time libraries of Fortran and of MPI that ``libkomega`` needs.
``run_mpi`` builds the program and starts it with ``mpirun -np 4``
(the target ``green_chain_mpi`` only builds it; ``MPIRUN=...`` gives another launcher or options for it,
for example ``MPIRUN="mpirun --oversubscribe"`` with Open MPI on a machine with fewer than four cores).
``make check`` in the build directory of a library built with MPI runs the example on one process and on
``KOMEGA_TEST_NPROCS`` (default 2) processes; the CMake project ``install_dir/share/komega/example/cmake``
builds it when the package reports ``Komega_WITH_MPI``
(its test starts one process with the launcher that CMake found).

The output on four processes is

.. code-block:: none

      -2.5000  -6.561049e-01  -7.233591e-02   7.3e-11
      ...
   4 processes, 100 iterations: max |G - G_direct| = 4.99e-15
   OK

(frequency, real and imaginary part of :math:`G`, residual norm).
The numbers are the same for every number of processes up to rounding errors,
because the order of the sums changes; the program stops with a non-zero status when the
difference from the direct solution is not below :math:`10^{-8}`.

Step 1: the distribution
~~~~~~~~~~~~~~~~~~~~~~~~

.. literalinclude:: ../../../example/c/green_chain_mpi.c
   :language: c
   :start-after: [layout]
   :end-before: [layout-end]

The library does not know this structure.
A process may have no site at all (more processes than sites): its local dimension is then 0.

Step 2: the products with the matrix
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. literalinclude:: ../../../example/c/green_chain_mpi.c
   :language: c
   :start-after: [matvec]
   :end-before: [matvec-end]

The hopping connects the last site of a block with the first site of the next one,
so that one value is exchanged with each neighbour before the local part of the product is computed.
A send or a receive with ``MPI_PROC_NULL`` does nothing, which covers the two ends of the chain.

Step 3: the projection
~~~~~~~~~~~~~~~~~~~~~~

.. literalinclude:: ../../../example/c/green_chain_mpi.c
   :language: c
   :start-after: [project]
   :end-before: [project-end]

Only one process holds the site :math:`i_0`, but every process must give the same ``r_l`` to the library:
``x`` is accumulated from ``r_l`` on each process separately.
With an ``r_l`` that differs between the processes the values of ``x`` differ as well,
and only the process with the right ``r_l`` has the right result.

Step 4: initialization with the communicator
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. literalinclude:: ../../../example/c/green_chain_mpi.c
   :language: c
   :start-after: [setup]
   :end-before: [setup-end]

The last argument of ``komega_bicg_init`` is a pointer to an ``int`` which holds the **Fortran** handle of the communicator,
obtained with ``MPI_Comm_c2f``.

.. warning::

   With ``NULL`` in place of the communicator the library does not reduce anything:
   each process then iterates with the inner products of its own part of the vectors.
   The library can not notice this. On more than one process the results are wrong,
   or the iteration breaks down on some of the processes only
   (this example then stops on a process which holds no part of the right-hand side vector with ``status[1] = 2``,
   while the others go on: the program fails or hangs).
   A library built without ``--with-mpi=yes`` ignores the communicator, with the same consequences;
   ``pkg-config --variable=with_mpi komega`` and ``Komega_WITH_MPI`` of the CMake package tell
   how an installed library was built (:ref:`consumer`).

In Fortran the communicator is the last, optional, argument of ``*_init`` and ``*_restart``
(``CALL komega_BICG_init(ndim, nl, nz, x, z, itermax, threshold, MPI_COMM_WORLD)``),
and with ``komega_wrap.h`` it is set with ``komega_bicg_set_comm(&problem, comm)``, which takes an ``MPI_Comm``
(include ``mpi.h`` before ``komega_wrap.h``; :ref:`cwrapper`).
The program calls ``MPI_Init`` and ``MPI_Finalize``; the library calls neither.

Step 5: the loop
~~~~~~~~~~~~~~~~

.. literalinclude:: ../../../example/c/green_chain_mpi.c
   :language: c
   :start-after: [loop]
   :end-before: [loop-end]

This is the loop of a serial program.
All the processes call ``komega_bicg_update`` together, and ``status`` is the same on all of them,
so that they leave the loop in the same iteration.
A process must not leave the loop on a condition of its own
(a failed allocation, a NaN in its part of a vector):
the other processes would then wait in the next reduction for ever.
Make such a condition known to all the processes first, as the example does for its allocations with ``MPI_Allreduce``.
Conditions the library itself detects (breakdown, NaN or Inf in the reduced quantities, in ``r_l`` and in :math:`\pi`)
are reported through ``status`` on all the processes.

After the loop, ``x`` and the residual norms of ``komega_bicg_getresidual`` are the same on every process,
and one of them prints them.
The vectors for a restart (:ref:`getvec`) are local parts like ``v2``; the coefficients are the same on every process.
