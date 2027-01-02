.. _tutorialblock:

Degenerate eigenvalues with the block solver (C)
------------------------------------------------

The example ``example/c/eigen_block.c`` (installed to ``install_dir/share/komega/example/c/``)
computes the :math:`2 \times 2` matrix

.. math::

   G_{ab}(z) = \langle i_a | (z - {\hat H})^{-1} | i_b \rangle

for two sites :math:`i_0`, :math:`i_1` of a ring of 120 sites
at the quadrature points on a circle, with one run of the shifted block BiCG method
(``libkomega_block``; reference: :ref:`block`; algorithm: :ref:`blockalgorithm`), and passes it to ``komega_ss_eig`` with ``nl = 2``.
The eigenvalues of the ring, :math:`E_k = -2 \cos(2 \pi k / N)`, are doubly degenerate
(:math:`k` and :math:`N - k`).
With one right-hand side each pair would appear once (see :ref:`tutorialss`);
with the two right-hand sides both copies are found.

Building and running
~~~~~~~~~~~~~~~~~~~~

``install_dir`` stands for the absolute path of the installation prefix.

.. code-block:: bash

   $ cp -r install_dir/share/komega/example/c work
   $ cd work
   $ make KOMEGA=install_dir BLAS_LIBS=-lopenblas LAPACK_LIBS= run_block

The link line is ``-lkomega_block -lkomega_ss -lkomega $(LAPACK_LIBS) $(BLAS_LIBS)``
(``libkomega_block`` needs LAPACK as ``libkomega_ss`` does).
The default of this ``Makefile`` is ``LAPACK_LIBS=-llapack``;
it is empty above only because OpenBLAS contains LAPACK.
With separate libraries give both, e.g. ``BLAS_LIBS=-lblas LAPACK_LIBS=-llapack``.
``make check`` in the build directory of the library also builds and runs this example.

The output is

.. code-block:: none

   1. G (2 x 2) at 128 points on the circle: status 0, 60 iterations, max relative residual 1.5e-15
   2. komega_ss_eig: status 0, 8 eigenvalues inside, rank 12 of 32

   #     E (copy 1)     E (copy 2)     E (exact)   sum of weights(0,1)   exact
     0.3128689301   0.3128689301   0.3128689301   1.485011e-02   1.485011e-02
     0.4158233816   0.4158233816   0.4158233816   1.657536e-02   1.657536e-02
     0.5176380902   0.5176380902   0.5176380902   1.609876e-02   1.609876e-02
     0.6180339887   0.6180339887   0.6180339887   1.348362e-02   1.348362e-02
   max |E - E_exact| = 1.58e-13, max |sum of weights - exact| = 5.69e-16
   OK

Each eigenvalue inside the circle :math:`|z - 0.4667| < 0.2` appears twice.
The eigenvectors of a degenerate eigenvalue are not unique, and neither are the two weights;
their sum is the projector onto the pair,
:math:`(2 / N) \cos[2 \pi k (i_a - i_b) / N]`, which the last two columns compare.
``komega_ss_diagnose`` takes this sum and gives its rank (:ref:`tutorialssrank`).
The last digits depend on the compiler and the libraries.

Step 1: the matrix-block product
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. literalinclude:: ../../../example/c/eigen_block.c
   :language: c
   :start-after: [model]
   :end-before: [model-end]

The solver asks for the product of :math:`{\hat H}` with a block of ``NRHS`` vectors,
stored one vector after another.

Step 2: initialization
~~~~~~~~~~~~~~~~~~~~~~

.. literalinclude:: ../../../example/c/eigen_block.c
   :language: c
   :start-after: [points]
   :end-before: [points-end]

.. literalinclude:: ../../../example/c/eigen_block.c
   :language: c
   :start-after: [init]
   :end-before: [init-end]

The right-hand sides are given in ``v2`` and the shadow block in ``v4``;
``komega_bbicg_init`` replaces them with orthonormal bases.
Unlike the ``*_init`` of the other solvers it reports its failures through ``status``:
``status[1]`` is ``6`` if the right-hand sides are linearly dependent.
The convergence threshold is relative to the norm of :math:`B`.

Step 3: the loop
~~~~~~~~~~~~~~~~

.. literalinclude:: ../../../example/c/eigen_block.c
   :language: c
   :start-after: [loop]
   :end-before: [loop-end]

The loop is that of the shifted BiCG method with blocks in place of vectors:
the two products, the projection ``r_l`` of the present block ``v2``
onto the projection vectors (here the two sites again), and ``komega_bbicg_update``.
The iteration ends when ``status[0]`` is negative.

.. literalinclude:: ../../../example/c/eigen_block.c
   :language: c
   :start-after: [finish]
   :end-before: [finish-end]

``status[1]`` must be tested: ``0`` means convergence.
``6`` means that the block became linearly dependent before convergence,
which ``komega_bbicg_init`` does not handle (no deflation; see the remarks in :ref:`block`,
and :ref:`tutorialblockdefl` for ``komega_bbicg_init_defl``, which does).
``komega_bbicg_getresidual`` returns the relative residual norm at each shift;
it is meaningful after ``0`` and ``1`` (``itermax`` reached) only, so that the program
does not call it, and prints no residual, after a code ``2`` or larger.

Step 4: the eigenvalues
~~~~~~~~~~~~~~~~~~~~~~~

.. literalinclude:: ../../../example/c/eigen_block.c
   :language: c
   :start-after: [eig]
   :end-before: [eig-end]

With ``nl = nrhs`` the array of the projected solutions has the layout of the argument ``g``
of ``komega_ss_eig``. The choice of ``NQ`` and ``NMOM`` follows :ref:`tutorialss`;
the Hankel matrices have the size ``nl*nmom``.

This small matrix is a test problem: the points close to the real axis converge only
when the whole space (120 dimensions, 60 iterations of 2 vectors) has been used.
For a large matrix the method is useful only if the iteration converges long before that,
which depends on the matrix and on the distance of the points from its eigenvalues.


.. _tutorialblockdefl:

Dependent right-hand sides with the block solver (C, Python)
------------------------------------------------------------

The example ``example/c/spin_block.c`` computes the dynamical spin correlation

.. math::

   G_{ij}(\omega) = \langle 0 | {\hat S}^z_i (E_0 + \omega + i \eta - {\hat H})^{-1} {\hat S}^z_j | 0 \rangle

of the Heisenberg chain of 8 spins 1/2 with periodic boundary conditions,
:math:`{\hat H} = \sum_i {\hat {\boldsymbol S}}_i \cdot {\hat {\boldsymbol S}}_{i+1}` (256 states),
for all the pairs of sites with one block solve of 8 right-hand sides :math:`{\hat S}^z_j |0\rangle`.
The ground state has total :math:`S^z = 0`, so that the sum of these 8 vectors vanishes:
the block has rank 7. ``komega_bbicg_init`` refuses such a block with the status ``6``.
``komega_bbicg_init_defl`` (reference: :ref:`blockdeflapi`; algorithm: :ref:`blockdeflation`)
removes the dependent column, returns :math:`G` for the 8 original right-hand sides,
and goes on when the blocks lose rank again during the iteration,
which happens here because of the translation symmetry.

.. code-block:: bash

   $ cp -r install_dir/share/komega/example/c work
   $ cd work
   $ make KOMEGA=install_dir BLAS_LIBS=-lopenblas LAPACK_LIBS= run_spin_block

The link line is ``-lkomega_block -lkomega $(LAPACK_LIBS) $(BLAS_LIBS)``.
``make check`` in the build directory of the library also builds and runs this example.
The output is

.. code-block:: none

   ground-state energy -3.6510934089 (residual 2.3e-15)
   komega_bbicg_init:      status 6 (6: the columns are linearly dependent)
   komega_bbicg_init_defl:
     iteration   1: width 7
     iteration   4: width 4
     status 0, 4 iterations, 25 products with H
     rank of the right-hand sides 7 of 8, 7 columns left out later, 0 restarts
   8 separate solves:      124 iterations, 124 products with H
   max |G - G(separate)| = 8.4e-13 (largest |G| 1.00), max |sum_j G_ij| = 9.0e-16
   #  w      -Im G(pi, w) / pi
      0.00      0.087891
      0.40      0.989325
      0.80      0.285923
      ...

The block Krylov subspace of these right-hand sides has only 26 dimensions
(the states which the operators :math:`{\hat S}^z_j` reach from the ground state),
and the block solver uses each of them once (one of the 5 directions of the last block is left out
as soon as it is too small to matter for the threshold): 7 + 7 + 7 + 4 products with :math:`{\hat H}`
(and as many with :math:`{\hat H}^\dagger`), against 124 for the 8 separate solves,
each of which builds a part of the same subspace again.
After the last iteration the subspace is exhausted: all the columns are left out and the width is 0.
This ratio belongs to this small, highly symmetric problem; for a large matrix without such a structure
the gain of a block solve can be small (see :ref:`block`).
Which columns are left out in the last iterations, where the subspace is exhausted,
is decided at the level of the rounding errors: the widths, the number of the columns left out
and the number of the restarts there depend on the compiler and the libraries, the result does not.

The right-hand sides and the shifts:

.. literalinclude:: ../../../example/c/spin_block.c
   :language: c
   :start-after: [rhs]
   :end-before: [rhs-end]

The initialization has one more argument, ``deftol``. With ``0`` only the columns which are dependent
at the level of the rounding errors are removed; a larger value also removes columns which are nearly dependent,
and what is dropped from them is added to the reported residual norms
(it should not be larger than the convergence threshold):

.. literalinclude:: ../../../example/c/spin_block.c
   :language: c
   :start-after: [init]
   :end-before: [init-end]

In the loop only the first ``width`` columns of the blocks are multiplied by :math:`{\hat H}` and projected;
``komega_bbicg_getdefl`` returns the width before each update.
The arrays keep their 8 columns, and ``x`` is the result for the 8 original right-hand sides:

.. literalinclude:: ../../../example/c/spin_block.c
   :language: c
   :start-after: [loop]
   :end-before: [loop-end]

A program which does not want to follow the width can multiply all the columns as in the loop of
``komega_bbicg_init``: the columns beyond the width are zero, and the result is the same.

After the loop ``info`` tells what happened:

.. literalinclude:: ../../../example/c/spin_block.c
   :language: c
   :start-after: [solve]
   :end-before: [solve-end]

``status[1]`` must still be tested. With deflation ``6`` means that what was left out
(of the right-hand sides with a ``deftol`` which is too large, or during the iterations) is above the threshold; ``komega_bbicg_getresidual_col`` gives the residual norm
of each right-hand side at each shift. The solver does not switch to separate solves by itself.
The example checks the result against separate solves of the 8 columns and against the sum rule
:math:`\sum_j G_{ij} = 0`:

.. literalinclude:: ../../../example/c/spin_block.c
   :language: c
   :start-after: [check]
   :end-before: [check-end]

From Python
~~~~~~~~~~~

``python/spin_block.py`` (installed to ``install_dir/share/komega/python/``) is the same calculation with
``komega.solve_block(..., deflation=True)`` (see :ref:`tutorialpython` for the libraries it needs),
compared with dense solutions:

.. code-block:: bash

   $ python3 install_dir/share/komega/python/spin_block.py

.. code-block:: python

   out = komega.solve_block(h, b, z, threshold=1e-10, deflation=True)   # deftol=0.0
   print(out.status, out.iterations, out.products)
   print(out.rank, out.width, out.deflated, out.restarts, out.dropped)
   print(out.residual_col.max())            # (nrhs, nz): residual of each column

With ``deflation=True`` the matrix (or the function which applies it) is called with blocks of
1 to ``nrhs`` columns (the width at that iteration), not always ``nrhs``.
