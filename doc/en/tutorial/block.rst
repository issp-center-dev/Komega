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
which this solver cannot handle (no deflation); see the remarks in :ref:`block`.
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

