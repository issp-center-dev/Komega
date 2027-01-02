.. _tutorialss:

Eigenvalues inside a circle (C, Sakurai-Sugiura method)
--------------------------------------------------------

The example ``example/c/eigen_ss.c`` (installed to ``install_dir/share/komega/example/c/``)
uses the routines of ``libkomega_ss`` (reference: :ref:`ss`; algorithm: :ref:`ssalgorithm`).
For a Hermitian tight-binding chain of 100 sites it finds the eigenvalues :math:`E_k`
inside the circle :math:`|z - 0.5| < 0.2` and the weights of their eigenvectors at the site :math:`i_0`,
that is, the poles and the residues of

.. math::

   G(z) = \langle i_0 | (z - {\hat H})^{-1} | i_0 \rangle
   = \sum_k \frac{|\langle i_0 | \phi_k \rangle|^2}{z - E_k} .

No new solver is involved:
:math:`G` is computed at points on the circle with the shifted BiCG method exactly as in :ref:`tutorialgreen`
(one run for all the points), and ``komega_ss_eig`` post-processes these numbers.
The eigenvectors themselves are not obtained.

Building and running
~~~~~~~~~~~~~~~~~~~~

``install_dir`` stands for the absolute path of the installation prefix.

.. code-block:: bash

   $ cp -r install_dir/share/komega/example/c work
   $ cd work
   $ make KOMEGA=install_dir BLAS_LIBS=-lopenblas LAPACK_LIBS= run_ss

``libkomega_ss`` needs LAPACK in addition to BLAS: the link line is
``-lkomega_ss -lkomega $(LAPACK_LIBS) $(BLAS_LIBS)``.
The default of this ``Makefile`` is ``LAPACK_LIBS=-llapack``;
it is empty above only because OpenBLAS contains LAPACK.
With separate libraries give both, e.g. ``BLAS_LIBS=-lblas LAPACK_LIBS=-llapack``.
``make check`` in the build directory of the library also builds and runs this example.

The output is

.. code-block:: none

   1. G at 96 points on the circle: converged (100 iterations, 200 products H v)
   2. komega_ss_eig: status 0, 6 eigenvalues inside, rank 11 of 24

   #        E            E (exact)       weight       weight (exact)
     0.3404871114   0.3404871114   6.147640e-03   6.147640e-03
     0.4016141457   0.4016141457   1.979719e-02   1.979719e-02
     0.4623526442   0.4623526442   6.724497e-03   6.724497e-03
     0.5226438464   0.5226438464   2.229138e-03   2.229138e-03
     0.5824294245   0.5824294245   1.844972e-02   1.844972e-02
     0.6416515396   0.6416515396   1.158657e-02   1.158657e-02
   max |E - E_exact| = 4.05e-12, max |weight - weight_exact| = 1.57e-13
   OK

The exact values are the analytic ones of the chain,
:math:`E_k = -2 t \cos[k \pi / (N + 1)]`.
The last digits depend on the compiler and the libraries.

Step 1: the model and the two parameters
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. literalinclude:: ../../../example/c/eigen_ss.c
   :language: c
   :start-after: [model]
   :end-before: [model-end]

The matrix is Hermitian, so one function gives both
:math:`{\hat H} {\boldsymbol v}` and :math:`{\hat H}^\dagger {\boldsymbol v}`.

.. literalinclude:: ../../../example/c/eigen_ss.c
   :language: c
   :start-after: [circle]
   :end-before: [circle-end]

``NQ`` is the number of the points on the circle (the number of the shifts of the solver),
and ``NMOM`` is the number of the poles the method has room for (with ``nl = 1``).
How to choose them is the subject of Step 4.

Step 2: the points on the circle and the Green's function there
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. literalinclude:: ../../../example/c/eigen_ss.c
   :language: c
   :start-after: [points]
   :end-before: [points-end]

``komega_ss_points`` returns the points ``z``; they are given to the solver as its shifts.

.. literalinclude:: ../../../example/c/eigen_ss.c
   :language: c
   :start-after: [solve]
   :end-before: [solve-end]

The projected solutions ``g[j]`` :math:`= G(z_j)` are all that ``komega_ss_eig`` needs.
All the shifts share one Krylov subspace, so that each iteration needs the products
:math:`{\hat H} {\boldsymbol v}` and :math:`{\hat H}^\dagger {\boldsymbol v}` only once
however many points there are. More points add only the work on the scalars
and on the projected vectors of each shift; the number of the iterations is that
needed by the slowest shift, which can change a little with the points.
The convergence threshold is tight because the result cannot be more accurate than ``g`` is.

Step 3: the eigenvalues and the weights
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. literalinclude:: ../../../example/c/eigen_ss.c
   :language: c
   :start-after: [eig]
   :end-before: [eig-end]

``eig[0], ..., eig[neig-1]`` are the eigenvalues inside the circle in the ascending order of the real part,
and ``weight[i]`` is the residue of :math:`G` at ``eig[i]``.
Test ``status[0]`` (``0`` for success), and look at ``status[1]``,
the numerical rank of the Hankel matrix, as explained in the next step.

Step 4: choosing ``NQ`` and ``NMOM``
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The eigenvalues outside the circle are not simply ignored.
An eigenvalue at the distance :math:`|\xi|` from the center in units of the radius
enters with the factor :math:`1 / (1 + \xi^{\tt NQ})`,
and each of those which are not negligible occupies one of the ``NMOM`` places.
In this chain the eigenvalues are 0.06 apart, so that many of them lie just outside the circle.
If there is no room for them, the result is wrong without any error code.
Building the example with other values shows it
(``make`` does not notice a change of ``CFLAGS``, hence the ``clean``):

.. code-block:: bash

   $ make clean
   $ make KOMEGA=install_dir BLAS_LIBS=-lopenblas LAPACK_LIBS= CFLAGS="-O2 -DNQ=32 -DNMOM=12" run_ss

The program compares with the exact values and ends with ``FAILED`` (and ``make`` with an error)
for the rows of the table whose error is not below ``1e-8``.

.. csv-table::
   :header: "NQ", "NMOM", "rank", "max error of E"
   :widths: 10, 10, 15, 25

   32, 12, 12 of 12, 3.9e-03
   32, 16, 16 of 16, 1.3e-04
   48, 16, 14 of 16, 9.7e-09
   64, 16, 12 of 16, 7.1e-11
   96, 24, 11 of 24, 4.1e-12

-  When the rank ``status[1]`` equals its maximum ``nl*nmom`` (the first two rows),
   the result must not be trusted: increase ``NMOM``, and ``NQ`` with it (``2*NMOM <= NQ``).
-  A larger ``NQ`` suppresses the eigenvalues outside faster, so that fewer places are needed
   (the rank goes down in the table), at almost no additional cost (Step 2).
-  A simple test of the result is to repeat the last step with other ``NMOM`` and ``NQ``
   and to compare the eigenvalues.
-  Do not let the circle pass close to an eigenvalue.
-  Keep the number of eigenvalues inside the circle small.
   The circle of this example contains six of them (error 4e-12).
   In the experiments listed in the remarks of :ref:`ss`,
   the accuracy fell by about one digit for each further eigenvalue per right-hand side,
   with a status of 0 and a rank below ``nl*nmom``,
   and other ``NMOM`` and ``NQ`` did not recover it:
   the comparison of the results of different ``NMOM`` and ``NQ`` described above can fail to show this loss.
   Use several small circles, or several independent right-hand sides (:ref:`tutorialblock`),
   and compare with the eigenvalues obtained from a second circle of another center and radius
   (an indication, not a bound).

Degenerate eigenvalues
~~~~~~~~~~~~~~~~~~~~~~

With one right-hand side (``nl = 1``) a degenerate eigenvalue appears once,
with the sum of the weights of its eigenvectors.
To resolve a degeneracy up to ``nl``-fold, use ``nl`` right-hand sides and ``nl`` projection vectors
(the block version): solve once for each right-hand side :math:`{\boldsymbol v}_b`
and store the projected solutions as ``g[a + nl*(b + nl*j)]``
:math:`= {\boldsymbol u}_a^\dagger (z_j - {\hat H})^{-1} {\boldsymbol v}_b`.
See :ref:`ss` for the details.
The shifted block BiCG method does this with one run for all the right-hand sides:
see :ref:`tutorialblock`.
A degenerate eigenvalue is then returned several times, and the weights of its copies have to be summed:
``komega_ss_diagnose`` does this and gives the rank of the sum (:ref:`tutorialssrank`).

