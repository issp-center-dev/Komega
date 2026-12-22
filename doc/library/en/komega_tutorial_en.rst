.. _tutorial:

Tutorial
========

This chapter walks through a complete C program which uses the library
through ``komega_wrap.h`` (:ref:`cwrapper`), then a second one which finds
eigenvalues with the Sakurai-Sugiura method (:ref:`tutorialss`),
and finally shows how to try the library from Python.

Green's function of a chain (C)
-------------------------------

The example ``example/c/green_chain.c``
(installed to ``install_dir/share/komega/example/c/``)
computes the local Green's function

.. math::

   G(\omega) = \langle i_0 | (\omega + i \eta - {\hat H})^{-1} | i_0 \rangle

of a tight-binding chain of 100 sites for many frequencies :math:`\omega` at once.
The last site has an absorbing term :math:`-i\gamma`,
so that :math:`{\hat H}` is not Hermitian:
:math:`{\hat H}^\dagger` differs from :math:`{\hat H}`, which is what the shifted BiCG method
(the method ``komega_wrap.h`` covers) has to be told.
(This :math:`{\hat H}` is still complex symmetric, so the shifted COCG method could be used as well.)
In terms of the library,
the shifts are :math:`z_k = \omega_k + i \eta`,
the right-hand side vector is :math:`| i_0 \rangle`,
and only one component of each solution is wanted (``nl = 1``).

Building and running
~~~~~~~~~~~~~~~~~~~~

With an installed library:

.. code-block:: bash

   $ cp -r install_dir/share/komega/example/c work
   $ cd work
   $ make KOMEGA=install_dir BLAS_LIBS=-lopenblas run

``BLAS_LIBS`` is the BLAS library of your system (the default of this ``Makefile`` is ``-lblas``).
The object file is compiled with the C compiler and linked with the Fortran compiler
which was used for the library, because it adds the Fortran run-time libraries.
``gfortran`` and ``-fopenmp`` are only the defaults of this ``Makefile``:
give the compiler and the flags of your build of the library with ``FC=...`` and ``FCFLAGS=...``
(for example ``FC=mpif90`` for a library built with MPI, or ``FC=ifx FCFLAGS=-qopenmp``),
and the C compiler with ``CC=...``.
``make check`` in the build directory of the library also builds and runs this example.

The output is

.. code-block:: none

   1. first run : not converged within the maximum number of iterations (20 iterations, 20 products H v)
   2. resumed   : converged (100 iterations in total, 100 products H v)

   #    omega       Re G          Im G       residual
      -2.5000 -6.561049e-01 -7.233591e-02   1.5e-33
      ...
   max |G - G_direct| = 1.43e-14

   3. recalc on 41 frequencies: converged (0 products H v)
   max |G - G_direct| = 4.90e-14
   OK

``G_direct`` is obtained in the example by a direct solution of the tridiagonal system.
The last digits depend on the compiler and the BLAS library.

Step 1: the matrix as callback functions
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The library never sees the matrix.
The user gives functions which compute
:math:`{\hat H}{\boldsymbol v}` and :math:`{\hat H}^\dagger{\boldsymbol v}`
(without the shift),
and the projection of a vector onto the wanted components.

.. literalinclude:: ../../../example/c/green_chain.c
   :language: c
   :start-after: [callbacks]
   :end-before: [callbacks-end]

.. note::

   The second function must apply :math:`{\hat H}^\dagger`.
   Using :math:`{\hat H}` for both is correct only when :math:`{\hat H}` is Hermitian;
   otherwise the iteration does not converge to the solution.

The last argument ``ctx`` is the pointer given in ``p.ctx`` below;
here it carries the parameters of the model.

Step 2: describing the problem
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. literalinclude:: ../../../example/c/green_chain.c
   :language: c
   :start-after: [setup]
   :end-before: [setup-end]

``komega_bicg_problem`` and ``komega_bicg_state`` have to be initialized with ``{0}``.

Step 3: solving
~~~~~~~~~~~~~~~

.. literalinclude:: ../../../example/c/green_chain.c
   :language: c
   :start-after: [solve]
   :end-before: [solve-end]

``komega_bicg_solve`` runs the iteration and returns one of the codes listed in :ref:`cwrapper`.
``g[k]`` is the projected solution for the ``k``\ -th shift (``g[i + nl * k]`` in general).
In this tutorial ``itermax`` is deliberately too small,
so the first call returns ``KOMEGA_ITERMAX``;
the data needed to continue are stored in ``state``.

Step 4: resuming
~~~~~~~~~~~~~~~~

.. literalinclude:: ../../../example/c/green_chain.c
   :language: c
   :start-after: [resume]
   :end-before: [resume-end]

When ``state`` holds the data of a previous run,
the calculation is continued from there
(the right-hand side vector is not needed, and ``itermax`` counts the additional iterations).
The arrays in ``state`` can also be written to a file and read back in another run;
see :ref:`cwrapper` for their sizes.

Step 5: other frequencies without matrix-vector products
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. literalinclude:: ../../../example/c/green_chain.c
   :language: c
   :start-after: [recalc]
   :end-before: [recalc-end]

``komega_bicg_recalc`` evaluates the solutions at the new shifts
from the coefficients saved in ``state``.
It cannot add iterations:
if the saved iterations are not enough for a new shift, ``KOMEGA_ITERMAX`` is returned.

Step 6: when something goes wrong
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Always test the returned code.
``KOMEGA_NONFINITE`` means that NaN or Inf appeared,
typically in the vectors returned by the callback functions;
the breakdown codes (``KOMEGA_ALPHA_DIVERGED``, ``KOMEGA_PI_SEED_ZERO``, ``KOMEGA_SHADOW_ORTHOGONAL``)
mean that the iteration cannot be continued with this right-hand side vector.
``state`` is updated only for ``KOMEGA_CONVERGED`` and ``KOMEGA_ITERMAX``;
otherwise it is left as it was.
At the end, the program releases the restart data with ``komega_bicg_state_free(&state)``.

.. _tutorialss:

Eigenvalues inside a circle (C, Sakurai-Sugiura method)
--------------------------------------------------------

The example ``example/c/eigen_ss.c`` (installed to the same directory)
uses the routines of ``libkomega_ss`` (:ref:`ss`, :ref:`ssalgorithm`).
For a Hermitian tight-binding chain of 100 sites it finds the eigenvalues :math:`E_k`
inside the circle :math:`|z - 0.5| < 0.2` and the weights of their eigenvectors at the site :math:`i_0`,
that is, the poles and the residues of

.. math::

   G(z) = \langle i_0 | (z - {\hat H})^{-1} | i_0 \rangle
   = \sum_k \frac{|\langle i_0 | \phi_k \rangle|^2}{z - E_k} .

No new solver is involved:
:math:`G` is computed at points on the circle with the shifted BiCG method exactly as in the previous section
(one run for all the points), and ``komega_ss_eig`` post-processes these numbers.
The eigenvectors themselves are not obtained.

Building and running
~~~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   $ make KOMEGA=install_dir BLAS_LIBS=-lopenblas LAPACK_LIBS= run_ss

``libkomega_ss`` needs LAPACK in addition to BLAS: the link line is
``-lkomega_ss -lkomega $(LAPACK_LIBS) $(BLAS_LIBS)``.
The default of this ``Makefile`` is ``LAPACK_LIBS=-llapack``;
it is empty above because OpenBLAS contains LAPACK.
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
   max |E - E_exact| = 4.38e-12, max |weight - weight_exact| = 1.59e-13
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
   64, 16, 12 of 16, 7.0e-11
   96, 24, 11 of 24, 4.4e-12

-  When the rank ``status[1]`` equals its maximum ``nl*nmom`` (the first two rows),
   the result must not be trusted: increase ``NMOM``, and ``NQ`` with it (``2*NMOM <= NQ``).
-  A larger ``NQ`` suppresses the eigenvalues outside faster, so that fewer places are needed
   (the rank goes down in the table), at almost no additional cost (Step 2).
-  A simple test of the result is to repeat the last step with other ``NMOM`` and ``NQ``
   and to compare the eigenvalues.
-  Do not let the circle pass close to an eigenvalue.

Degenerate eigenvalues
~~~~~~~~~~~~~~~~~~~~~~

With one right-hand side (``nl = 1``) a degenerate eigenvalue appears once,
with the sum of the weights of its eigenvectors.
To resolve a degeneracy up to ``nl``-fold, use ``nl`` right-hand sides and ``nl`` projection vectors
(the block version): solve once for each right-hand side :math:`{\boldsymbol v}_b`
and store the projected solutions as ``g[a + nl*(b + nl*j)]``
:math:`= {\boldsymbol u}_a^\dagger (z_j - {\hat H})^{-1} {\boldsymbol v}_b`.
See :ref:`ss` for the details.

Trying the library from Python
------------------------------

The directory ``python/`` of the source tree contains small tools for tests.
They need Python 3 with NumPy and the shared library (``libkomega.so``).
They are test tools, not a supported Python interface.

.. code-block:: python

   import numpy as np
   import komega            # in python/, or add that directory to PYTHONPATH

   n = 8
   H = np.diag(np.arange(1.0, n + 1)) + 0.1 * (np.eye(n, k=1) + np.eye(n, k=-1))
   b = np.ones(n)
   z = np.array([0.5 + 0.1j, 2.5 + 0.1j])

   res = komega.solve("cocg", H, b, z)       # x[:, k] = (z_k - H)^-1 b
   print(res.converged, res.iterations, res.x[:, 0])

   # stop early, continue, then other shifts without products
   first = komega.solve("cocg", H, b, z, itermax=3)
   res = komega.solve("cocg", H, b, z, restart=first.restart)
   new = komega.recalc("cocg", res.restart, np.array([1.5 + 0.1j]), nl=n)

The first argument selects the method: ``"cg_r"``, ``"cg_c"``, ``"cocg"`` or ``"bicg"``.
The location of the libraries can be given by the environment variables
``KOMEGA_LIB`` (``libkomega.so``) and ``KOMEGA_BLAS``.

``python/shiftk_tool.py`` writes small inputs for the sample program ``ShiftK.out``
and compares its output with a direct solution:

.. code-block:: bash

   $ python3 python/shiftk_tool.py generate work --ndim 12 --kind complex
   $ python3 python/shiftk_tool.py check work --shiftk app/src/ShiftK.out
   PASS: ndim=12 nomega=41 max|G - G_ref| = ...

See ``python/README.md`` for the details.
