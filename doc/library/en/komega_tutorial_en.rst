.. _tutorial:

Tutorial
========

This chapter walks through a complete C program which uses the library
through ``komega_wrap.h`` (:ref:`cwrapper`), then a second one which finds
eigenvalues with the Sakurai-Sugiura method (:ref:`tutorialss`),
a third one which computes a density of states with the kernel polynomial method
(:ref:`tutorialkpm`), and finally shows how to try the library from Python.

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

Degenerate eigenvalues
~~~~~~~~~~~~~~~~~~~~~~

With one right-hand side (``nl = 1``) a degenerate eigenvalue appears once,
with the sum of the weights of its eigenvectors.
To resolve a degeneracy up to ``nl``-fold, use ``nl`` right-hand sides and ``nl`` projection vectors
(the block version): solve once for each right-hand side :math:`{\boldsymbol v}_b`
and store the projected solutions as ``g[a + nl*(b + nl*j)]``
:math:`= {\boldsymbol u}_a^\dagger (z_j - {\hat H})^{-1} {\boldsymbol v}_b`.
See :ref:`ss` for the details.

.. _tutorialkpm:

Density of states by the kernel polynomial method (C)
-----------------------------------------------------

The example ``example/c/dos_kpm.c`` (installed to the same directory)
uses the routines ``komega_kpm_*`` (:ref:`kpm`, :ref:`kpmalgorithm`).
For a tight-binding chain of 2000 sites it computes the local density of states at the end site,

.. math::

   \rho(E) = \langle 0 | \delta(E - {\hat H}) | 0 \rangle ,

and the Green's function :math:`\langle 0 | (z - {\hat H})^{-1} | 0 \rangle` at a complex energy.
No linear equation is solved: the Chebyshev moments
:math:`\mu_n = \langle 0 | T_n({\tilde H}) | 0 \rangle` are computed once
with matrix-vector products, and everything else is obtained from these numbers.
Unlike the shifted solvers, the cost is fixed in advance by the number of the moments,
which sets the energy resolution over the whole spectrum.

Building and running
~~~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   $ make KOMEGA=install_dir BLAS_LIBS=-lopenblas run_kpm

Only ``libkomega`` and BLAS are linked.
``make check`` in the build directory of the library also builds and runs this example.

The output is

.. code-block:: none

   1. 200 moments from 100 products H v: status 0
      max |mu - mu_exact| = 1.56e-15
   2. komega_kpm_dos (Jackson kernel): status 0

   #     E        rho(E)      semi-infinite chain
      -1.50     0.210554     0.210542
      -1.25     0.248457     0.248481
      -1.00     0.275619     0.275664
      -0.75     0.295020     0.295081
      -0.50     0.308131     0.308202
      -0.25     0.315737     0.315813
       0.00     0.318232     0.318310
       0.25     0.315737     0.315813
       0.50     0.308131     0.308202
       0.75     0.295020     0.295081
       1.00     0.275619     0.275664
       1.25     0.248457     0.248481
       1.50     0.210554     0.210542
   max |rho - rho_exact| = 7.81e-05

   3. komega_kpm_green: status 0
      G(0.5+0.3i) = 0.2117558453 -0.8305420008i, |G - G_exact| = 1.57e-16
   OK

The exact values are those of the semi-infinite chain,
:math:`\rho(E) = \sqrt{4 t^2 - E^2} / (2 \pi t^2)` and
:math:`G(z) = (z - \sqrt{z^2 - 4 t^2}) / (2 t^2)`
(the branch which decays for large :math:`|z|`):
the first 4000 moments of the end site of a chain of 2000 sites are those of the semi-infinite one.
The last digits depend on the compiler and the libraries.

Step 1: the model and the number of the moments
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. literalinclude:: ../../../example/c/dos_kpm.c
   :language: c
   :start-after: [model]
   :end-before: [model-end]

The matrix must be Hermitian. The library sees it only through this product.

.. literalinclude:: ../../../example/c/dos_kpm.c
   :language: c
   :start-after: [parameters]
   :end-before: [parameters-end]

Step 2: the interval of the eigenvalues
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. literalinclude:: ../../../example/c/dos_kpm.c
   :language: c
   :start-after: [init]
   :end-before: [init-end]

``emin`` and ``emax`` must enclose all the eigenvalues of the matrix.
Here they are known (:math:`|E| < 2 t`); in general use a safe bound
(for example the Gershgorin circles, or a Lanczos estimate widened generously).
This is the responsibility of the caller:
when the Chebyshev vectors diverge, ``komega_kpm_update`` stops with ``status[1] = 2``,
but an eigenvalue slightly outside, or with a small weight in the right-hand side,
can spoil the higher moments without being detected (see the remarks in :ref:`kpm`).
The right-hand side is given to ``komega_kpm_init`` in ``v2``.
The routine divides it by a power of two, so that its largest element is between 1/2 and 1
(here ``v2[0]`` becomes 0.5), and remembers the factor: the moments are those of the original vector,
and its overall scale cannot make the inner products of the library overflow or underflow
(the products with the matrix remain the caller's; see ``komega_kpm_init`` in :ref:`kpm` for what is guaranteed).
Use ``v2`` as it is returned.
``idouble = 1`` asks for two moments from each product,
which is possible because the bra and the ket are the same vector.
``komega_kpm_init`` returns a negative ``status[0]`` for invalid arguments.

Step 3: the moments
~~~~~~~~~~~~~~~~~~~

.. literalinclude:: ../../../example/c/dos_kpm.c
   :language: c
   :start-after: [loop]
   :end-before: [loop-end]

The loop is the same reverse communication as that of the solvers:
the caller multiplies the vector returned in ``v2`` by the matrix and calls ``komega_kpm_update``,
until ``status[0]`` becomes negative. Then ``status[1]`` tells whether it succeeded,
and ``status[2]`` how many moments are in ``mu``.
With a bra different from the ket (``idouble = 0``), compute ``v_l[a]``
:math:`= \langle {\boldsymbol l}_a |` ``v2`` :math:`\rangle` before each call, with ``v2`` as it is;
``nmom`` calls are then needed, and the product can be skipped before the last one.
The array ``mu`` is all that the following steps need; it can be written to a file and used later.

Step 4: the density of states
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. literalinclude:: ../../../example/c/dos_kpm.c
   :language: c
   :start-after: [dos]
   :end-before: [dos-end]

The energies are arbitrary; the same moments serve for any grid and any kernel.
The Jackson kernel gives a non-negative density of states in which each eigenvalue is broadened
to nearly a Gaussian of the width :math:`\pi a / N` at the center of the spectrum
(:math:`a`: half width of the interval, :math:`N`: number of the moments; here 0.03).
A structure finer than this, such as the individual levels of this chain (0.003 apart), is smeared out.
The resolution is improved only by more moments, i.e. more products:

.. csv-table::
   :header: "NMOM", "products", "max error of rho"
   :widths: 10, 10, 20

   50, 25, 1.2e-03
   200, 100, 7.8e-05
   800, 400, 4.9e-06

(``make clean`` and ``make CFLAGS="-O2 -DNMOM=50" ... run_kpm``; the final test ``OK`` is printed only
for the default value.)
``kernel = 2`` (Lorentz) gives the Lorentzian broadening of a Green's function with a small imaginary part instead;
``kernel = 0`` (no kernel) should not be used on the real axis.

Step 5: the Green's function
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. literalinclude:: ../../../example/c/dos_kpm.c
   :language: c
   :start-after: [green]
   :end-before: [green-end]

Away from the real axis the Chebyshev series of the Green's function converges geometrically,
so that no kernel is needed and the result is accurate to the rounding error here.
For a real energy inside the interval ``komega_kpm_green`` returns the retarded value,
whose imaginary part is :math:`-\pi` times the result of ``komega_kpm_dos`` with the same kernel.

From Python
~~~~~~~~~~~

The same steps with the test tool in ``python/`` (see the next section):

.. code-block:: python

   import numpy as np
   import komega

   n = 2000
   H = -(np.eye(n, k=1) + np.eye(n, k=-1))
   b = np.zeros(n); b[0] = 1.0

   mu = komega.kpm_moments(H, b, 200, -2.0, 2.0)          # <b|T_n|b>, 100 products
   e = np.linspace(-1.5, 1.5, 13)
   rho = komega.kpm_dos(mu, -2.0, 2.0, e, kernel="jackson").real
   g = komega.kpm_green(mu, -2.0, 2.0, [0.5 + 0.3j])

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
