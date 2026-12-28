.. _tutorial:

Tutorial
========

This chapter walks through a complete C program which uses the library
through ``komega_wrap.h`` (:ref:`cwrapper`) and the same calculation in Fortran,
which calls the routines of the library directly (:ref:`tutorialfortran`), then a second one which finds
eigenvalues with the Sakurai-Sugiura method (:ref:`tutorialss`),
a third one which computes a density of states with the kernel polynomial method
(:ref:`tutorialkpm`), a fourth one for the time evolution (:ref:`tutorialexpm`),
a fifth one which resolves degenerate eigenvalues with the shifted block BiCG method
(:ref:`tutorialblock`), and finally shows how to try the library from Python.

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

With an installed library (``install_dir`` stands for the absolute path of the installation prefix;
a relative path would be looked up from inside ``work``):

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
      -2.5000 -6.561049e-01 -7.233591e-02   7.3e-11
      ...
   max |G - G_direct| = 1.43e-14

   3. recalc on 41 frequencies: converged (0 products H v)
   max |G - G_direct| = 5.24e-14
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

.. _tutorialfortran:

The same Green's function from Fortran
--------------------------------------

The example ``example/fortran/green_chain.F90``
(installed to ``install_dir/share/komega/example/fortran/``)
computes the Green's function of the previous section by calling the shifted BiCG routines directly.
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

.. _tutorialss:

Eigenvalues inside a circle (C, Sakurai-Sugiura method)
--------------------------------------------------------

The example ``example/c/eigen_ss.c`` (installed to ``install_dir/share/komega/example/c/``)
uses the routines of ``libkomega_ss`` (:ref:`ss`, :ref:`ssalgorithm`).
For a Hermitian tight-binding chain of 100 sites it finds the eigenvalues :math:`E_k`
inside the circle :math:`|z - 0.5| < 0.2` and the weights of their eigenvectors at the site :math:`i_0`,
that is, the poles and the residues of

.. math::

   G(z) = \langle i_0 | (z - {\hat H})^{-1} | i_0 \rangle
   = \sum_k \frac{|\langle i_0 | \phi_k \rangle|^2}{z - E_k} .

No new solver is involved:
:math:`G` is computed at points on the circle with the shifted BiCG method exactly as in the first section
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

.. _tutorialkpm:

Density of states by the kernel polynomial method (C)
-----------------------------------------------------

The example ``example/c/dos_kpm.c`` (installed to ``install_dir/share/komega/example/c/``)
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

``install_dir`` stands for the absolute path of the installation prefix.

.. code-block:: bash

   $ cp -r install_dir/share/komega/example/c work
   $ cd work
   $ make KOMEGA=install_dir BLAS_LIBS=-lopenblas run_kpm

Only ``libkomega`` and BLAS are linked (``BLAS_LIBS`` is the BLAS library of your system;
the default of this ``Makefile`` is ``-lblas``).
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
``komega_kpm_init`` returns a negative ``status[0]`` when it fails
(invalid arguments, NaN or Inf in ``v2``, or a computation of moments which is already in progress;
``status[1]`` tells which).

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
whose imaginary part is :math:`-\pi` times the result of ``komega_kpm_dos`` with the same kernel
when the moments are real, as they are here (the bra and the ket are the same vector).

From Python
~~~~~~~~~~~

The same steps with the test tool in ``python/`` (see :ref:`tutorialpython`):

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

.. _tutorialexpm:

Time evolution (C, Krylov-subspace method)
------------------------------------------

``example/c/evolve_chain.c`` (installed to ``install_dir/share/komega/example/c/``) is an example of
the routines of ``libkomega_expm`` (:ref:`expm`, :ref:`expmalgorithm`).
A particle is put on one site of a Hermitian tight-binding chain of 200 sites, and

#. the wave function at later times,
   :math:`|\psi(t + \Delta t)\rangle = \exp(-i {\hat H} \Delta t) |\psi(t)\rangle`, and
#. the imaginary-time evolution :math:`\exp(-\tau {\hat H}) |\psi(0)\rangle`,
   which goes towards the ground state,

are computed and compared with the analytic solution of the chain.
The solvers of the previous sections are not used.

Building and running
~~~~~~~~~~~~~~~~~~~~

``install_dir`` stands for the absolute path of the installation prefix.

.. code-block:: bash

   $ cp -r install_dir/share/komega/example/c work
   $ cd work
   $ make KOMEGA=install_dir BLAS_LIBS=-lopenblas LAPACK_LIBS= run_expm

The link line is ``-lkomega_expm -lkomega $(LAPACK_LIBS) $(BLAS_LIBS)``
(``libkomega_expm`` needs LAPACK as ``libkomega_ss`` does).
The default of this ``Makefile`` is ``LAPACK_LIBS=-llapack``;
it is empty above only because OpenBLAS contains LAPACK.
With separate libraries give both, e.g. ``BLAS_LIBS=-lblas LAPACK_LIBS=-llapack``.
``make check`` in the build directory of the library also builds and runs this example.

The output is

.. code-block:: none

   1. Real time, dt = 2, mmax = 30, tol = 1e-10

   #  t    products sub-steps  P(site0)      P (exact)      width      |psi|^2 - 1
     2.0      18       1   0.1577279715  0.1577279715    2.82843    0.0e+00
     4.0      18       1   0.0294639996  0.0294639996    5.65685    0.0e+00
     6.0      18       1   0.0022742704  0.0022742704    8.48528   -3.3e-16
    ...
    20.0      18       1   0.0000542711  0.0000542711   28.28427   -3.3e-16
   180 products H v in all; max |psi - psi_exact| = 1.02e-10

   2. Imaginary time, tau = 20: 58 products, 2 sub-steps
      energy -1.9874604394 (exact -1.9874604394; ground state -1.9997557139)
      max |psi - psi_exact| / |psi| = 5.54e-12
   OK

(the last digits depend on the compiler and on BLAS).
The probability at the starting site is :math:`J_0(2t)^2` for a long chain,
and the width of the wave packet grows as :math:`\sqrt{2} t`.

Step 1: the matrix as a callback function
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Only the product :math:`{\hat H} {\boldsymbol v}` is needed (no :math:`{\hat H}^\dagger`: the matrix must be Hermitian).

.. literalinclude:: ../../../example/c/evolve_chain.c
   :language: c
   :start-after: [model]
   :end-before: [model-end]

Step 2: describing the problem
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. literalinclude:: ../../../example/c/evolve_chain.c
   :language: c
   :start-after: [params]
   :end-before: [params-end]

.. literalinclude:: ../../../example/c/evolve_chain.c
   :language: c
   :start-after: [setup]
   :end-before: [setup-end]

``mmax`` is the largest dimension of the Krylov subspace (the memory is ``mmax`` + 2 vectors),
``tol`` the tolerance for the error estimate of one call, relative to the norm of the result,
and ``itermax`` the largest number of products in one call.

Step 3: real time
~~~~~~~~~~~~~~~~~

.. literalinclude:: ../../../example/c/evolve_chain.c
   :language: c
   :start-after: [realtime]
   :end-before: [realtime-end]

One call of ``komega_expm_apply`` replaces ``psi`` by :math:`\exp(c {\hat H}) \psi`,
here with :math:`c = -i \Delta t`. The return value must be checked:
with any value other than ``KOMEGA_EXPM_FINISHED`` the vector is *not* the requested one
(with ``KOMEGA_EXPM_ITERMAX`` it is the vector at the part ``res.done`` of the interval; see :ref:`expm`).

The column ``|psi|^2 - 1`` is at the level of the rounding errors.
This is a property of the method (each sub-step is unitary) and does not show that the result is accurate;
the accuracy is controlled by ``tol``.
The errors of successive calls add up: after 10 calls with ``tol`` :math:`= 10^{-10}`
the difference from the exact wave function is :math:`1.0 \times 10^{-10}` here.

Step 4: imaginary time
~~~~~~~~~~~~~~~~~~~~~~

.. literalinclude:: ../../../example/c/evolve_chain.c
   :language: c
   :start-after: [imagtime]
   :end-before: [imagtime-end]

The only difference is the coefficient, :math:`c = -\tau`.
The norm of the result is not one: it is :math:`\langle \psi | e^{-2 \tau {\hat H}} | \psi \rangle^{1/2}`,
which grows or decays exponentially with :math:`\tau` and can overflow (``KOMEGA_EXPM_NONFINITE``)
or underflow for a long interval. In such a case divide the interval and normalize the vector in between,
or shift :math:`{\hat H}` by a constant.

Step 5: choosing ``mmax``, ``tol`` and the time step
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The parameters can be changed when compiling
(``make`` does not notice a change of ``CFLAGS``, hence the ``clean``):

.. code-block:: bash

   $ make clean
   $ make KOMEGA=install_dir BLAS_LIBS=-lopenblas LAPACK_LIBS= CFLAGS="-O2 -DMMAX=10" run_expm

The numbers of products for the real-time part (10 steps of :math:`\Delta t = 2`, ``tol`` :math:`= 10^{-10}`) are

.. list-table::
   :header-rows: 1

   * - ``MMAX``
     - products
     - sub-steps per step
     - max. error
   * - 4
     - 93640
     - 2341
     - :math:`1.5 \times 10^{-10}`
   * - 6
     - 4440
     - 74
     - :math:`1.3 \times 10^{-10}`
   * - 10
     - 600
     - 6
     - :math:`8.0 \times 10^{-11}`
   * - 20
     - 180
     - 1
     - :math:`1.0 \times 10^{-10}`
   * - 30
     - 180
     - 1
     - :math:`1.0 \times 10^{-10}`

-  A small ``mmax`` works but is expensive: the sub-steps become very short.
   Once one sub-step covers the whole step (18 dimensions here), a larger ``mmax`` changes nothing:
   the dimension actually used is decided by the error estimate.
-  With ``mmax = 30`` and ``tol`` :math:`= 10^{-6}`, :math:`10^{-10}` and :math:`10^{-13}`, the 10 steps take 140, 180 and 210 products
   and the errors are :math:`4.6 \times 10^{-7}`, :math:`1.0 \times 10^{-10}` and :math:`1.1 \times 10^{-13}`:
   a tighter tolerance is cheap. (With ``-DTOL=1e-6`` the program ends with ``FAILED``,
   because its own check against the exact solution requires :math:`10^{-8}`.)
-  A longer step is not a problem for the library, which divides it:
   one step of :math:`\Delta t = 20` (``-DDT=20.0 -DNSTEP=1``) with ``mmax = 30`` takes 118 products in 4 sub-steps,
   fewer than the 180 products of the 10 steps of :math:`\Delta t = 2`,
   because all the 30 dimensions are used.
   Choose the step by the times at which the wave function is needed.

In Fortran, or when the vectors are distributed with MPI without the wrapper,
call ``komega_expm_init`` and ``komega_expm_update`` directly (:ref:`expm`).

.. _tutorialblock:

Degenerate eigenvalues with the block solver (C)
------------------------------------------------

The example ``example/c/eigen_block.c`` (installed to ``install_dir/share/komega/example/c/``)
computes the :math:`2 \times 2` matrix

.. math::

   G_{ab}(z) = \langle i_a | (z - {\hat H})^{-1} | i_b \rangle

for two sites :math:`i_0`, :math:`i_1` of a ring of 120 sites
at the quadrature points on a circle, with one run of the shifted block BiCG method
(``libkomega_block``; :ref:`block`, :ref:`blockalgorithm`), and passes it to ``komega_ss_eig`` with ``nl = 2``.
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

.. _tutorialpython:

Trying the library from Python
------------------------------

The directory ``python/`` of the source tree contains small tools for tests.
They need Python 3 with NumPy and the shared library (``libkomega.so``).
They are test tools, not a supported Python interface of the library
(``shiftk.py`` in the same directory is the Python front end of the sample program;
it is installed with ``komega.py`` and described in the manual of the sample program).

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
``komega.solve_block(H, B, z)`` calls the shifted block BiCG method for a block ``B`` of right-hand sides,
and ``komega.ss_points`` / ``komega.ss_eig`` the routines of the Sakurai-Sugiura method.
The location of the libraries can be given by the environment variables
``KOMEGA_LIB`` (``libkomega.so``) and ``KOMEGA_BLAS``.
``solve_block`` needs ``libkomega_block.so`` (``KOMEGA_BLOCK_LIB``) and
``ss_points`` / ``ss_eig`` need ``libkomega_ss.so`` (``KOMEGA_SS_LIB``);
both need LAPACK (``KOMEGA_LAPACK``, when the BLAS library does not contain it).
By default these libraries are looked for next to ``libkomega.so``.

``komega.kpm_moments``, ``komega.kpm_dos`` and ``komega.kpm_green`` call the routines of
the kernel polynomial method (:ref:`kpm`; they are in ``libkomega.so``); see the example at the end of :ref:`tutorialkpm`.

The time evolution (:ref:`expm`) is available as ``komega.expm``
(it needs ``libkomega_expm.so`` and LAPACK; ``KOMEGA_EXPM_LIB`` and ``KOMEGA_LAPACK``):

.. code-block:: python

   psi0 = np.zeros(n, dtype=complex); psi0[0] = 1.0
   res = komega.expm(H, psi0, -1j * 0.5, tol=1e-10, mmax=30)   # exp(-0.5i H) psi0
   print(res.finished, res.nprod, res.nstep, res.error, res.psi)

``python/shiftk_tool.py`` writes small inputs for the sample program ``ShiftK.out``
and compares its output with a direct solution:

.. code-block:: bash

   $ python3 python/shiftk_tool.py generate work --ndim 12 --kind complex
   $ python3 python/shiftk_tool.py check work --shiftk app/src/ShiftK.out
   PASS: ndim=12 nomega=41 max|G - G_ref| = ...

See ``python/README.md`` for the details.
