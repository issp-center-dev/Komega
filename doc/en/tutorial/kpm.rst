.. _tutorialkpm:

Density of states by the kernel polynomial method (C)
-----------------------------------------------------

The example ``example/c/dos_kpm.c`` (installed to ``install_dir/share/komega/example/c/``)
uses the routines ``komega_kpm_*`` (reference: :ref:`kpm`; algorithm: :ref:`kpmalgorithm`).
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

