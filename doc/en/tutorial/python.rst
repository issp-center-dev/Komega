.. _tutorialpython:

Green's functions from Python
-----------------------------

The module ``komega`` (``python/komega.py``, installed in ``PREFIX/share/komega/python``) calls the library from Python.
It needs Python 3 with NumPy and the shared library (``libkomega.so``).
``komega.green`` computes :math:`\langle l_a|(z_k - H)^{-1}|{\rm rhs}\rangle` for many frequencies :math:`z_k` at once.
It is an experimental interface; its reference, with the ways to install the module and to find the libraries, is :ref:`pythonapi`.

The example ``example/python/green_chain.py`` uses the model of the C tutorial (:ref:`tutorialgreen`):
a tight-binding chain of 100 sites whose last site absorbs, so that :math:`H` is not Hermitian.
The matrix can be given as an array or as two functions for :math:`H v` and :math:`H^\dagger v`:

.. literalinclude:: ../../../example/python/green_chain.py
   :language: python
   :start-after: [model]
   :end-before: [model-end]

**A local Green's function.** With the matrix, the right-hand side :math:`|i_0\rangle` and ``left`` equal to it,
the result has one row, :math:`G(\omega_k) = \langle i_0|(\omega_k + i\eta - H)^{-1}|i_0\rangle`:

.. literalinclude:: ../../../example/python/green_chain.py
   :language: python
   :start-after: [local]
   :end-before: [local-end]
   :dedent: 4

``res.x`` has the shape ``(nl, nz)``: the first index is the projection and the second one the frequency.
``res.residual`` holds the norm of the residual vector of each frequency and ``res.iterations`` the number of iterations.
A calculation which does not converge within ``itermax`` iterations raises ``komega.NotConverged``
(with ``strict=False`` the unconverged result is returned instead).

**Several projections.** The columns of ``left`` are the vectors :math:`\langle l_a|`; here three sites.
The matrix is given by the two functions, and the frequencies are arbitrary complex numbers:

.. literalinclude:: ../../../example/python/green_chain.py
   :language: python
   :start-after: [projections]
   :end-before: [projections-end]
   :dedent: 4

Only the ``nl`` projected components are stored for each frequency, not the solution vectors.

.. code-block:: text

   $ python3 example/python/green_chain.py
   1. local Green's function: converged (100 iterations)

   #    omega       Re G          Im G       residual
      -2.5000 -6.561049e-01 -7.233591e-02   ...
   ...
   max |G - G_direct| = ...

   2. 3 projections, 7 frequencies: converged (100 iterations)
   ...
   max |x - x_direct| = ...
   OK

The program compares both parts with ``numpy.linalg.solve``. The first table has the format of the output of the C example;
``python3 example/python/green_chain.py --compare FILE`` reads the output of ``example/c/green_chain`` from ``FILE``
and compares the numbers (``make check`` does this).
The installed copy runs in the same way: ``python3 PREFIX/share/komega/example/python/green_chain.py``
(it finds ``komega.py`` in ``PREFIX/share/komega/python``).

**Several calculations at once.** ``green`` keeps nothing in the library between calls, so it can be called
while another calculation is in progress, for example inside the function which multiplies by :math:`H`:

.. code-block:: python

   def matvec_with_self_energy(v):
       sigma = komega.green(H_bath, coupling @ v, [omega]).x[:, 0]   # an inner solve
       return H @ v + coupling.conj().T @ sigma

``komega.BiCGObject`` gives the same iteration step by step, for programs which advance several
calculations in turn; see :ref:`pythonapi`.

Other wrappers of the module
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The rest of ``komega.py`` are small wrappers which the tests and the other tutorials use.
They are tools to try the library, not a supported interface
(``shiftk.py`` in the same directory is the Python front end of the sample program;
it is installed with ``komega.py`` and described in :ref:`shiftklib`).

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
``komega.solve_block(H, B, z)`` calls the shifted block BiCG method for a block ``B`` of right-hand sides
(``deflation=True`` for dependent ones: :ref:`tutorialblockdefl`),
and ``komega.ss_points`` / ``komega.ss_eig`` / ``komega.ss_diagnose`` the routines of the Sakurai-Sugiura method
(:ref:`tutorialssrank` uses them from Python).
The location of the libraries can be given by the environment variables
``KOMEGA_LIB`` (``libkomega.so``) and ``KOMEGA_BLAS``.
``solve_block`` needs ``libkomega_block.so`` (``KOMEGA_BLOCK_LIB``) and
``ss_points`` / ``ss_eig`` / ``ss_diagnose`` need ``libkomega_ss.so`` (``KOMEGA_SS_LIB``);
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
