.. _tutorialpython:

Trying the library from Python
------------------------------

The directory ``python/`` of the source tree contains small tools for tests.
They need Python 3 with NumPy and the shared library (``libkomega.so``).
They are test tools, not a supported Python interface of the library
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
