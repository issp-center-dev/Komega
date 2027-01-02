.. _pythonapi:

Python interface (experimental)
===============================

.. warning::

   The interface of this page is **experimental**, like the solver objects of the library
   (:ref:`solverobjects`) on which it is built: it was added after version 3.0.0,
   and its names and arguments may change before the next release.

The module ``komega`` (the file ``python/komega.py``) calls the shared libraries through ``ctypes``.
It contains no compiled code of its own.
Its supported part is the calculation of Green's functions at many frequencies:

.. code-block:: python

   import numpy as np
   import komega

   res = komega.green(H, rhs, z, left=L)    # res.x[a, k] = <l_a| (z_k - H)^-1 |rhs>

- ``komega.green`` : one call for the whole calculation; the matrix is a NumPy array (or anything with ``H @ v``) or a function;
- ``komega.BiCGObject`` : the same iteration step by step, for programs which do the products themselves;
- ``komega.library_info``, ``komega.has_solver_objects`` : which library is in use and what it provides.

The example is ``example/python/green_chain.py`` (:ref:`tutorialpython`).

What it is built on
-------------------

``green`` and ``BiCGObject`` use the solver objects ``komega_bicg_solver_*`` of ``libkomega`` (:ref:`solverobjects`).
The state of a calculation is therefore in an object and not in the library:
several calculations can be in progress at once, a calculation can be started inside the product of another one,
and after an error the object is destroyed and the library is as before.
The iteration is driven from Python, one call of ``komega_bicg_solver_step`` for each iteration;
``komega_bicg_green`` of the C interface is not used, because an exception raised by a product in Python
can not pass through a C function which is in the middle of a loop.
The results are the same numbers as those of ``komega_bicg_update``.

The rest of the module is older and is kept as it is:

- ``komega.solve`` / ``komega.recalc`` / ``komega.Solver`` : thin wrappers of ``komega_<method>_init``, ... for the four methods,
  with restart. They keep the state in the library (one solve at a time in a process) and are used by the tests;
  they return an unconverged result instead of raising an exception.
- ``komega.ss_points`` / ``ss_eig`` / ``ss_diagnose``, ``kpm_*``, ``expm``, ``solve_block`` : wrappers of the other libraries, used by the tests and the examples.
- ``shiftk.py`` : the Python front end of the sample program ShiftK (:ref:`shiftklib`); it reads the input files of ``ShiftK.out``.
  It is a command for that program and not part of the interface of this page. It imports ``komega`` to load the libraries.

Requirements
------------

.. list-table::
   :header-rows: 1
   :widths: 25 75

   * - Component
     - Version
   * - Komega
     - a shared ``libkomega`` with the solver objects, i.e. newer than release 3.0.0.
       With the library of 3.0.0 the module can be imported and ``komega.solve`` works, but ``komega.green`` raises ``KomegaError``.
   * - Python
     - 3.8 or newer (tested with 3.12 and 3.13)
   * - NumPy
     - 1.17 or newer (tested with 1.26 and 2.x)
   * - Operating system
     - Linux and macOS (``libkomega.so`` / ``libkomega.dylib``). Windows is not supported.

The library has no routine which returns its version number.
The module therefore looks for the routines it needs (``komega.has_solver_objects()``) and says so when they are missing.
``komega.__version__`` (also the version of the pip package) is the version of the release the file belongs to;
until the next release it stays 3.0.0, the version in ``configure.ac``, also for the files with ``komega.green``.
It does not tell which library is loaded: ``has_solver_objects()`` does.

Installation
------------

The module is a single file, and the libraries are found when it is used. There are three ways:

1. **Without installation.** ``make install`` puts ``komega.py`` into ``PREFIX/share/komega/python``:

   .. code-block:: bash

      $ export PYTHONPATH=PREFIX/share/komega/python
      $ python3 -m komega          # prints what is found and runs a small test

   From there the libraries in ``PREFIX/lib`` are found without any setting.
   In the source tree the directory is ``python/`` and the libraries are those of ``src/.libs``.

2. **With pip, into a virtual environment.** The same directory has a ``pyproject.toml``:

   .. code-block:: bash

      $ python3 -m venv venv
      $ cp -r PREFIX/share/komega/python komega_py       # pip builds inside the directory it is given
      $ venv/bin/python -m pip install numpy ./komega_py
      $ export PKG_CONFIG_PATH=PREFIX/lib/pkgconfig${PKG_CONFIG_PATH:+:${PKG_CONFIG_PATH}}
      $ venv/bin/python -m komega

   pip writes its build files into the directory it is given; the copy keeps them out of the installation
   (and out of ``python/`` of the source tree, which can be used in the same way).
   Only ``komega.py`` is installed, so the libraries are no longer next to the module:
   they are found through ``pkg-config``, the environment variable ``KOMEGA_LIB``
   (the full path, ``PREFIX/lib/libkomega.so``, on macOS ``libkomega.dylib``) or the system loader (next section).
   pip downloads ``setuptools`` for the build, and NumPy if it is missing. Without a network connection use the first way,
   or, in an environment which already has NumPy and setuptools,
   ``pip install --no-build-isolation --no-deps ./komega_py``.
   ``python/test_install.sh`` of the source tree does these steps in a temporary directory and compares the results
   with NumPy (``KOMEGA_LIB=$PWD/src/.libs/libkomega.so sh python/test_install.sh`` in a built tree),
   and also with the C example when ``KOMEGA_C_OUTPUT`` names a file with the output of ``example/c/green_chain``.

3. ``make check`` runs the tests with the module of the source tree; nothing has to be installed for them.

The package is not published on PyPI, and it contains no compiled extension:
the Fortran library is built and installed by ``configure`` and ``make`` as before.

.. _pythonlibs:

Where the libraries are looked for
----------------------------------

``libkomega`` is looked for in this order; the first file found is loaded:

1. the argument of ``komega.load(path)``;
2. the environment variable ``KOMEGA_LIB`` (the full path of ``libkomega.so`` or ``libkomega.dylib``);
3. ``../src/.libs`` from the module (the source tree);
4. ``../../../lib`` and ``../../../lib64`` from the module (``PREFIX/lib`` for the module in ``PREFIX/share/komega/python``);
5. the directory printed by ``pkg-config --variable=libdir komega`` (set ``PKG_CONFIG_PATH`` to ``PREFIX/lib/pkgconfig``);
6. the system loader (``ctypes.util.find_library``).

A path which is given but can not be loaded is an error (``OSError``); the search does not go on to another library.
``libkomega`` does not record which BLAS it needs, so the module loads a BLAS library before it:
the one of ``KOMEGA_BLAS`` (a full path) when that is set, otherwise ``openblas`` or ``blas`` as the system loader finds them.
The other libraries (``libkomega_ss``, ``libkomega_expm``, ``libkomega_block``, which ``green`` does not need)
are looked for next to ``libkomega``; ``KOMEGA_SS_LIB``, ``KOMEGA_EXPM_LIB``, ``KOMEGA_BLOCK_LIB`` and ``KOMEGA_LAPACK`` override this.
``komega.library_info()`` returns a dictionary: ``"libkomega"`` is the path of the library in use,
``"solver_objects"`` tells whether it has the solver objects, and ``"module"``, ``"python"`` and ``"numpy"`` are the versions
of the module, of Python and of NumPy.

``komega.green``
----------------

.. code-block:: python

   res = komega.green(H, rhs, z, left=None, nl=None, Hdag=None, hermitian=False,
                      itermax=1000, threshold=1e-12, strict=True)

computes :math:`x_{a k} = \langle l_a | (z_k - H)^{-1} | {\rm rhs} \rangle` for all the shifts :math:`z_k` at once
by the shifted BiCG method. :math:`H` is a general complex matrix.

.. list-table::
   :header-rows: 1
   :widths: 18 82

   * - Argument
     - Meaning
   * - ``H``
     - A matrix of shape ``(ndim, ndim)`` -- anything for which ``H @ v`` is defined, for example a NumPy array or a SciPy sparse matrix --
       or a function ``v -> H v``. The function gets a ``complex128`` array of length ``ndim`` which belongs to ``green``:
       it must not be changed or kept. It returns an array of shape ``(ndim,)``, which is copied.
   * - ``rhs``
     - The right-hand side vector, one-dimensional, real or complex. Its length is ``ndim``.
   * - ``z``
     - The shifts (frequencies), one-dimensional, real or complex, at least one.
   * - ``left``
     - Array of shape ``(ndim, nl)`` whose columns are the vectors :math:`l_a`, or of shape ``(ndim,)`` for one vector.
       Default: the first ``nl`` unit vectors, i.e. the first ``nl`` components of the solution vectors.
   * - ``nl``
     - Number of projections when ``left`` is not given (default ``ndim``: the whole solution vectors).
       In both cases :math:`1 \le` ``nl`` :math:`\le` ``ndim``.
   * - ``Hdag``
     - :math:`H^\dagger` as a matrix or a function. For a matrix ``H`` the default is ``H.conj().T``.
       For a function ``H`` it is required, unless ``hermitian=True``.
   * - ``hermitian``
     - ``True`` : ``H`` is Hermitian and is used for both products.
   * - ``itermax``
     - Maximum number of iterations (at least 1). Each iteration does one product with :math:`H` and one with :math:`H^\dagger`.
   * - ``threshold``
     - The iteration stops when the 2-norm of the residual vector of every shift is below this value.
       It is an absolute value (not relative to the norm of ``rhs``), as in the library.
   * - ``strict``
     - ``True`` (default): a calculation which does not converge raises ``komega.NotConverged``.
       ``False`` : the result is returned, and ``res.converged`` has to be looked at.

The result ``res`` is a named tuple:

.. list-table::
   :header-rows: 1
   :widths: 18 82

   * - Field
     - Meaning
   * - ``x``
     - ``complex128`` array of shape ``(nl, nz)``: **the first index is the projection, the second one the shift**,
       ``x[a, k]`` :math:`= x_{a k}`. It is stored in Fortran order (the layout ``x[a + nl * k]`` of the C interface).
   * - ``converged``
     - ``True`` when all the shifts are converged.
   * - ``code``, ``message``
     - 0 converged, 1 ``itermax`` reached, 2 to 4 breakdown of the method, 5 NaN or Inf appeared
       (the codes of ``status[1]`` in :ref:`usage`); ``message`` is the text of ``komega.GREEN_STATUS_MESSAGE``.
   * - ``iterations``
     - Number of iterations done.
   * - ``residual``
     - 2-norm of the residual vector of each shift, shape ``(nz,)``; ``None`` when there is none
       (a failure in the first iteration).
   * - ``status``
     - The three integers of the last iteration (:ref:`usage`), or ``None`` without an iteration.

**Types and copies.** All the arguments are copied and converted to ``complex128``; none of them is changed,
and the result shares no memory with them. Real input is accepted; the result is always complex.
``res.x`` is a new array which belongs to the caller.
A matrix ``H`` is not copied: it is used through ``H @ v``, so that a sparse matrix stays sparse.
When ``rhs`` is zero, the result is zero and no product is done.

**Errors.**

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - Exception
     - Raised when
   * - ``ValueError``, ``TypeError``
     - the shapes do not fit; ``rhs``, ``z`` or ``left`` contain NaN or Inf; a product returns an array of another shape;
       ``itermax``, ``nl`` or ``threshold`` are not valid; a function ``H`` is given without ``Hdag``.
   * - the exception of the product
     - ``H`` or ``Hdag`` raise an exception: it is passed on unchanged.
   * - ``komega.NotConverged``
     - the calculation stopped without convergence and ``strict`` is true. Its attribute ``result`` is the result described above
       (with ``x`` of the last iteration). It is a subclass of ``komega.KomegaError``.
   * - ``komega.KomegaError``
     - the library has no solver objects (release 3.0.0 or older), or it refused to create one
       (a library built with MPI in a process where MPI is initialized).
   * - ``OSError``
     - the library is not found or can not be loaded.
   * - ``MemoryError``
     - the library could not allocate the object.

In every case the object of the library is destroyed before the exception leaves ``green``, and the next call works as usual.
A NaN or Inf which a product returns during the iteration is not an exception of its own:
``green`` checks the two products of every iteration and stops with code 5 before that iteration is done,
so that ``x``, ``iterations``, ``residual`` and ``status`` are those of the iterations before
(``residual`` and ``status`` are ``None`` if it was the first one).
The library itself also reports code 5, when a number overflows inside an iteration with finite products;
``x`` can then contain NaN or Inf.

``komega.BiCGObject``
---------------------

.. code-block:: python

   with komega.BiCGObject(ndim, nl, z, itermax=0, threshold=1e-12) as s:
       v2 = rhs.astype(complex)
       v4 = v2.copy()
       while True:
           r_l = L.conj().T @ v2                       # projection of v2, length nl
           status = s.step(H @ v2, v2, Hdag @ v4, v4, r_l)
           if status[0] < 0:
               break
       x = s.x.copy()

One object is one calculation (``komega_bicg_solver_create`` ... ``komega_bicg_solver_destroy``).
Any number of objects can exist at the same time and be advanced in any order.

- ``BiCGObject(ndim, nl, z, ...)`` needs :math:`1 \le` ``nl`` :math:`\le` ``ndim``; ``z`` is copied.
- ``step(v12, v2, v14, v4, r_l)`` : one iteration, as ``komega_bicg_solver_step``.
  The vectors are contiguous ``complex128`` arrays (``ndim`` and ``nl`` elements; the first four writable); they are not copied:
  ``v2`` and ``v4`` hold the next vectors to multiply on return, and ``v12`` and ``v14`` are overwritten as work space.
  Other arrays raise ``ValueError``.
  It returns ``status`` (three integers, :ref:`usage`). Unlike ``green`` it does not look for NaN or Inf in the vectors;
  the library does what :ref:`usage` describes.
- ``x`` : the array of shape ``(nl, nz)`` which every step updates. It belongs to the object; copy it to keep it
  (it stays valid after ``close()``).
- ``residual()`` : the 2-norms of the residual vectors which the library has, or ``None`` when it has none
  (before the first iteration, or when the first one failed). After a step which failed,
  the values are not necessarily those of that step.
- ``iterations`` : number of iterations done.
- ``close()`` : releases the object of the library. The ``with`` statement calls it; an object which is only dropped is released
  when Python collects it. ``closed`` tells whether it was released.
  After it ``step()`` and ``residual()`` raise ``KomegaError`` and ``iterations`` is 0:
  read them inside the ``with`` block.
- ``itermax = 0`` (default): no limit and no history of the iterations. The restart routines of the library
  (``komega_bicg_solver_restart``, ``_getcoef``, ``_getvec``) are not available from Python in this version.

Limits
------

- **Serial only.** No communicator is passed. A library built with MPI can be used in a process which has not initialized MPI
  (it then works on one process); once MPI is initialized (for example by ``mpi4py``) the library refuses to create the object
  and ``KomegaError`` is raised. Support of MPI from Python is not decided.
- **Threads.** The products are Python functions and run under the global interpreter lock; ``green`` does not make
  them parallel. Different calculations may run in different Python threads, each with its own object;
  one object must not be used by two threads at once. BLAS inside NumPy and OpenMP inside the products work as usual.
- **Methods.** Only the shifted BiCG method has objects, so ``green`` always does the two products of that method,
  also for a Hermitian or a symmetric matrix. ``komega.solve`` gives access to the other three methods
  (one solve at a time).
- **Sizes.** ``ndim``, ``nl * nz`` and ``nl * itermax`` must fit in a C ``int``.
- **Cost.** Each iteration crosses from Python to the library once; its cost is negligible against a product
  for all but very small matrices.
