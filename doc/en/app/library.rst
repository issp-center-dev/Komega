.. _shiftklib:

Library and Python front end
============================

Structure
---------

The computational part of this program is a Fortran library, ``libshiftk``:
the Hamiltonian-vector product (from a file or for the spin chain, without
storing the matrix), the ground state by the LOBPCG method, the shifted
COCG/BiCG iteration with the :math:`K\omega` library, and the restart files.
There are three ways to use it.

.. list-table::
   :header-rows: 1
   :widths: 22 78

   * - Front end
     - Use it for
   * - ``ShiftK.out``
     - The calculation of :ref:`shiftkflow`, also
       **in parallel with MPI**.
   * - ``python3 shiftk.py``
     - The same calculation with the same input file and the same output
       files (one process), and **methods ShiftK.out does not have**:
       the Green's function by the kernel polynomial method and
       eigenvalues by the Sakurai-Sugiura method.
       The functions are also available as a Python module (``import shiftk``).
   * - C interface ``shiftk.h``
     - Calling the library from your own C, C++ or Fortran program
       (also from an MPI program: see :ref:`shiftklimits`).

``ShiftK.out`` itself is a main program of a few lines which calls the
library, so that the three front ends execute the same code.
``make install`` installs
(``install_dir`` stands for the installation prefix, see :ref:`install`)

* ``libshiftk`` in ``install_dir/lib`` and ``shiftk.h`` in ``install_dir/include``,
* ``shiftk.py`` and ``komega.py`` (the loader of the :math:`K\omega` library
  which ``shiftk.py`` uses) in ``install_dir/share/komega/python``,
* the C example in ``install_dir/share/komega/example/c``,
* the samples in ``install_dir/share/komega/sample``.

The module files (``.mod``) of the program are not installed:
the interface of the library is the C interface,
which Fortran programs can call through ``ISO_C_BINDING``.

Walk-throughs are in the tutorials: the Python command (:ref:`shiftkpython`),
restart and recalculation (:ref:`shiftkrestart`) and the C example (:ref:`shiftkc`).

Python module
-------------

.. code-block:: python

   import numpy as np
   import shiftk       # add python/ (installed: install_dir/share/komega/python) to PYTHONPATH

   with shiftk.session(logfile="shiftk.log"):       # init ... finalize
       shiftk.set_ham_chain(nsite=8, Jx=1.0, Jy=1.0, Jz=1.0, Dz=0.0)
       shiftk.set_cg(maxloops=300, convfactor=10)
       shiftk.set_rhs_ground()                      # LOBPCG, as ShiftK.out
       print(shiftk.info())                         # ndim=256, bicg=False, ...
       er = shiftk.energy_range()                   # er.emin = -3.651..., er.emax = 2.0

       z = np.linspace(-2.0, 6.0, 5) + 0.1j
       res = shiftk.green(z)                        # shifted COCG
       print(res.converged, res.iterations, res.g)

       kpm = shiftk.kpm(z, nmom=1000)               # same G by the KPM
       print(abs(kpm.g - res.g).max())              # about 1e-13

       eig, lin = shiftk.ss(center=-3.0, radius=0.5)
       print(eig.eig, eig.weight, lin.converged)    # -3.1284..., 0.0973...

The messages of the library go to the file given to ``init`` / ``session``,
or to the standard output if it is empty.

.. list-table::
   :header-rows: 1
   :widths: 38 62

   * - Function
     - Meaning
   * - ``run(namelist)``
     - The whole calculation of ``ShiftK.out namelist``.
   * - ``init(logfile="")``, ``finalize()``, ``session(logfile="")``
     - Start and end of a calculation; ``session`` is a context manager
       for both.
   * - ``setup(namelist)``, ``solve()``
     - ``run`` in two steps: after ``setup`` the Hamiltonian, the vector and
       the frequencies of the input file are set (``get_z()``,
       ``get_rhs()``, ``ham_prod`` ...); ``solve`` computes and writes the
       files.
   * - ``set_ham_file(filename)``, ``set_ham_chain(nsite, Jx, Jy, Jz, Dz)``
     - The Hamiltonian from a file (:ref:`ham`), or the spin chain of
       the namelist ``ham``.
   * - ``set_cg(maxloops=0, convfactor=8)``
     - The namelist ``cg`` (0: the dimension). May be called again.
       ``maxloops`` :math:`\ge 0`, :math:`0 \le` ``convfactor`` :math:`\le 300`.
   * - ``set_rhs_file(filename)``, ``set_rhs_ground()``, ``set_rhs(vec)``
     - The right hand side vector from a file (:ref:`vec`), as
       ``ShiftK.out`` generates it without ``InVec``, or from an array.
   * - ``green(z, mode="normal", outrestart=False)``
     - :math:`G(z)` for an array of complex frequencies. ``mode`` is the
       ``calctype``; ``outrestart`` writes the restart files in ``output/``.
       Returns ``(g, status, iterations, converged)``;
       a run which did not converge is not an error
       (``converged`` is ``False``, also when ``maxloops`` was reached).
       With ``mode="restart"``, ``maxloops`` counts the saved iterations too
       (see ``shiftk_green`` below).
       ``converged`` is ``None`` for ``mode="recalc"``, which does not iterate.
   * - ``ham_prod(vec)``
     - The product :math:`{\hat H}{\boldsymbol v}`.
   * - ``energy_range()``
     - ``(emin, emax, residual, converged)``: the smallest and the largest
       eigenvalue (LOBPCG), the larger of their residual norms, and whether
       it is below the threshold of ``set_cg``.
   * - ``info()``, ``get_rhs()``, ``get_z()``
     - Dimension, method and parameters; copies of the vector and of the
       frequencies of the input file.
   * - ``kpm(z, nmom=200, kernel="none", ...)``
     - Green's function by the kernel polynomial method. The interval is
       checked as described in :ref:`shiftkpython` (``RuntimeError`` / ``ValueError``);
       ``check=False`` with ``emin`` and ``emax`` skips the check.
   * - ``ss(center, radius, nq=32, nmom=8, tol=1e-12)``
     - Eigenvalues in a circle by the Sakurai-Sugiura method.

An error of the library raises ``shiftk.ShiftKError``; its attribute ``code``
is the error code of :ref:`shiftkapi`. The library can be used again after
``finalize()``.

.. _shiftkapi:

Reference of the C interface
----------------------------

Declared in ``shiftk.h``. All the functions return an ``int``, 0 or one of the
following codes; all the arguments are pointers; strings are null-terminated
and at most 255 characters long.

.. list-table::
   :header-rows: 1
   :widths: 8 30 62

   * - Code
     - Name
     - Meaning
   * - 0
     - ``SHIFTK_OK``
     - No error.
   * - 1
     - ``SHIFTK_ERR_INPUT``
     - The input file (namelists) can not be opened or read.
   * - 2
     - ``SHIFTK_ERR_HAM``
     - The file of the Hamiltonian can not be opened or read,
       the matrix is not square, or an index is out of range.
   * - 3
     - ``SHIFTK_ERR_VEC``
     - The file of the vector can not be opened or read,
       or its dimension is not that of the Hamiltonian.
   * - 4
     - ``SHIFTK_ERR_RESTART``
     - The restart files in ``output/`` can not be opened or read,
       or their dimension is wrong (also ``RHSVec.dat*`` for a generated
       right hand side vector).
   * - 5
     - ``SHIFTK_ERR_ARG``
     - Invalid argument or parameter
       (``calctype``, number of frequencies, number of sites ...).
   * - 6
     - ``SHIFTK_ERR_STATE``
     - Wrong order of the calls (see below).
   * - 7
     - ``SHIFTK_ERR_NPROC``
     - Not available with this number of processes.
   * - 8
     - ``SHIFTK_ERR_OUTPUT``
     - An output file can not be opened or written
       (also a full disk; the output files must be regular files).
   * - 9
     - ``SHIFTK_ERR_MEMORY``
     - The memory can not be allocated
       (not for the allocations inside ``libkomega``: see :ref:`shiftklimits`).

Order of the calls: ``shiftk_init`` → Hamiltonian
(``shiftk_set_ham_file`` or ``shiftk_set_ham_chain``, once) →
optionally ``shiftk_set_cg`` → right hand side vector
(``shiftk_set_rhs*``, may be repeated) → ``shiftk_green`` (any number of
times) → ``shiftk_finalize``.
``shiftk_setup`` replaces the steps between ``shiftk_init`` and
``shiftk_green``. A second ``shiftk_init`` (or ``shiftk_run``) before
``shiftk_finalize`` returns ``SHIFTK_ERR_STATE``: the state is kept in the
library, so that there is one calculation at a time in a process, and the
functions must not be called from several threads.
After an error, call ``shiftk_finalize`` and start again.

.. code-block:: c

   int shiftk_run(const char *namelist);

The whole calculation of ``ShiftK.out namelist`` (it must not be called
between ``shiftk_init`` and ``shiftk_finalize``).

.. code-block:: c

   int shiftk_init(const char *logfile);
   int shiftk_finalize(void);

Start and end of a calculation. The messages are written to ``logfile``, or
to the standard output if it is an empty string.
``shiftk_finalize`` releases the memory and always returns 0.

.. code-block:: c

   int shiftk_setup(const char *namelist);
   int shiftk_solve(void);

``shiftk_setup`` reads an input file (:ref:`modpara`) and sets the
Hamiltonian, the right hand side vector and the parameters; it must be called
just after ``shiftk_init``.
``shiftk_solve`` computes the Green's function at the frequencies of the
input file and writes the files of ``ShiftK.out``.

.. code-block:: c

   int shiftk_set_ham_file(const char *filename);
   int shiftk_set_ham_chain(const int *nsite, const double *Jx, const double *Jy,
                            const double *Jz, const double *Dz);
   int shiftk_set_cg(const int *maxloops, const int *convfactor);

The Hamiltonian from a file (:ref:`ham`) or the spin chain of the namelist
``ham`` (:ref:`spin`; the dimension is :math:`2^{\tt nsite}`, ``nsite`` from
1 to 30 in a serial calculation).
``shiftk_set_cg`` sets the maximum number of iterations
(``maxloops`` :math:`\le 0`: the dimension) and the threshold
:math:`10^{-{\tt convfactor}}` (:math:`0 \le` ``convfactor`` :math:`\le 300`);
without it they are the dimension and
:math:`10^{-8}`. They are also used by the LOBPCG method.

.. code-block:: c

   int shiftk_set_rhs_file(const char *filename);
   int shiftk_set_rhs_ground(void);
   int shiftk_set_rhs(const double _Complex *vec);

The right hand side vector from a file (:ref:`vec`), as ``ShiftK.out``
generates it without ``InVec`` (ground state by the LOBPCG method), or from an
array of the dimension of the Hamiltonian.

.. code-block:: c

   int shiftk_green(const int *nz, const double _Complex *z, const int *mode,
                    const int *outrestart, double _Complex *g, int *status);

The Green's function at ``nz`` frequencies ``z`` → ``g[nz]``.
``mode``: ``SHIFTK_NORMAL`` (0), ``SHIFTK_RESTART`` (1) or ``SHIFTK_RECALC``
(2), the ``calctype`` of the input file. If ``outrestart`` is not 0, the
restart files are written in ``output/`` (modes 0 and 1; with the vector of
``shiftk_set_rhs_ground`` also ``RHSVec.dat*``, which mode 1 reads back).
``status[3]`` is the status of the :math:`K\omega` library:
``status[1]`` is 0 when the iteration converged, and the absolute value of
``status[0]`` is the number of iterations (with ``SHIFTK_RESTART``, those of
the saved run included; ``maxloops`` limits this sum).
When ``maxloops`` is reached without convergence, ``status[1]`` is 1,
whether the restart files are written or not.
``SHIFTK_RESTART`` of a saved run which had converged, or which had already
done ``maxloops`` iterations or more, does no iteration, returns the status of the
saved iterations and leaves the restart files as they are.
**A calculation which did not converge returns 0**: check ``status[1]``.
With ``SHIFTK_RECALC`` there is no iteration and ``status`` tells nothing
about the convergence: the result is as accurate as the saved iterations.
No other file is written. The frequencies of ``shiftk_setup`` are kept.

.. code-block:: c

   int shiftk_ham_prod(const double _Complex *in, double _Complex *out);
   int shiftk_energy_range(double *e_min, double *e_max, double *res,
                           int *converged);

The product ``out`` :math:`= {\hat H}` ``in``, and the smallest and the
largest eigenvalue by the LOBPCG method. They are Rayleigh quotients, i.e.
inside the true interval: ``e_min`` is not below and ``e_max`` is not above
the true values (far inside when they are not converged).
Converged values are kept; they are computed again after ``shiftk_set_cg``,
and at every call as long as they are not converged.
``res`` is the larger residual norm :math:`|{\hat H}{\boldsymbol x} - e {\boldsymbol x}|`
of the two, and ``converged`` is 1 if it is below the threshold of
``shiftk_set_cg`` and 0 otherwise (the iteration is limited by ``maxloops``):
do not use values which are not converged as the bounds of the spectrum.

.. code-block:: c

   int shiftk_get_info(int *ndim, int *lbicg, int *nomega, int *maxloops,
                       double *threshold);
   int shiftk_get_rhs(double _Complex *vec);
   int shiftk_get_z(double _Complex *z);

The dimension, the method (1: BiCG, 0: COCG), the number of frequencies of
the input file (0 without ``shiftk_setup`` and after ``shiftk_solve``) and
the parameters of the iteration (0 if not set yet);
copies of the right hand side vector (``vec[ndim]``) and of the frequencies of
the input file (``z[nomega]``).

.. _shiftklimits:

Limits
------

* **MPI.** The library uses ``MPI_COMM_WORLD`` if the calling program has
  called ``MPI_Init`` before ``shiftk_init`` or ``shiftk_run``
  (``ShiftK.out`` does), and runs serially otherwise; it never calls
  ``MPI_Init`` itself. The Python front end is therefore serial, also with a
  library built with MPI (the MPI shared library must then be loadable).
  In a parallel calculation an error aborts the job (``MPI_Abort``) instead of
  returning a code, the vectors are the local parts of each process, and the
  conditions of ``ShiftK.out`` hold (spin chain only, number of processes
  :math:`2^n`). Every process must make the same calls;
  the default of ``maxloops`` is the dimension of one process, so give it.
  ``make check`` of an MPI build tests this use (``test/test_shiftk_mpi.c``).
* **Memory.** An allocation of ``libshiftk`` which fails is the error code 9.
  The allocations inside ``libkomega`` (the vectors of the solver and, with
  ``outrestart``, the storage of ``maxloops`` iterations) have no status:
  if the memory runs out there, the process ends, also the Python
  interpreter. ``libshiftk`` first tries to allocate the same amount, which
  catches sizes that are plainly impossible, but this is not a guarantee.
* One calculation at a time in a process, and no thread safety (see above).
* The messages of the library are written by Fortran. When the standard output
  is redirected to a file, their order relative to the output of the calling
  C or Python program is kept only if that program flushes its own output
  before each call (``shiftk.py`` does), or use the log file of ``shiftk_init``.
* The files are read and written in the current directory (``output/``,
  ``residual.dat``), as by ``ShiftK.out``. After writing, every file is
  checked (size and last line), because a full disk is not reported
  otherwise; an output file must therefore be a regular file
  (not a link to ``/dev/null``).
* The kernel polynomial and Sakurai-Sugiura options have the limits of the
  routines of the :math:`K\omega` library which they call; the products
  are done through Python, one call per product.
