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
     - The calculation of the previous chapter, also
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

* ``libshiftk`` in ``PREFIX/lib`` and ``shiftk.h`` in ``PREFIX/include``,
* ``shiftk.py`` and ``komega.py`` (the loader of the :math:`K\omega` library
  which ``shiftk.py`` uses) in ``PREFIX/share/komega/python``,
* the C example in ``PREFIX/share/komega/example/c``,
* the samples in ``PREFIX/share/komega/sample``.

The module files (``.mod``) of the program are not installed:
the interface of the library is the C interface,
which Fortran programs can call through ``ISO_C_BINDING``.

Python command
--------------

Requirements: Python 3 and NumPy, and :math:`K\omega` built as shared libraries
(the default of ``configure``).

.. code-block:: bash

   $ cd app/sample/chain_complex
   $ python3 ../../../python/shiftk.py namelist.def

or, for an installed :math:`K\omega`,

.. code-block:: bash

   $ cp -r PREFIX/share/komega/sample/chain_complex . ; cd chain_complex
   $ python3 PREFIX/share/komega/python/shiftk.py namelist.def

This reads the input file of the previous chapter, prints the same messages
and writes the same files
(``output/dynamicalG.dat``, ``output/TriDiagComp.dat``, ``output/ResVec.dat0``,
``residual.dat``) as ``ShiftK.out namelist.def``; ``calctype = "restart"`` and
``"recalc"`` work in the same way.
The exit status is 0, or 1 after an error (one line with the reason is printed).

``libshiftk`` and ``libkomega`` are found without any setting in the build
tree and in the installed tree (``LD_LIBRARY_PATH`` is not needed for them).
The BLAS and LAPACK libraries which they use must be loadable as for any
program: from a standard place, or with ``KOMEGA_BLAS`` (and
``KOMEGA_LAPACK`` if LAPACK is a separate library) or ``LD_LIBRARY_PATH``.
Otherwise, or to choose another build, set

* ``SHIFTK_LIB``: the path of ``libshiftk.so`` (``.dylib`` on macOS).
  ``libkomega`` is taken from the corresponding place
  (the same directory, or ``src/.libs`` of the same build tree).
* ``KOMEGA_LIB``, ``KOMEGA_BLAS``, ``KOMEGA_LAPACK``: only if needed,
  as described in ``python/README.md``
  (e.g. ``KOMEGA_BLAS=/opt/OpenBLAS/lib/libopenblas.so`` when the BLAS library
  is not in a standard place; they are loaded before ``libshiftk``).

Green's function by the kernel polynomial method
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   $ python3 ../../../python/shiftk.py namelist.def --method kpm --nmom 400

     KPM : 400 moments in [-2.103499, 1.891581], kernel none
     output/dynamicalG_kpm.dat, output/kpm_moments.dat are written.

The Hamiltonian, the right hand side vector and the frequencies are those of
the input file. The Chebyshev moments
:math:`\mu_n = \langle i | T_n({\tilde H}) | i \rangle` are computed with
``nmom`` Hamiltonian-vector products at most, and the Green's function is
summed from them at all the frequencies
(``komega_kpm_*`` of the :math:`K\omega` library; see its manual).
The Hamiltonian must be Hermitian.

* ``output/dynamicalG_kpm.dat``: two comment lines, then one line per
  frequency with the four columns of ``dynamicalG.dat``
  (real and imaginary part of :math:`z`, real and imaginary part of
  :math:`G`), written with 10 digits.
* ``output/kpm_moments.dat``: a comment line with the interval
  (``emin``, ``emax``, ``margin``), a comment line, then
  :math:`n`, :math:`{\rm Re}\,\mu_n`, :math:`{\rm Im}\,\mu_n`.

.. list-table::
   :header-rows: 1
   :widths: 25 75

   * - Option
     - Meaning
   * - ``--nmom N``
     - Number of moments (default 200). The resolution in energy is about
       :math:`\pi (E_{\rm max}-E_{\rm min})/N`; it must be finer than the
       imaginary part of the frequencies.
   * - ``--kernel NAME``
     - ``none`` (default), ``jackson`` or ``lorentz``.
       Without a kernel the series converges for frequencies with a non-zero
       imaginary part when ``nmom`` is large enough; a kernel damps the
       oscillations of a truncated series but broadens the spectrum.
   * - ``--kparam X``
     - Parameter of the Lorentz kernel (default 4).
   * - ``--emin E``, ``--emax E``
     - Interval which contains the spectrum. Default: the smallest and the
       largest eigenvalue computed by the LOBPCG method, moved outwards by
       their residual norm. See the remarks below.
   * - ``--margin X``
     - The interval is widened by this fraction (default 0.01).

For the sample ``chain_complex`` (imaginary part 0.1), 400 moments without
kernel agree with ``dynamicalG.dat`` to its five digits;
with the Jackson kernel the peaks are visibly broadened.

An eigenvalue outside the interval spoils the result, so the interval is
checked and a calculation which fails the check ends with a message and a
non-zero exit status, without writing the files:

* Unless both ``--emin`` and ``--emax`` are given, the LOBPCG values must be
  converged (``maxloops`` of the input file limits the LOBPCG iteration too;
  one of the two options alone is not enough). If they are not, give both
  ``--emin`` and ``--emax``, or raise ``maxloops``
  (in the module: ``set_cg`` with a larger ``maxloops``, then ``kpm`` again).
* A given interval (widened by ``--margin``) which does not contain the
  LOBPCG values is an error. These values lie inside the spectrum, so that
  this test proves a too narrow interval but can not prove a sufficient one:
  if the LOBPCG values are not converged, a warning says that the interval
  could not be verified.
* The routine of the :math:`K\omega` library stops when the Chebyshev
  vectors grow, and a result which is not finite is an error.

Eigenvalues by the Sakurai-Sugiura method
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   $ python3 ../../../python/shiftk.py namelist.def --method ss --center -0.1 --radius 0.45

     Sakurai-Sugiura : 2 eigenvalue(s) in |z - (-0.100000)| < 0.450000 (rank 6)
            -0.3229837217   -5.342e-16   weight   2.016652e-01
             0.1466617401   -5.615e-16   weight   1.889223e-01
     output/ss_eig.dat is written.

The Green's function is computed with the shifted COCG/BiCG method at ``nq``
points on the circle :math:`|z - {\tt center}| = {\tt radius}` (one Krylov
subspace for all the points), and the eigenvalues inside the circle are
obtained from its moments (``komega_ss_eig`` of the :math:`K\omega` library).
The frequencies of the input file are used only for the default circle.
``maxloops`` and ``convfactor`` of the input file are used.

* ``output/ss_eig.dat``: three comment lines (circle, rank, convergence of
  the linear equations), then one line per eigenvalue: real and imaginary
  part of the eigenvalue, real and imaginary part of the weight
  :math:`|\langle \phi | i \rangle|^2`.

.. list-table::
   :header-rows: 1
   :widths: 25 75

   * - Option
     - Meaning
   * - ``--center E``, ``--radius R``
     - The circle (center on the real axis). Default: the interval
       [Re ``OmegaMin``, Re ``OmegaMax``] of the input file as its diameter.
   * - ``--nq N``
     - Number of quadrature points (default 32).
   * - ``--nmom N``
     - Number of moments (the same option as for ``kpm``; default 8 here);
       it must exceed the number of
       eigenvalues in and around the circle, and :math:`2 N \le` ``nq``.
   * - ``--tol X``
     - Cut-off of the singular values (default :math:`10^{-12}`).

Remarks:

* Only eigenvectors which overlap with the right hand side vector are found.
* An eigenvalue with a negligible weight (e.g. :math:`10^{-12}`) can be an
  artifact at the rounding-error level; it changes with ``nq`` or the circle.
* The accuracy falls with the number of eigenvalues inside the circle
  (see the remarks of ``komega_ss_eig`` in the manual of the library):
  use small circles. If the printed rank reaches ``nmom``, a warning is
  written; if the linear equations did not converge, the exit status is 3.

.. _shiftkrestart:

Example of restart and recalculation
------------------------------------

The sample ``app/sample/restart`` (a 12-dimensional complex Hamiltonian from
files) has three input files which differ in the namelists ``cg`` and ``dyn``:

.. list-table::
   :header-rows: 1
   :widths: 18 82

   * - File
     - Contents
   * - ``step1.def``
     - ``calctype = "normal"``, ``maxloops = 5``, ``outrestart = .TRUE.``:
       the iteration stops before the convergence and writes the restart files.
   * - ``step2.def``
     - ``calctype = "restart"``, ``maxloops = 120``, ``outrestart = .TRUE.``:
       continues from the saved residual vectors until the convergence
       and writes the restart files again.
   * - ``step3.def``
     - ``calctype = "recalc"`` with another frequency grid (61 points with
       the imaginary part 0.05): no Hamiltonian-vector product.

.. code-block:: bash

   $ cd app/sample/restart
   $ python3 ../../../python/shiftk.py step1.def     # or: ../../src/ShiftK.out step1.def
      ...
      Not Converged in iteration            5
   $ python3 ../../../python/shiftk.py step2.def
      ...
      Num. of Iteration (Previous Run) :            5
      ...
      Converged in iteration           12
   $ python3 ../../../python/shiftk.py step3.def
      ...
      Num. of Iteration (Previous Run) :           12

After the second step ``output/dynamicalG.dat`` is the same as that of an
uninterrupted run (``calctype = "normal"`` with ``maxloops = 120``), and after
the third step it contains the Green's function on the new grid.
The two front ends can be mixed between the steps: they read and write the
same restart files.

``"recalc"`` leaves the restart files as they are, so that it can be repeated
for other frequencies and a ``"restart"`` is still possible afterwards.
A recalculation is as accurate as the saved iterations:
after ``step1.def`` alone it would give the unconverged result.

Right hand side vector generated by the program
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

When the right hand side vector is generated by the program (``InVec = ""``,
or ``set_rhs_ground`` / ``shiftk_set_rhs_ground``), it is computed from random
numbers and is not the same vector in every run.
Therefore it is written to ``output/RHSVec.dat0`` together with the other
restart files (``outrestart = .TRUE.``), and ``calctype = "restart"`` reads it
back and continues with the vector of the saved run. The file has the format
of the file of ``InVec`` (:ref:`vec`, with 17 digits so that the same bits
are read back; one file per process with MPI,
``output/RHSVec.dat1`` ...). If it is missing the restart stops with an error
(code 4): restart files written by version 2.0.0 can not be used for a
restart with a generated vector.

.. note::

   ``maxloops`` is also the maximum number of iterations of the LOBPCG method.
   If a run is interrupted by a small ``maxloops`` (as in ``step1.def`` above),
   its vector is not the converged ground state. The restart then continues
   consistently with that saved vector, and the result is the Green's function
   of that vector. (Before version 3.0.0 the vector was computed again in the
   restart, with the new ``maxloops``, and the result was that of neither
   vector, without any message.)

Python module
-------------

.. code-block:: python

   import numpy as np
   import shiftk       # add python/ (installed: PREFIX/share/komega/python) to PYTHONPATH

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
       a run which did not converge is not an error.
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
       checked as described above (``RuntimeError`` / ``ValueError``);
       ``check=False`` with ``emin`` and ``emax`` skips the check.
   * - ``ss(center, radius, nq=32, nmom=8, tol=1e-12)``
     - Eigenvalues in a circle by the Sakurai-Sugiura method.

An error of the library raises ``shiftk.ShiftKError``; its attribute ``code``
is the error code of :ref:`shiftkapi`. The library can be used again after
``finalize()``.

.. _shiftkc:

Calling the library from C
--------------------------

``example/c/shiftk_green.c`` computes the Green's function of a spin chain at
five frequencies and compares it with a direct solution.
The Hamiltonian is set by its parameters, and the vector is given as an array:

.. literalinclude:: ../../../example/c/shiftk_green.c
   :language: c
   :start-after: [setup]
   :end-before: [setup-end]

Every function returns 0 or an error code; ``check`` of the example stops at
the first error. All the arguments are passed by reference.
The Green's function at all the frequencies is obtained by one call:

.. literalinclude:: ../../../example/c/shiftk_green.c
   :language: c
   :start-after: [green]
   :end-before: [green-end]

For the comparison the example gets the matrix by applying the Hamiltonian of
the library to the unit vectors (``shiftk_ham_prod``), and ends the
calculation with ``shiftk_finalize``:

.. literalinclude:: ../../../example/c/shiftk_green.c
   :language: c
   :start-after: [check]
   :end-before: [check-end]

Compile the program with the C compiler and link it with the Fortran compiler
which built the library (it adds the Fortran run-time libraries):

.. code-block:: bash

   $ cc -O2 -IPREFIX/include -c shiftk_green.c
   $ gfortran -fopenmp -o shiftk_green shiftk_green.o \
       -LPREFIX/lib -lshiftk -lkomega -llapack -lblas -lm
   $ LD_LIBRARY_PATH=PREFIX/lib:$LD_LIBRARY_PATH ./shiftk_green
   # dimension 64, BiCG, 43 iterations
   ...
   max |G - G_direct| = 2.943e-11

``PREFIX/lib`` must be in ``LD_LIBRARY_PATH`` at run time as above
(or link with ``-Wl,-rpath,PREFIX/lib``) unless it is a system directory.
The ``Makefile`` in ``PREFIX/share/komega/example/c`` does both steps:
copy that directory to a writable place and type
``make KOMEGA=PREFIX BLAS_LIBS=... LAPACK_LIBS=... run_shiftk``
(``shiftk_green`` instead of ``run_shiftk`` only builds);
``make check`` in the build directory of the library also builds and runs this example.
The header can be included from C++ as well.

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
``status[0]`` is the number of iterations.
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
