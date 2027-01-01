.. _shiftkpython:

ShiftK from Python (shiftk.py)
------------------------------

Requirements: Python 3 and NumPy, and :math:`K\omega` built as shared libraries
(the default of ``configure``).

.. code-block:: bash

   $ cd app/sample/chain_complex
   $ python3 ../../../python/shiftk.py namelist.def

or, for an installed :math:`K\omega`
(``install_dir`` stands for the absolute path of the installation prefix),

.. code-block:: bash

   $ cp -r install_dir/share/komega/sample/chain_complex . ; cd chain_complex
   $ python3 install_dir/share/komega/python/shiftk.py namelist.def

This reads the input file of ``ShiftK.out`` (:ref:`fileformat`), prints the same messages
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
(``komega_kpm_*`` of the :math:`K\omega` library; see :ref:`kpm`).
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
  (see the remarks of ``komega_ss_eig`` in :ref:`ss`):
  use small circles. If the printed rank reaches ``nmom``, a warning is
  written; if the linear equations did not converge, the exit status is 3
  (``output/ss_eig.dat`` is still written then, with ``NOT converged`` in its
  second line: do not use these eigenvalues).

