.. _kpm:

Kernel polynomial method (libkomega)
------------------------------------

The following routines compute the Chebyshev moments

.. math::

   \mu_n^{(a)} = \langle {\boldsymbol l}_a | T_n({\tilde H}) | {\boldsymbol r} \rangle ,
   \qquad {\tilde H} = \frac{{\hat H} - b}{a}

of a Hermitian matrix :math:`{\hat H}` and reconstruct the spectral function
:math:`\langle {\boldsymbol l}_a | \delta(E - {\hat H}) | {\boldsymbol r} \rangle`
and the Green's function
:math:`\langle {\boldsymbol l}_a | (z - {\hat H})^{-1} | {\boldsymbol r} \rangle` from them
(see :ref:`kpmalgorithm`).
They are in ``libkomega`` and need only BLAS.
The Fortran module is ``komega_kpm``; the prototypes for C/C++ are in ``komega.h``.

The energy is scaled with

.. math::

   a = \frac{(E_{\rm max} - E_{\rm min}) (1 + \epsilon)}{2}, \qquad
   b = \frac{E_{\rm max} + E_{\rm min}}{2},

where ``emin``, ``emax`` and ``margin`` (:math:`\epsilon \ge 0`) are given by the user.
**All the eigenvalues of** :math:`{\hat H}` **must be in** ``[emin, emax]``.
Safe bounds can be obtained, for example, from the Gershgorin circles,
or from the extreme Ritz values of a Lanczos run widened generously
(the Ritz values themselves lie inside the spectrum).
They need not be tight, but the energy resolution is proportional to :math:`a`.
The library cannot verify them (see the remarks at the end of this section).

``komega_kpm_init``, ``komega_kpm_update`` and ``komega_kpm_finalize`` compute the moments
by reverse communication, as the solvers do.
Their state is separate from that of the solvers:
they can be used while a solver is active (between its ``*_init`` and ``*_finalize``),
but only one set of moments can be computed at a time
(per thread if the library is built with ``--enable-threadsafe``).
``komega_kpm_dos`` and ``komega_kpm_green`` keep no state and do not communicate:
the moments can be stored and used later, at any energies and with any kernel.

The vectors are ``COMPLEX(8)``. A real symmetric matrix is treated with complex vectors.

In an MPI program ``komega_kpm_init``, ``komega_kpm_update`` and ``komega_kpm_finalize``
are collective: all the processes of the communicator must call them in the same order,
as they do for the solvers. The library does not detect a process which calls another sequence
(for example one which alone calls ``komega_kpm_finalize`` and then ``komega_kpm_update``:
it returns ``status(2) = 4`` while the others wait for it in a reduction).

The procedure is as follows.

.. code-block:: fortran

   v2(1:ndim) = r(1:ndim)                 ! the right-hand side
   CALL komega_kpm_init(ndim, nl, nmom, emin, emax, margin, idouble, v2, status)
   IF(status(1) < 0) STOP "invalid argument"
   DO
      v_l(1:nl) = [ projection of v2 ]     ! not with idouble = 1
      v12(1:ndim) = [ H v2 ]               ! not needed at the last call with idouble = 0
      CALL komega_kpm_update(v12, v2, v_l, mu, status)
      IF(status(1) < 0) EXIT
   END DO
   CALL komega_kpm_finalize()
   IF(status(2) /= 0) STOP "failed"
   CALL komega_kpm_dos(nl, nmom, mu, emin, emax, margin, kernel, kparam, ne, e, dos, istat)

komega_kpm_init
~~~~~~~~~~~~~~~

Syntax

   Fortran

   .. code-block:: fortran

       CALL komega_kpm_init(ndim, nl, nmom, emin, emax, margin, idouble, v2, status)
       CALL komega_kpm_init(ndim, nl, nmom, emin, emax, margin, idouble, v2, status, comm)

   C/C++

   .. code-block:: c

       komega_kpm_init(&ndim, &nl, &nmom, &emin, &emax, &margin, &idouble, v2, status, &comm);

Parameters

   .. code-block:: fortran

      INTEGER,INTENT(IN) :: ndim
   ..

      The dimension of the vectors (on this process in an MPI program). ``ndim >= 0``.

   .. code-block:: fortran

      INTEGER,INTENT(IN) :: nl
   ..

      The number of the vectors :math:`{\boldsymbol l}_a`. ``nl >= 1``.

   .. code-block:: fortran

      INTEGER,INTENT(IN) :: nmom
   ..

      The number of the moments, :math:`n = 0, \ldots,` ``nmom-1``. ``nmom >= 1``.
      The energy resolution is proportional to ``1/nmom`` (see ``komega_kpm_dos``).

   .. code-block:: fortran

      REAL(8),INTENT(IN) :: emin, emax, margin
   ..

      The interval which contains all the eigenvalues, and the relative margin
      :math:`\epsilon` (e.g. ``0.01``), which keeps them away from the ends
      of the scaled interval where the reconstruction is singular.
      ``emin < emax`` and ``margin >= 0``.

   .. code-block:: fortran

      INTEGER,INTENT(IN) :: idouble
   ..

      ``0``: one moment for each call of ``komega_kpm_update``
      (``nmom`` calls, ``nmom-1`` matrix-vector products).

      ``1``: for :math:`{\boldsymbol l} = {\boldsymbol r}` only
      (``nl`` must be 1 and ``nmom`` even). Two moments are obtained for each call,
      from the inner products of the Chebyshev vectors
      (``nmom/2`` calls and matrix-vector products). ``v_l`` is not used.

   .. code-block:: fortran

      COMPLEX(8),INTENT(INOUT) :: v2(ndim)
   ..

      On entry, the right-hand side :math:`{\boldsymbol r}`.
      On exit, :math:`{\boldsymbol r} / 2^k`, where :math:`k` is the binary exponent
      of the largest element of :math:`{\boldsymbol r}`
      (the largest of the absolute values of the real and imaginary parts, over all the processes),
      so that the largest element is in :math:`[1/2, 1)`.
      The vector is normalized here, before the caller computes the first product
      :math:`{\hat H}` ``v2``.
      The exponent is kept and the moments stored in ``mu`` are those of :math:`{\boldsymbol r}` itself.

      What this guarantees: the squared norm and the inner products of the vectors which the library computes
      neither overflow nor underflow because of the overall scale of :math:`{\boldsymbol r}`,
      and the scaling itself is exact, i.e. no element of :math:`{\boldsymbol r}` is rounded or lost by it.
      For the latter, a smaller :math:`k \ge 0` is taken if the division would bring
      the smallest nonzero element below :math:`2^{53}` times the smallest normal number
      (:math:`2.2 \times 10^{-308}`); this happens only if the largest element exceeds 1
      and the elements span more than about 290 decades.
      The largest element is then above 1, and if the elements span so many decades
      that the squared norm overflows, ``komega_kpm_update`` returns ``status(2) = 3`` at its first call
      and no moment is stored.

      What it does not guarantee: anything about the products :math:`{\hat H}` ``v2`` and
      the projections ``v_l``, which are computed by the caller.
      If elements of the matrix, of the vectors :math:`{\boldsymbol l}_a` or of the returned ``v2``
      differ by hundreds of decades, these can overflow or lose small terms by underflow,
      and the library cannot notice the latter.
      Give this vector, as it is returned, to the first call of ``komega_kpm_update``.
      It is not changed if the routine fails.

   .. code-block:: fortran

      INTEGER,INTENT(OUT) :: status(3)
   ..

      ``status(1)``: ``0`` for success, ``-1`` for a failure.

      ``status(2)``: ``0`` for success, ``1`` if an argument is invalid
      or if ``nl``, ``nmom``, ``emin``, ``emax``, ``margin`` or ``idouble`` is not the same on all the processes,
      ``3`` if ``v2`` contains NaN or Inf,
      ``4`` if ``komega_kpm_init`` has been called already
      without ``komega_kpm_finalize`` (the computation in progress is not disturbed).
      Each of these is decided for all the processes together:
      if it holds on any of them, all of them return the same value and none is initialized.

      ``status(3)``: ``0``.

   .. code-block:: fortran

      INTEGER,INTENT(IN),OPTIONAL :: comm
   ..

      Optional argument. The MPI communicator over which the inner products are summed,
      as for the solvers (for C/C++: a pointer to the Fortran handle, or ``NULL`` for no MPI).
      Only ``ndim`` and the local part of the vectors may differ between the processes:
      ``nl``, ``nmom``, ``emin``, ``emax``, ``margin`` and ``idouble`` must be the same on all of them
      (``status(2) = 1`` on all the processes otherwise), and so must the communicator, which cannot be checked.

komega_kpm_update
~~~~~~~~~~~~~~~~~

Syntax

   Fortran

   .. code-block:: fortran

       CALL komega_kpm_update(v12, v2, v_l, mu, status)

   C/C++

   .. code-block:: c

       komega_kpm_update(v12, v2, v_l, mu, status);

Parameters

   .. code-block:: fortran

      COMPLEX(8),INTENT(IN) :: v12(ndim)
   ..

      The product of :math:`{\hat H}` and ``v2``.
      It is not referenced at the last call with ``idouble = 0``
      (the call which stores the last moment), so that this product can be skipped.

   .. code-block:: fortran

      COMPLEX(8),INTENT(INOUT) :: v2(ndim)
   ..

      On entry of the first call, the vector returned by ``komega_kpm_init``;
      afterwards the vector returned by the previous call.
      On exit, the next vector to be multiplied by :math:`{\hat H}`.
      The vectors are the Chebyshev vectors of :math:`{\boldsymbol r} / 2^k`
      (see ``komega_kpm_init``).

   .. code-block:: fortran

      COMPLEX(8),INTENT(IN) :: v_l(nl)
   ..

      ``v_l(a)`` :math:`= {\boldsymbol l}_a^\dagger` ``v2`` for ``v2`` as it is on entry
      (summed over the processes in an MPI program);
      the library multiplies it by :math:`2^k`.
      Not referenced with ``idouble = 1``.

   .. code-block:: fortran

      COMPLEX(8),INTENT(INOUT) :: mu(nl,nmom)
   ..

      The moments: ``mu(a,n+1)`` :math:`= \mu_n^{(a)}`
      (in C/C++, ``mu[a + nl*n]``).
      The same array must be given to all the calls.
      One column is stored by each call (two with ``idouble = 1``).

   .. code-block:: fortran

      INTEGER,INTENT(OUT) :: status(3)
   ..

      ``status(1)``: the number of the calls so far.
      It is negative when the loop must be left:
      all the moments have been stored, or a failure occurred.

      ``status(2)``: ``0`` for success.
      ``2``: the norm of a Chebyshev vector exceeds that of :math:`{\boldsymbol r}`,
      i.e. :math:`{\hat H}` has an eigenvalue outside ``[emin, emax]``
      (or it is not Hermitian).
      ``3``: NaN or Inf appeared in the vectors, in ``v_l`` or in a moment
      (also if a moment overflows).
      ``4``: called before ``komega_kpm_init`` or after the end
      (decided by each process for itself; see the note on the collective calls above).

      ``status(3)``: the number of the moments stored in ``mu`` so far.
      Also after a failure the first ``status(3)`` columns of ``mu`` have been written and are finite
      (the other columns are not defined).
      After ``status(2) = 2``, however, they must not be trusted:
      the eigenvalue outside the interval can have spoiled them
      before the norm exceeded that of :math:`{\boldsymbol r}` (see the remarks at the end of this section).

      In an MPI program the status is the same on all the processes
      if they call the routines in the same order.

komega_kpm_finalize
~~~~~~~~~~~~~~~~~~~

Releases the work vector (one vector of ``ndim`` elements) allocated by ``komega_kpm_init``.
It can be called at any time, also after a failure.

Syntax

   Fortran

   .. code-block:: fortran

       CALL komega_kpm_finalize()

   C/C++

   .. code-block:: c

       komega_kpm_finalize();

komega_kpm_dos
~~~~~~~~~~~~~~

Syntax

   Fortran

   .. code-block:: fortran

       CALL komega_kpm_dos(nl, nmom, mu, emin, emax, margin, kernel, kparam, ne, e, dos, status)

   C/C++

   .. code-block:: c

       komega_kpm_dos(&nl, &nmom, mu, &emin, &emax, &margin, &kernel, &kparam, &ne, e, dos, &status);

Parameters

   .. code-block:: fortran

      INTEGER,INTENT(IN) :: nl, nmom
      COMPLEX(8),INTENT(IN) :: mu(nl,nmom)
   ..

      The moments computed by ``komega_kpm_update``.
      A smaller ``nmom`` than that of the computation can be given
      (the first ``nmom`` columns are used), with a lower resolution.

   .. code-block:: fortran

      REAL(8),INTENT(IN) :: emin, emax, margin
   ..

      The values given to ``komega_kpm_init``.

   .. code-block:: fortran

      INTEGER,INTENT(IN) :: kernel
      REAL(8),INTENT(IN) :: kparam
   ..

      The kernel, i.e. the factors :math:`g_n` which damp the moments
      (:math:`N =` ``nmom``).

      ``0``: none (:math:`g_n = 1`). The truncated series oscillates around the peaks
      and is not positive.

      ``1``: Jackson kernel. The result is non-negative for
      :math:`{\boldsymbol l} = {\boldsymbol r}`, and an eigenvalue appears as a peak
      close to a Gaussian of the width
      :math:`\sigma \approx (\pi a / N) \sqrt{1 - x^2}` (:math:`\pi a / N` at the center of the interval;
      :math:`x = (E - b) / a`). ``kparam`` is not used.

      ``2``: Lorentz kernel with :math:`\lambda =` ``kparam`` :math:`> 0` (e.g. ``4``).
      An eigenvalue appears as a peak close to a Lorentzian of the half width
      :math:`\lambda a \sqrt{1 - x^2} / N`.
      Any positive finite :math:`\lambda` is accepted;
      for :math:`\lambda \to 0` the factors tend to :math:`g_n = 1 - n / N` (the Fejér kernel).

   .. code-block:: fortran

      INTEGER,INTENT(IN) :: ne
      REAL(8),INTENT(IN) :: e(ne)
   ..

      The energies. ``ne >= 0``.

   .. code-block:: fortran

      COMPLEX(8),INTENT(OUT) :: dos(nl,ne)
   ..

      ``dos(a,i)`` :math:`\approx \langle {\boldsymbol l}_a | \delta(` ``e(i)`` :math:`- {\hat H}) | {\boldsymbol r} \rangle`
      (in C/C++, ``dos[a + nl*i]``).
      It is real for :math:`{\boldsymbol l}_a = {\boldsymbol r}`, up to the rounding error.
      It is ``0`` for the energies which are not inside the scaled interval
      :math:`(b - a, b + a)`.

   .. code-block:: fortran

      INTEGER,INTENT(OUT) :: status
   ..

      ``0`` for success, ``1`` if an argument is invalid (``dos`` is not referenced),
      ``3`` if NaN or Inf is in ``mu``, in ``e``, or in the result (overflow).

komega_kpm_green
~~~~~~~~~~~~~~~~

Syntax

   Fortran

   .. code-block:: fortran

       CALL komega_kpm_green(nl, nmom, mu, emin, emax, margin, kernel, kparam, nz, z, g, status)

   C/C++

   .. code-block:: c

       komega_kpm_green(&nl, &nmom, mu, &emin, &emax, &margin, &kernel, &kparam, &nz, z, g, &status);

Parameters

   ``nl``, ``nmom``, ``mu``, ``emin``, ``emax``, ``margin``, ``kernel`` and ``kparam``
   are the same as those of ``komega_kpm_dos``.

   .. code-block:: fortran

      INTEGER,INTENT(IN) :: nz
      COMPLEX(8),INTENT(IN) :: z(nz)
   ..

      The complex energies. ``nz >= 0``.

   .. code-block:: fortran

      COMPLEX(8),INTENT(OUT) :: g(nl,nz)
   ..

      ``g(a,i)`` :math:`\approx \langle {\boldsymbol l}_a | (` ``z(i)`` :math:`- {\hat H})^{-1} | {\boldsymbol r} \rangle`
      (in C/C++, ``g[a + nl*i]``).
      Away from the interval ``[emin, emax]`` the series converges geometrically
      and no kernel is needed (``kernel = 0``).
      For a real ``z(i)`` inside the scaled interval :math:`(b - a, b + a)`
      the retarded value (:math:`z + i0`) is returned;
      for a complex ``z(i)`` the branch is that of the sign of its imaginary part, however small
      (for :math:`{\rm Im}\, z < 0` next to the interval the advanced value);
      there a kernel is needed as for ``komega_kpm_dos``,
      and for real moments :math:`-{\rm Im}\, g / \pi` is the result of ``komega_kpm_dos``.

   .. code-block:: fortran

      INTEGER,INTENT(OUT) :: status
   ..

      ``0`` for success, ``1`` if an argument is invalid (``g`` is not referenced),
      ``2`` if a point is exactly at an end :math:`b \pm a` of the scaled interval,
      where the formula is singular (``0`` is stored at these points; the others are computed).
      This is decided for the computed :math:`\zeta = z / a - b / a`:
      its real part is :math:`\pm 1` and its imaginary part is zero or lost,
      which it is when it is smaller than the real part by more than a factor :math:`2^{1074}`.
      ``3`` if NaN or Inf is in ``mu``, in ``z``, or in the result (overflow).

Remarks

-  **The bounds** ``emin`` **and** ``emax`` **are the responsibility of the caller.**
   ``status(2) = 2`` of ``komega_kpm_update`` is only a heuristic which catches a divergence:
   it is raised when the squared norm of the Chebyshev vector given to the call
   exceeds that of :math:`{\boldsymbol r}` by the relative amount :math:`\sqrt{\varepsilon} \approx 1.5 \times 10^{-8}`
   (:math:`\varepsilon`: the machine epsilon), which cannot happen if all the eigenvalues are inside the interval.
   It does not prove that they are.
   An eigenvalue outside the interval whose eigenvector has a small weight in :math:`{\boldsymbol r}`
   can spoil the higher moments by much more than its weight before the total norm exceeds that of :math:`{\boldsymbol r}`,
   and with ``status(2) = 0`` if ``nmom`` is small enough.
   For example, for the scaled matrix :math:`{\tilde H} = {\rm diag}(0, 2)` and
   :math:`{\boldsymbol r} = (\sqrt{0.99}, 0.1)` with ``idouble = 1`` and ``nmom = 4``,
   the squared norms of the two vectors which are tested are 1 and 0.04, and no failure is reported;
   but :math:`\mu_3 = 0.01\, T_3(2) = 0.26`, while an eigenvalue inside the interval
   with this weight cannot contribute more than 0.01.
   (With ``nmom = 6`` the third vector has the squared norm 1.48 and ``status(2) = 2`` is returned.)
   No cheap test without false alarms is known to us for this case:
   the norm of the Chebyshev vectors also varies from step to step when all the eigenvalues are inside.
-  The test costs one inner product for each call (none in addition with ``idouble = 1``).
-  The reconstruction routines cost ``nl*nmom`` operations for each energy.
-  ``komega_kpm_dos`` and ``komega_kpm_green`` do all their arithmetic on numbers which carry
   a binary exponent of their own: each moment, each kernel factor, the half width,
   :math:`\zeta`, :math:`s` and :math:`w` enter with their exponents,
   every product and sum is renormalized, and only the final result is converted to ``COMPLEX(8)``.
   ``komega_kpm_green`` uses the same evaluation for all ``z``
   (the Horner scheme in :math:`w`, from the last moment).
   Therefore no intermediate value overflows or underflows,
   whatever the sizes of the individual moments, of ``emin``, ``emax``, ``kparam`` and of ``z``:
   a result which is in the range of ``REAL(8)`` is returned as such,
   a result above the range gives ``status = 3``,
   and one below it is returned as a subnormal number or zero with ``status = 0``.
   The accuracy is that of double precision arithmetic relative to the modulus of the complex result:
   the sum is evaluated to the order of ``nmom`` rounding errors of its largest term,
   and a real or imaginary part which is smaller than the other by more than about 290 decades can lose digits.
   On the interval ``- Im g / pi`` and the result of ``komega_kpm_dos`` are evaluated in different ways
   (powers of :math:`w` and :math:`\cos n \theta`) and agree to this accuracy, not to the last bit.
-  ``idouble = 1`` relies on :math:`{\hat H}` being Hermitian; the moments are then real up to the rounding error.
-  :ref:`tutorialkpm` shows a complete program.

