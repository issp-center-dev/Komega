.. _expm:

Krylov-subspace time evolution (libkomega_expm)
-----------------------------------------------

The following two routines compute

.. math::

   {\boldsymbol \psi} \leftarrow \exp(c {\hat H}) {\boldsymbol \psi}

for a Hermitian :math:`{\hat H}` and a complex number :math:`c`
(:math:`c = -i \Delta t` for the real-time evolution, :math:`c = -\tau` for the imaginary time)
by the projection onto Krylov subspaces (see :ref:`expmalgorithm`).
They are in a separate library, ``libkomega_expm``, which has to be linked
in addition to ``libkomega`` (``-lkomega_expm -lkomega``) and which needs LAPACK (``dstev``).
The Fortran module is ``komega_expm``; the prototypes for C/C++ are in ``komega.h``.

As for the solvers, the library does not know the matrix:
the caller computes the products :math:`{\hat H} {\boldsymbol v}` (reverse communication).

.. code-block:: fortran

   CALL komega_expm_init(ndim, mmax, itermax, coef, tol, psi, v, basis, rwork, iwork, status, est)
   DO WHILE (status(1) > 0)
      ! put the product of H and v(1:ndim) into hv(1:ndim) here
      CALL komega_expm_update(hv, v, psi, basis, rwork, iwork, status, est)
   END DO
   IF(status(2) /= 0) STOP   ! psi is not the result: see status

Unlike the solvers, these routines keep **no internal state**:
everything is in the arrays ``basis``, ``rwork`` and ``iwork`` of the caller.
There is no routine to finalize, an evolution can be abandoned at any time,
several evolutions (with their own arrays) can be interleaved, also in different threads,
and they can be used while one of the solvers is between ``*_init`` and ``*_finalize``.
The caller must not modify ``basis``, ``rwork`` and ``iwork`` between the calls,
and must compute the product from ``v`` exactly as it was returned
(the library keeps its own copy of this vector and does not read ``v`` again:
a modified ``v`` gives a wrong result without any error code).

komega_expm_init
~~~~~~~~~~~~~~~~

Start an evolution.

Syntax

   Fortran

   .. code-block:: fortran

       CALL komega_expm_init(ndim, mmax, itermax, coef, tol, psi, v, basis, rwork, iwork, status, est)
       CALL komega_expm_init(ndim, mmax, itermax, coef, tol, psi, v, basis, rwork, iwork, status, est, comm)

   C/C++

   .. code-block:: c

       komega_expm_init(&ndim, &mmax, &itermax, &coef, &tol, psi, v, basis, rwork, iwork, status, est, NULL);
       komega_expm_init(&ndim, &mmax, &itermax, &coef, &tol, psi, v, basis, rwork, iwork, status, est, &comm);

Parameters

   .. code-block:: fortran

      INTEGER,INTENT(IN) :: ndim
   ..

      The dimension of the vectors (on this process, in an MPI program). It can be 0.

   .. code-block:: fortran

      INTEGER,INTENT(IN) :: mmax
   ..

      The largest dimension of the Krylov subspace, 2 or larger.
      It determines the memory (``mmax`` vectors in ``basis``).
      Typical values are 10 - 40. A larger value allows longer sub-steps and
      therefore fewer products in total, as long as one sub-step does not cover the whole interval;
      the operations other than the products grow as ``ndim*mmax**2`` per sub-step
      (full orthogonalization).

   .. code-block:: fortran

      INTEGER,INTENT(IN) :: itermax
   ..

      The largest number of the products :math:`{\hat H} {\boldsymbol v}`, 1 or larger.

   .. code-block:: fortran

      COMPLEX(8),INTENT(IN) :: coef
   ..

      The coefficient :math:`c` in the exponent. Any finite complex number.

   .. code-block:: fortran

      REAL(8),INTENT(IN) :: tol
   ..

      The tolerance (positive and finite) for the estimated error of the whole interval,
      relative to the norm of the result. See ``est`` and :ref:`expmalgorithm`
      for what is estimated and what is not.

   .. code-block:: fortran

      COMPLEX(8),INTENT(IN) :: psi(ndim)
   ..

      The initial vector. It does not have to be normalized.
      This routine does not modify it.

   .. code-block:: fortran

      COMPLEX(8),INTENT(OUT) :: v(ndim)
   ..

      The vector to be multiplied by :math:`{\hat H}`, if ``status(1) > 0``.

   .. code-block:: fortran

      COMPLEX(8),INTENT(OUT) :: basis(ndim*mmax)
      REAL(8),INTENT(OUT) :: rwork(2*mmax+16)
      INTEGER,INTENT(OUT) :: iwork(16)
   ..

      The work arrays, which hold the state of the evolution.

   .. code-block:: fortran

      INTEGER,INTENT(OUT) :: status(3)
      REAL(8),INTENT(OUT) :: est(2)
   ..

      As those of ``komega_expm_update``. After this routine

      - ``status(1) = 1``: compute the product and call ``komega_expm_update``.
      - ``status(1) = 0``: there is nothing to do. ``status(2)`` is 0 if
        the initial vector is zero or ``coef`` is zero (``psi`` is the result as it is),
        2 for an invalid argument (``ndim < 0``, ``mmax < 2``, ``mmax > (HUGE(1)-16)/2``, ``itermax < 1``,
        ``tol`` not positive or not finite, ``coef`` not finite;
        with a communicator also ``mmax``, ``itermax``, ``tol`` or ``coef`` not the same on all the processes)
        and 5 if ``psi`` contains NaN or Inf.

   .. code-block:: fortran

      INTEGER,INTENT(IN),OPTIONAL :: comm
   ..

      The MPI communicator over which the vectors are distributed (only in an MPI build).
      Omit it (C: ``NULL``) when the whole vectors are on this process.
      With a communicator all the processes must call the two routines together,
      with the same communicator and the same ``mmax``, ``itermax``, ``coef`` and ``tol``
      (only ``ndim`` is local);
      ``status`` and ``est`` are then the same on all of them,
      also when the invalid argument, the NaN, etc. is found on one of them only,
      and when the arguments which must be the same are not (``status(2) = 2`` on all the processes).
      What the library cannot check is the communicator itself:
      passing it on some processes only, or different ones, is an error of the caller
      and can leave processes waiting for each other.

komega_expm_update
~~~~~~~~~~~~~~~~~~

Take in one product and return the next vector to be multiplied, or stop.

Syntax

   Fortran

   .. code-block:: fortran

       CALL komega_expm_update(hv, v, psi, basis, rwork, iwork, status, est)

   C/C++

   .. code-block:: c

       komega_expm_update(hv, v, psi, basis, rwork, iwork, status, est);

Parameters

   .. code-block:: fortran

      COMPLEX(8),INTENT(INOUT) :: hv(ndim)
   ..

      The product of :math:`{\hat H}` and ``v``. It is overwritten (used as a work array).

   .. code-block:: fortran

      COMPLEX(8),INTENT(OUT) :: v(ndim)
   ..

      If ``status(1) > 0``, the next vector to be multiplied by :math:`{\hat H}`;
      otherwise its contents are not meaningful.
      It is not referenced on input: the routine does not preserve it,
      and after the product has been computed the caller may use it freely.
      Between receiving it and computing the product ``hv``, however, it must not be modified.

   .. code-block:: fortran

      COMPLEX(8),INTENT(OUT) :: psi(ndim)
   ..

      It is not referenced on input (the state of the evolution is in ``basis`` and ``rwork``).
      It is written when a sub-step is completed and when the evolution stops;
      while ``status(1) > 0`` its contents are not meaningful.
      After the stop see ``status(2)``.
      It is not changed with ``status(2) = 2``.

   .. code-block:: fortran

      COMPLEX(8),INTENT(INOUT) :: basis(ndim*mmax)
      REAL(8),INTENT(INOUT) :: rwork(2*mmax+16)
      INTEGER,INTENT(INOUT) :: iwork(16)
   ..

      The work arrays given to ``komega_expm_init``.

   .. code-block:: fortran

      INTEGER,INTENT(OUT) :: status(3)
   ..

      ``status(1)``: if positive, compute the product of :math:`{\hat H}` and ``v`` and call this routine again
      (the value is the number of the products done so far plus one).
      If zero or negative, the evolution has stopped and
      ``-status(1)`` is the number of the products used.

      ``status(2)``: the reason of the stop (0 while running).

      - 0: Finished. ``psi`` is :math:`\exp(c {\hat H}) {\boldsymbol \psi}_0` within the estimated error ``est(2)``.
      - 1: ``itermax`` products were used. ``psi`` is
        :math:`\exp(s c {\hat H}) {\boldsymbol \psi}_0` with :math:`s =` ``est(1)`` :math:`< 1`.
        To continue, start a new evolution of ``psi`` with the coefficient ``(1 - est(1)) * coef``.
        The estimates of the two parts add up:
        with the tolerance ``tol - est(2)`` for the remainder their sum stays within the original ``tol``
        (a sub-step covering the part :math:`f` of the interval is accepted with an estimate up to :math:`f` ``tol``,
        so that ``est(2)`` :math:`\le` ``est(1) * tol`` here and the tolerance of the remainder
        is at least ``(1 - est(1)) * tol``).
        ``est(1)`` can be 0: ``itermax`` is then too small for the first sub-step,
        ``psi`` is the initial vector, and a new call with the same ``itermax`` stops in the same way.
        Increase ``itermax`` (a sub-step needs at most ``mmax`` products).
      - 2: Invalid argument, or the work arrays are not those of a running evolution
        (not initialized, already stopped, or damaged). Nothing is done.
        The purpose of this check is to catch wrong or stale arrays given by mistake.
        Before they are used, the values stored in ``rwork`` and ``iwork`` are checked
        for values *which cannot belong to a running evolution*
        (sizes, counters and flags out of range, NaN or Inf, and the like);
        the contents of ``basis`` are not checked.
        With a communicator, such a value found on one process stops all the processes with this code,
        and so does a difference between the processes in the stored ``mmax``, ``itermax``, ``coef``, ``tol``,
        current dimension or numbers of products and sub-steps
        (they are compared in the same reduction),
        *provided that* the entries which the common decision itself needs
        (the mark of an initialized workspace, the flag of a running evolution and the communicator)
        are intact on every process.
        If these are destroyed on some process, or if the processes do not call this routine together
        for the same running evolution, that process returns alone with this code
        and the others wait for it.

        This is not a protection against arbitrary changes of the arrays.
        A change which leaves every value admissible
        (e.g. another dimension within ``1 ... mmax`` or another positive ``tol`` on all the processes,
        or other elements of ``rwork`` on one of them) is **not detected**:
        the result is then wrong without notice, and in an MPI run the processes can end up
        waiting for each other.
        The arrays must not be modified between ``komega_expm_init`` and the end of the evolution.
      - 3: Not even a part of the interval can be covered within the tolerance with ``mmax`` dimensions
        (the tolerance is below what the rounding errors allow, or the required sub-step is not representable).
      - 4: The matrix is not Hermitian: its matrix elements in the Krylov basis deviate
        from a real symmetric tridiagonal matrix by more than :math:`10^{-8}` times the largest of them.
        A deviation below this is not detected; the anti-Hermitian part of such a matrix is ignored.
      - 5: NaN or Inf appeared in ``psi`` (``komega_expm_init``) or in ``hv``,
        or the norm of the result exceeds the largest real number.
      - 6: The LAPACK routine failed.

      With 3 - 6, ``psi`` is the vector at the last completed sub-step,
      :math:`\exp(s c {\hat H}) {\boldsymbol \psi}_0` with :math:`s =` ``est(1)`` (the initial vector if ``est(1) = 0``),
      unless its norm overflows (then it contains Inf).

      ``status(3)``: the number of the completed sub-steps.

   .. code-block:: fortran

      REAL(8),INTENT(OUT) :: est(2)
   ..

      ``est(1)``: the part of the interval covered so far (from 0 to 1; exactly 1 when finished).

      ``est(2)``: the sum of the error estimates of the completed sub-steps,
      relative to the norm of the vector at each of them.
      With ``status(2) = 0`` it is not larger than ``tol``.
      It is an estimate of the error of the Krylov projection, not a rigorous bound
      (in exact arithmetic it is a bound only for a purely imaginary ``coef``, and there apart from
      the error of the numerical integration in the estimate, which is resolved and allowed for
      but not bounded rigorously; see :ref:`expmalgorithm`),
      and it does not contain rounding errors
      (which grow with the number of sub-steps, roughly as the machine epsilon times that number).

Notes

-  For a purely imaginary ``coef`` (real-time evolution) the norm of ``psi`` is conserved
   to rounding accuracy *by construction*: each sub-step is a unitary transformation within the Krylov subspace,
   and the norm is carried separately from the normalized vector.
   A conserved norm therefore says nothing about the accuracy.
   The energy :math:`\langle \psi | {\hat H} | \psi \rangle` is conserved as well.
-  The results do not depend on the scale of the vector,
   and multiplying :math:`{\hat H}` by a factor and dividing ``coef`` by it changes nothing
   (as long as the numbers are representable): there is no absolute threshold in these routines.
-  If the initial vector lies in an invariant subspace of a dimension below ``mmax``
   (e.g. it is an eigenvector), the Krylov subspace closes, the result is exact
   and the evolution finishes with ``est(2) = 0``.
-  For ``coef`` with a positive or negative real part, the norm of the result can overflow (``status(2) = 5``)
   or underflow to zero (``status(2) = 0`` and ``psi`` zero).
   Only the *direction* of the vector is then meaningful; normalize in shorter intervals.
-  Only complex vectors are supported, and only Hermitian matrices
   (there is no Arnoldi variant for general matrices).
-  The time dependence of :math:`{\hat H}` is not handled: it must be the same matrix in all the products of one evolution.

Convenience layer for C: komega_expm_wrap.h
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``komega_expm_wrap.h`` (header only, installed with ``komega.h``) allocates the work arrays and runs the loop.

.. code-block:: c

   #include "komega_expm_wrap.h"

   static void matvec(const double complex *v, double complex *out, void *ctx);  /* out = H v */

   komega_expm_problem p = {0};
   komega_expm_result res;
   p.ndim = ndim;  p.mmax = 30;  p.itermax = 10000;  p.tol = 1e-10;
   p.matvec = matvec;  p.ctx = &my_data;
   /* komega_expm_set_comm(&p, MPI_COMM_WORLD);   in an MPI program (include mpi.h first) */

   code = komega_expm_apply(&p, -I * dt, psi, &res);      /* psi <- exp(-i dt H) psi */
   if (code != KOMEGA_EXPM_FINISHED) printf("%s\n", komega_expm_status_message(code));

The return value is ``status(2)`` above
(``KOMEGA_EXPM_FINISHED`` = 0, ``KOMEGA_EXPM_ITERMAX``, ``KOMEGA_EXPM_ERR_ARG``, ``KOMEGA_EXPM_NO_STEP``,
``KOMEGA_EXPM_NOT_HERMITIAN``, ``KOMEGA_EXPM_NONFINITE``, ``KOMEGA_EXPM_LAPACK``),
or ``KOMEGA_EXPM_ERR_NOMEM`` (-2) if the work arrays cannot be allocated
(in an MPI program on any of the processes).
A process without elements (``p.ndim = 0``) may pass ``psi = NULL``;
a NULL ``psi`` with ``p.ndim > 0``, as any other invalid argument on one process,
gives ``KOMEGA_EXPM_ERR_ARG`` on all the processes.
``p`` itself must not be NULL, and ``has_comm`` / ``comm`` must be the same on all the processes.
In an MPI program ``<mpi.h>`` must be included before ``komega_expm_wrap.h``
(``komega_expm_set_comm`` needs it as well): only then all the processes receive the same code
for the checks which the wrapper makes before it calls the library
(``matvec``, ``psi``, ``ndim``, ``mmax``, ``itermax``, ``tol``, the sizes of the work arrays and their allocation).
Without it a process which fails one of them returns alone,
and the others wait for it in ``komega_expm_init``.
With ``KOMEGA_EXPM_ITERMAX`` and ``KOMEGA_EXPM_NO_STEP``, ..., ``KOMEGA_EXPM_LAPACK``,
``psi`` is the vector at the part ``res.done`` of the interval
(for the latter group unless its norm overflows; see ``status(2)`` above);
after ``KOMEGA_EXPM_ITERMAX`` call the function again with ``(1 - res.done) * coef`` to continue.
``res.done`` can be 0 (``p.itermax`` is too small for one sub-step): increase ``p.itermax`` then.
``res.done`` and ``res.error`` are ``est(1)`` and ``est(2)``;
``res.nprod`` and ``res.nstep`` are the numbers of the products and of the sub-steps.
See :ref:`tutorialexpm` for a complete program.

