.. _block:

Shifted block BiCG method (libkomega_block)
-------------------------------------------

The routines ``komega_bbicg_*`` solve

.. math::

   (z_k {\hat I} - {\hat H}) X_k = B

for a block :math:`B` of ``nrhs`` right-hand sides at all the shifts :math:`z_k` at once,
with one block Krylov subspace (see :ref:`blockalgorithm`).
:math:`{\hat H}` is a general complex matrix and :math:`z_k` are complex.
Each iteration needs one product of :math:`{\hat H}` and one of :math:`{\hat H}^\dagger`
with a block of ``nrhs`` vectors.
Nothing is guaranteed about the number of the iterations.
In the tests it was about that of the shifted BiCG method for a single right-hand side or smaller;
how much smaller, i.e. the gain in the matrix-vector products over ``nrhs`` separate runs,
depends on the matrix and can be small.
The projected solutions ``x(a,b,k)`` :math:`= {\boldsymbol u}_a^\dagger X_k(:,b)` are obtained;
with ``nl = nrhs`` and the shifts of ``komega_ss_points`` this array is the input ``g`` of ``komega_ss_eig``
(:ref:`ss`), which then resolves eigenvalues up to ``nrhs``-fold degeneracy
(see :ref:`tutorialblock`).

They are in a separate library, ``libkomega_block``, which has to be linked
in addition to ``libkomega`` (``-lkomega_block -lkomega``) and which needs LAPACK.
The Fortran module is ``komega_bbicg``; the prototypes for C/C++ are in ``komega.h``.

The procedure is that of the other solvers (reverse communication):

.. code-block:: fortran

   v2(1:ndim,1:nrhs) = B          ! right-hand sides
   v4(1:ndim,1:nrhs) = B          ! shadow block (arbitrary; usually B)
   CALL komega_bbicg_init(ndim, nrhs, nl, nz, x, z, itermax, threshold, v2, v4, status)
   IF(status(2) /= 0) STOP
   DO
      r_l(1:nl,1:nrhs) = MATMUL(CONJG(TRANSPOSE(u(1:ndim,1:nl))), v2(1:ndim,1:nrhs))
      v12(1:ndim,1:nrhs) = MATMUL(H, v2)
      v14(1:ndim,1:nrhs) = MATMUL(CONJG(TRANSPOSE(H)), v4)
      CALL komega_bbicg_update(v12, v2, v14, v4, x, r_l, status)
      IF(status(1) < 0) EXIT
   END DO
   IF(status(2) < 2) CALL komega_bbicg_getresidual(res)   ! 0: converged, 1: itermax
   CALL komega_bbicg_finalize()

The differences from ``komega_bicg_*`` are the following.

-  The right-hand sides are given to ``komega_bbicg_init`` in ``v2``.
   ``komega_bbicg_init`` replaces ``v2`` and ``v4`` with orthonormal bases of the spaces they span;
   ``v2`` is not a residual vector afterwards.
-  ``threshold`` is relative: the iteration ends when the Frobenius norm of the residual block
   :math:`B - (z_k - {\hat H}) X_k` divided by that of :math:`B` is not larger than ``threshold`` at all the shifts.
-  There is no seed shift, and the routines for the restart
   (``*_restart``, ``*_getcoef``, ``*_getvec``) are not provided.
-  A failure of ``komega_bbicg_init`` is reported through ``status``.

komega_bbicg_init
~~~~~~~~~~~~~~~~~

Syntax

   Fortran

   .. code-block:: fortran

       CALL komega_bbicg_init(ndim, nrhs, nl, nz, x, z, itermax, threshold, v2, v4, status, comm)

   C/C++

   .. code-block:: c

       komega_bbicg_init(&ndim, &nrhs, &nl, &nz, x, z, &itermax, &threshold, v2, v4, status, &comm);

Parameters

   .. code-block:: fortran

      INTEGER,INTENT(IN) :: ndim
   ..

      The dimension of the vectors (in an MPI program, that of the part held by this process).
      It can be 0; ``v2``, ``v4``, ``v12`` and ``v14`` are then not referenced on this process.

   .. code-block:: fortran

      INTEGER,INTENT(IN) :: nrhs
   ..

      The number of the right-hand sides (the size of the blocks). ``1`` gives the shifted BiCG method.

   .. code-block:: fortran

      INTEGER,INTENT(IN) :: nl
   ..

      The number of the projection vectors :math:`{\boldsymbol u}_a`.

   .. code-block:: fortran

      INTEGER,INTENT(IN) :: nz
   ..

      The number of the shifts.

   .. code-block:: fortran

      COMPLEX(8),INTENT(OUT) :: x(nl,nrhs,nz)
   ..

      The projected solutions. They are set to zero.
      In C/C++ (indices from 0) the element ``x(a,b,k)`` is ``x[a + nl*(b + nrhs*k)]``.

   .. code-block:: fortran

      COMPLEX(8),INTENT(IN) :: z(nz)
   ..

      The shifts.

   .. code-block:: fortran

      INTEGER,INTENT(IN) :: itermax
   ..

      The maximum number of the iterations. ``0`` means no limit.
      A limit should be given, because the residual can stop decreasing (see Remarks).

   .. code-block:: fortran

      REAL(8),INTENT(IN) :: threshold
   ..

      The convergence threshold for the residual norm relative to that of the right-hand sides
      (see above).

   .. code-block:: fortran

      COMPLEX(8),INTENT(INOUT) :: v2(ndim,nrhs)
   ..

      On input the right-hand sides :math:`B`.
      On output an orthonormal basis :math:`V_1` of the space spanned by them.
      In C/C++ the component ``i`` of the vector ``b`` is ``v2[i + ndim*b]``.

   .. code-block:: fortran

      COMPLEX(8),INTENT(INOUT) :: v4(ndim,nrhs)
   ..

      On input the shadow block: an arbitrary block of full rank, usually a copy of :math:`B`.
      On output an orthonormal basis :math:`W_1` of the space spanned by it.

   .. code-block:: fortran

      INTEGER,INTENT(OUT) :: status(3)
   ..

      ``status(1)``: ``0``, or ``-1`` if the solver was not initialized.

      ``status(2)``: ``0`` for success.
      ``5``: NaN or Inf in ``v2`` or ``v4``.
      ``6``: the columns of ``v2``, or of ``v4``, are linearly dependent or zero.
      ``7``: an argument is invalid
      (``ndim < 0``; ``nrhs``, ``nl`` or ``nz`` ``< 1``; ``nl*nrhs*nz`` or ``nrhs*nrhs*nz`` beyond the range of the integer;
      ``itermax < 0``; ``threshold`` negative or not finite; a shift which is not finite),
      another calculation of this library is active, or the work space could not be allocated.
      In an MPI program ``7`` is returned on all the processes if this happens on one of them,
      and also if ``nrhs``, ``nl``, ``nz``, ``itermax``, ``threshold`` or ``z``
      are not the same on all the processes (``ndim`` can differ).
      When ``status(2)`` is not ``0`` nothing is left allocated
      and ``komega_bbicg_finalize`` need not be called;
      with ``7`` none of ``x``, ``v2`` and ``v4`` is touched.

      ``status(3)``: ``0``.

   .. code-block:: fortran

      INTEGER,INTENT(IN),OPTIONAL :: comm
   ..

      Optional argument. Communicator for MPI. Only for MPI / Hybrid parallelization.
      In C/C++ it is a pointer to an ``int`` which holds the Fortran handle of the communicator,
      i.e. the value of ``MPI_Comm_c2f`` (not a pointer to an ``MPI_Comm``);
      pass ``NULL`` to omit this argument.

komega_bbicg_update
~~~~~~~~~~~~~~~~~~~

It is called alternately with the matrix-block products in the loop.

Syntax

   Fortran

   .. code-block:: fortran

       CALL komega_bbicg_update(v12, v2, v14, v4, x, r_l, status)

   C/C++

   .. code-block:: c

       komega_bbicg_update(v12, v2, v14, v4, x, r_l, status);

Parameters

   .. code-block:: fortran

      COMPLEX(8),INTENT(INOUT) :: v12(ndim,nrhs)
   ..

      On input the product of :math:`{\hat H}` and ``v2``. It is used as a work space.

   .. code-block:: fortran

      COMPLEX(8),INTENT(INOUT) :: v2(ndim,nrhs)
   ..

      On input the block :math:`V_k` left by ``komega_bbicg_init`` or by the previous call
      (it must not be modified). On output the next block :math:`V_{k+1}`.

   .. code-block:: fortran

      COMPLEX(8),INTENT(INOUT) :: v14(ndim,nrhs)
   ..

      On input the product of :math:`{\hat H}^\dagger` and ``v4``. It is used as a work space.

   .. code-block:: fortran

      COMPLEX(8),INTENT(INOUT) :: v4(ndim,nrhs)
   ..

      The block :math:`W_k` on input and :math:`W_{k+1}` on output.

   .. code-block:: fortran

      COMPLEX(8),INTENT(INOUT) :: x(nl,nrhs,nz)
   ..

      The projected solutions, updated by this call.

   .. code-block:: fortran

      COMPLEX(8),INTENT(IN) :: r_l(nl,nrhs)
   ..

      The projection of ``v2`` as given to this call:
      ``r_l(a,b)`` :math:`= {\boldsymbol u}_a^\dagger` ``v2(:,b)``.
      In C/C++ this element is ``r_l[a + nl*b]``.
      In an MPI program each process may give the contribution of its part of the vectors;
      then the sum of ``x`` over the processes is the projected solution.

   .. code-block:: fortran

      INTEGER,INTENT(OUT) :: status(3)
   ..

      ``status(1)``: the number of the iterations done.
      It is negative when the iteration should stop.

      ``status(2)``: the reason.

      -  ``0``: converged (when ``status(1)`` is negative), or the iteration goes on.
      -  ``1``: ``itermax`` was reached without convergence.
      -  ``2``: at the shift ``status(3)`` the solution in the present subspace does not exist
         (the diagonal block :math:`u_k` of the factorization is exactly singular).
      -  ``4``: :math:`W_k^\dagger V_k` is exactly singular (breakdown of the block Lanczos process).
      -  ``5``: NaN or Inf appeared, in the arguments or in the computation.
      -  ``6``: the new block is linearly dependent at the level of the rounding errors
         and the shifts are not all converged. The iteration cannot be continued (see Remarks).
      -  ``7``: the solver is not initialized.

      With ``2``, ``4`` and ``7``, and with ``5`` when it is found before the solutions are updated
      (this is always the case when it comes from ``r_l``, ``v12`` or ``v14``),
      ``x``, ``v2`` and ``v4`` are not changed.
      After a code ``2`` or larger every further call returns the same code.
      ``3`` is not used.
      The decision is the same on all the processes of an MPI program.

      ``status(3)``: the index of the shift with the largest residual norm
      when ``status(2)`` is ``0``, ``1`` or ``6``.
      When ``status(2)`` is ``2``, the shift whose :math:`u_k` is singular;
      when it is ``5`` because :math:`u_k` of a shift is not finite, that shift.
      ``0`` in the other cases (``4``, ``7``, the other cases of ``5``,
      and the further calls after a failure).
      The index counts from 1, also in C/C++ (the shift ``z[status[2] - 1]``).

komega_bbicg_getresidual
~~~~~~~~~~~~~~~~~~~~~~~~

Syntax

   Fortran

   .. code-block:: fortran

       CALL komega_bbicg_getresidual(res)

   C/C++

   .. code-block:: c

       komega_bbicg_getresidual(res);

Parameters

   .. code-block:: fortran

      REAL(8),INTENT(OUT) :: res(nz)
   ..

      The Frobenius norm of the residual block at each shift divided by that of :math:`B`,
      i.e. the quantity compared with ``threshold``, after the last iteration.
      It can be called at any time between ``komega_bbicg_init`` and ``komega_bbicg_finalize``;
      it does nothing if the solver is not initialized.
      It should not be used after ``status(2)`` of ``2`` or larger.

komega_bbicg_finalize
~~~~~~~~~~~~~~~~~~~~~

Syntax

   Fortran

   .. code-block:: fortran

       CALL komega_bbicg_finalize()

   C/C++

   .. code-block:: c

       komega_bbicg_finalize();

It releases the memory of the solver. It can be called in any state.

Remarks

-  There is no deflation. The block Krylov subspace must grow by ``nrhs`` dimensions in each iteration
   until all the shifts are converged. It does not when a combination of the right-hand sides
   lies in an invariant subspace of :math:`{\hat H}` which is exhausted earlier than the others
   (for example when it is an eigenvector), or when the whole space is exhausted by a block which is only partly new
   (``ndim`` not much larger than ``nrhs`` times the number of the iterations).
   The solver then ends with ``status(2) = 6``, or with ``0`` if the shifts are converged at that step.
   A column of the new block is taken as dependent when, after it has been orthogonalized
   against the previous columns, its norm is not larger than
   :math:`100\, n_{\rm rhs}\, \varepsilon` times the norm of the corresponding column of ``v12`` (``v14``)
   or its own norm before the orthogonalization, whichever is larger
   (:math:`\varepsilon`: the machine epsilon).
   The solutions of the right-hand sides can then be computed separately with ``komega_bicg_*``.
-  When some combinations of the right-hand sides converge much earlier than the others
   without being exactly dependent, the accuracy of the recurrences degrades
   and the residual can stop decreasing above ``threshold``; the solver then ends with ``status(2) = 1``.
   The same happens for a small matrix whose whole space is used up.
-  ``status(2) = 0`` is decided from the residual norm computed by the recurrences.
   As in the other solvers of this library, the norm of the true residual can be larger because of rounding errors,
   which grow with the size of the solutions and of the intermediate iterates relative to :math:`B`.
   In the tests the difference was significant only for strongly non-normal matrices
   whose solutions are many orders of magnitude larger than :math:`B`,
   and for thresholds close to the machine precision.
-  The breakdowns ``2`` and ``4`` are reported only for exactly singular matrices;
   near-breakdowns are not detected and show up as a slow or stagnating convergence.
-  Scaling :math:`B`, or :math:`{\hat H}` together with the shifts, only scales the result:
   the norms are computed without overflow or underflow of the squares.
   (In the tests the factors :math:`10^{\pm 250}` gave the same number of the iterations
   and the same solutions up to rounding.)
   ``status(2) = 5`` is returned when a quantity itself is not representable.
-  Only one calculation of the shifted solvers can be active at a time:
   ``komega_bbicg_init`` returns ``status(2) = 7`` between ``*_init`` and ``*_finalize``
   of ``komega_cg_r``, ``komega_cg_c``, ``komega_cocg``, ``komega_bicg`` or itself,
   and the ``*_init`` of these four solvers stops the program
   while a block calculation is active.
   With the thread-safe build this holds for each thread.
   The routines ``komega_kpm_*``, ``komega_expm_*`` and ``komega_ss_*`` are independent of this
   and can be used during a block calculation.
-  There are no separate block CG and block COCG routines; these routines are used for all matrices,
   and both ``v12`` and ``v14`` must be given in every iteration.
   Only the routine which computes them can be shared.
   For a Hermitian :math:`{\hat H}` (:math:`{\hat H}^\dagger = {\hat H}`), whatever the shifts are, real or complex,
   ``v14`` is the product of :math:`{\hat H}` itself with ``v4``.
   For a complex symmetric :math:`{\hat H}` (:math:`{\hat H}^T = {\hat H}`), :math:`{\hat H}^\dagger` is the complex conjugate
   of :math:`{\hat H}`, not :math:`{\hat H}` itself:
   ``v14`` is the complex conjugate of the product of :math:`{\hat H}` with the complex conjugate of ``v4``.
