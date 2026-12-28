.. _usage:

Usage
=====

The calculation is done to utilize functions by the following
procedures.

-  Initialization (:ref:`init`)

-  Update results iteratively (:ref:`update`)

-  (Optional) Take the information for the restart (:ref:`getcoef`, :ref:`getvec`)

-  Finalization (:ref:`finalize`)

The restart calculation can be done by the following procedures.

-  Initialization with the information of the previous calculation (:ref:`restart`)

-  Update results iteratively (:ref:`update`)

-  (Optional) Take the information for the further restart (:ref:`getcoef`, :ref:`getvec`)

-  Finalization (:ref:`finalize`)

.. warning::

   Since :math:`K\omega` is **not** thread safe,
   these routine must be called from the outside of the OpenMP-parallel region.
   If you want to call :math:`K\omega` routine in the parallel region
   (i.e. plan to solve different equations among threads),
   please use ``--enable-threadsafe`` option of ``configure``
   (**Experimental**).
   
For FORTRAN, the modules can be called by

.. code-block:: fortran

   USE komega_cg_r ! Conjugate-gradient method for real vectors
   USE komega_cg_c ! Conjugate-gradient method for complex vectors
   USE komega_cocg ! Conjugate-orthogonal conjugate-gradient mehod
   USE komega_bicg ! Biconjugate-gradient method

When we call :math:`K\omega` from C/C++ codes,
we should include the header file as

.. code-block:: c

    #include komega.h

Scalar arguments should be passed as pointers.
Also, the communicator argument for the routine should be
transformed from the C/C++'s one to the fortran's one as follows.

.. code-block:: c

      comm_f = MPI_Comm_c2f(comm_c);

Details of each routines
------------------------

.. _init:

\*_init
~~~~~~~

Set and initialize internal variables in libraries. These routines
should be called first before solving the shifted equation.

Syntax

   Fortran

   .. code-block:: fortran

       CALL komega_cg_r_init(ndim, nl, nz, x, z, itermax, threshold, comm)
       CALL komega_cg_c_init(ndim, nl, nz, x, z, itermax, threshold, comm)
       CALL komega_cocg_init(ndim, nl, nz, x, z, itermax, threshold, comm)
       CALL komega_bicg_init(ndim, nl, nz, x, z, itermax, threshold, comm)

   C/C++

   .. code-block:: c

       komega_cg_r_init(&ndim, &nl, &nz, x, z, &itermax, &threshold, &comm);
       komega_cg_c_init(&ndim, &nl, &nz, x, z, &itermax, &threshold, &comm);
       komega_cocg_init(&ndim, &nl, &nz, x, z, &itermax, &threshold, &comm);
       komega_bicg_init(&ndim, &nl, &nz, x, z, &itermax, &threshold, &comm);

Parameters

   .. code-block:: fortran

      INTEGER,INTENT(IN) :: ndim
   ..

      The dimension of solution vectors for the linearized equation.
      ``ndim`` for the dimension of variables in other routine is
      equal to this.

   .. code-block:: fortran

      INTEGER,INTENT(IN) :: nl
   ..

      The dimension of projected solution vectors.
      ``nl`` for the dimension of variables in other routine is
      equal to this.

   .. code-block:: fortran
                
      INTEGER,INTENT(IN) :: nz
   ..

      The number of shifted points.
      ``nz`` for the dimension of variables in other routine is
      equal to this.

   .. code-block:: fortran

      REAL(8),INTENT(OUT) :: x(nl*nz) ! (for "CG_R_init", "CG_C_init")
      COMPLEX(8),INTENT(OUT) :: x(nl*nz) ! (for other cases)
   ..

      The solution vector. In this procedure, ``0`` vector is returned.

   .. code-block:: fortran

      REAL(8),INTENT(IN) :: z(nz) ! (for "CG_R_init", "CG_C_init")
      COMPLEX(8),INTENT(IN) :: z(nz) ! (for other cases)
   ..

      Shifted points.

   .. code-block:: fortran
                   
      INTEGER,INTENT(IN) :: itermax
   ..

      The maximum iteration number for allocating arrays for the restart calculation.
      When ``itermax=0`` , these arrays are not allocated,
      and the restart calculation described later becomes unavailable.

   .. code-block:: fortran

      REAL(8),INTENT(IN) :: threshold
   ..

      The threshold value for the convergence determination.
      When the 2-norm of the residual vector for the seed equation
      becomes smaller than this value, the calculation is finished.

   .. code-block:: fortran
                   
      INTEGER,INTENT(IN),OPTIONAL :: comm
   ..

      Optional argument. Communicators for MPI such as ``MPI_COMM_WORLD``.
      Only for MPI / Hybrid parallelization.
      For C compiler, just pass ``NULL`` to omit this argment.

.. _restart:
   
\*_restart
~~~~~~~~~~

For the restart calculation, these routines are used instead of :ref:`init`.
Set and initialize internal variables in libraries.
These routines should be called first before solving the shifted equation.

Syntax

   Fortran

   .. code-block:: fortran

       CALL komega_cg_r_restart(ndim, nl, nz, x, z, itermax, threshold, status, &
       &                 iter_old, v2, v12, alpha_save, beta_save, z_seed, r_l_save, comm)
       CALL komega_cg_c_restart(ndim, nl, nz, x, z, itermax, threshold, status, &
       &                 iter_old, v2, v12, alpha_save, beta_save, z_seed, r_l_save, comm)
       CALL komega_cocg_restart(ndim, nl, nz, x, z, itermax, threshold, status, &
       &                 iter_old, v2, v12, alpha_save, beta_save, z_seed, r_l_save, comm)
       CALL komega_bicg_restart(ndim, nl, nz, x, z, itermax, threshold, status, &
       &                 iter_old, v2, v12, v4, v14, alpha_save, beta_save, &
       &                 z_seed, r_l_save, comm)

   C/C++

   .. code-block:: c

       komega_cg_r_restart(&ndim, &nl, &nz, x, z, &itermax, &threshold, status, &
       &                 &iter_old, v2, v12, alpha_save, beta_save, &z_seed, r_l_save, &comm);
       komega_cg_c_restart(&ndim, &nl, &nz, x, z, &itermax, &threshold, status, &
       &                 &iter_old, v2, v12, alpha_save, beta_save, &z_seed, r_l_save, &comm);
       komega_cocg_restart(&ndim, &nl, &nz, x, z, &itermax, &threshold, status, &
       &                 &iter_old, v2, v12, alpha_save, beta_save, &z_seed, r_l_save, &comm);
       komega_bicg_restart(&ndim, &nl, &nz, x, z, &itermax, &threshold, status, &
       &                 &iter_old, v2, v12, v4, v14, alpha_save, beta_save, &
       &                 &z_seed, r_l_save, &comm);

Parameters

   .. code-block:: fortran

      INTEGER,INTENT(IN) :: ndim
      INTEGER,INTENT(IN) :: nl
      INTEGER,INTENT(IN) :: nz
      REAL(8),INTENT(OUT) :: x(nl*nz)
      REAL(8),INTENT(IN) :: z(nz) ! (for "CG_R_restart", "CG_C_restart")
      COMPLEX(8),INTENT(IN) :: z(nz) ! (Other)
      INTEGER,INTENT(IN) :: itermax
      REAL(8),INTENT(IN) :: threshold
      INTEGER,INTENT(IN),OPTIONAL :: comm
   ..
   
      The definition is same as :ref:`init`. See the parameters in :ref:`init`.

   .. code-block:: fortran

      INTEGER,INTENT(OUT) :: status(3)
   ..
   
      The error code is returned.

      First component(``status(1)``)
      
         If the iteration has to stop
         (the solution is converged, ``itermax`` is reached, a breakdown occurs, or NaN/Inf appears),
         the current total number of iteration with the minus sign is returned.
         In other cases, this routine returns the current total number of iteration.
         The calculation is continuable only when ``status(1)`` is the positive value;
         otherwise the result is meaningless even if the calculation is continued.

      Second component(``status(2)``)
      
         ``1`` is returned if ``itermax`` is set as a finite value and the
         convergence condition is not satisfied at the ``itermax``\ -th iteration.
         ``3`` is returned if :math:`\pi_{\rm seed}` becomes 0.
         ``5`` is returned if NaN or Inf is found in the saved data or appears while they are replayed.
         In other cases, ``0`` is returned.
         (``2`` and ``4`` of :ref:`update` are not returned by this routine,
         which only replays the saved coefficients.)
         If ``itermax`` is positive and smaller than ``iter_old``, the limit of the iterations
         is regarded as ``iter_old``; that is, ``1`` is returned unless the calculation is converged
         (or ``5`` applies).

      Third component(``status(3)``)
      
         The index of the seed point is returned.

   .. code-block:: fortran
                   
      INTEGER,INTENT(IN) :: iter_old
   ..
   
      The number of iteration for the previous calculation.

   .. code-block:: fortran

      REAL(8),INTENT(INOUT) :: v2(ndim) ! (for "CG_R_restart")
      COMPLEX(8),INTENT(INOUT) :: v2(ndim) ! (Other)
   ..
   
      The residual vector at the last step for the previous calculation.

   .. code-block:: fortran

      REAL(8),INTENT(INOUT) :: v12(ndim) ! (for "CG_R_restart")
      COMPLEX(8),INTENT(INOUT) :: v12(ndim) ! (Other)
   ..

      The residual vector at the second from the last step for the previous calculation.

   .. code-block:: fortran

      REAL(8),INTENT(IN) :: alpha_save(iter_old) ! (for "CG_R_restart", "CG_C_restart")
      COMPLEX(8),INTENT(IN) :: alpha_save(iter_old) ! (Other)
   ..                   

      The parameters :math:`\alpha` obtained by the
      previous calculation at each steps by (Bi)CG methods.

   .. code-block:: fortran

      REAL(8),INTENT(IN) :: beta_save(iter_old) ! (for "CG_R_restart", "CG_C_restart")
      COMPLEX(8),INTENT(IN) :: beta_save(iter_old) ! (Other)
   ..                   

      The parameters :math:`\beta` obtained
      by the previous calculation at each steps by (Bi)CG methods.

   .. code-block:: fortran

      REAL(8),INTENT(IN) :: z_seed ! (for "CG_R_restart", "CG_C_restart")
      COMPLEX(8),INTENT(IN) :: z_seed ! (Other)
   ..                   

      The value of the seed shift for the previous calculation.

   .. code-block:: fortran

      REAL(8),INTENT(IN) :: r_l_save(nl,iter_old) ! (for "CG_R_restart")
      COMPLEX(8),INTENT(IN) :: r_l_save(nl,iter_old) ! (Other)
   ..                   

      The projected residual vector at each iteration for the previous calculation.

   .. code-block:: fortran

      COMPLEX(8),INTENT(INOUT) :: v4(ndim) ! BiCG only
   ..
   
      The shadow residual vector at the last step for the previous calculation.

   .. code-block:: fortran

      COMPLEX(8),INTENT(INOUT) :: v14(ndim) ! BiCG only
   ..

      The shadow residual vector at the second last step for the previous calculation.

   For BiCG, save all four residual vectors along with the coefficients.
   In restart, v12 and v14 are the previous residuals returned by getvec,
   not matrix-vector products. The restart routine itself only replays the saved
   iterations, so new shifts can remain unconverged: inspect status and the residual estimates.
   When ``status(1)`` is positive (this includes ``itermax=0``, which as in :ref:`init`
   means no limit and no storage of restart data), the iteration can be continued with :ref:`update`.

.. _update:
      
\*_update
~~~~~~~~~

It is called alternately with the matrix-vector product
in the loop and updates the solution.

Syntax

   Fortran

   .. code-block:: fortran

       CALL komega_cg_r_update(v12, v2, x, r_l, status)
       CALL komega_cg_c_update(v12, v2, x, r_l, status)
       CALL komega_cocg_update(v12, v2, x, r_l, status)
       CALL komega_bicg_update(v12, v2, v14, v4, x, r_l, status)

   C/C++

   .. code-block:: c

       komega_cg_r_update(v12, v2, x, r_l, status);
       komega_cg_c_update(v12, v2, x, r_l, status);
       komega_cocg_update(v12, v2, x, r_l, status);
       komega_bicg_update(v12, v2, v14, v4, x, r_l, status);

Parameters

   .. code-block:: fortran

      REAL(8),INTENT(INOUT) :: v12(ndim) ! (for "CG_R_update")
      COMPLEX(8),INTENT(INOUT) :: v12(ndim) ! (Other)
   ..

      The product of the residual vector (``v2``) and the matrix.
      This routine returns the 2-norm of the updated residual vector
      as a first element of this array.
      This returned value is used, for examples, for printing the convergence profile.

   .. code-block:: fortran

      REAL(8),INTENT(INOUT) :: v2(ndim) ! (for "CG_R_update")
      COMPLEX(8),INTENT(INOUT) :: v2(ndim) ! (Other)
   ..
   
      The residual vector is input and the updated residual vector is output.

   .. code-block:: fortran

      COMPLEX(8),INTENT(INOUT) :: v14(ndim) ! BiCG only
   ..

      For BiCG, on entry v14 must contain the adjoint product
      :math:`H^\dagger v_4` (not the shifted product). It is overwritten.
      For Hermitian H only, this is equal to :math:`Hv_4`.

   .. code-block:: fortran

      COMPLEX(8),INTENT(INOUT) :: v4(ndim) ! BiCG only
   ..

      The shadow residual vector is input and the updated vector is output.

   .. code-block:: fortran

      INTEGER,INTENT(OUT) :: status(3)
   ..
   
      The error code is returned.

      First component (``status(1)``)
      
         If the iteration has to stop
         (the solution is converged, ``itermax`` is reached, a breakdown occurs, or NaN/Inf appears),
         the current total number of iteration with the minus sign is returned.
         In other cases,
         this routine returns the current total number of iteration.
         The calculation is continuable only when ``status(1)`` is the positive value;
         otherwise the result is meaningless even if the calculation is continued.

      Second component (``status(2)``)
      
         ``1`` is returned if ``itermax`` is set as a finite value in the
         :ref:`init` routine and the convergence condition is not satisfied
         at the ``itermax``\ -th iteration.
         ``2`` is returned if :math:`\alpha` diverges.
         ``3`` is returned if :math:`\pi_{\rm seed}` becomes 0.
         In the case of ``COCG_update`` or ``BiCG_update``,
         ``4`` is returned if the residual vector and
         the shadow residual vector are orthogonal.
         ``5`` is returned if NaN or Inf appears (for example in the vectors given by the user).
         When it is detected before the solution is updated,
         ``x`` keeps the value of the previous iteration.
         In other cases, ``0`` is returned.

      Third component (``status(3)``)
   
         The index of the seed point is returned.
         When the iteration stops because of a breakdown or NaN/Inf found
         for a particular shift point, the index of that shift point is returned instead.

.. _getcoef:
         
\*_getcoef
~~~~~~~~~~

Get the coefficients used in the restart calculation.
To call these routines,
``itermax`` in :ref:`init` routine must not be ``0`` .

The total number of iteration (``iter_old``) used in this routine
is computed by using ``status`` which is an output of :ref:`update` as follows:

.. code-block:: fortran

   iter_old = ABS(status(1))

Syntax

   Fortran

   .. code-block:: fortran

       CALL komega_cg_r_getcoef(alpha_save, beta_save, z_seed, r_l_save)
       CALL komega_cg_c_getcoef(alpha_save, beta_save, z_seed, r_l_save)
       CALL komega_cocg_getcoef(alpha_save, beta_save, z_seed, r_l_save)
       CALL komega_bicg_getcoef(alpha_save, beta_save, z_seed, r_l_save)

   C/C++

   .. code-block:: c

       komega_cg_r_getcoef(alpha_save, beta_save, &z_seed, r_l_save);
       komega_cg_c_getcoef(alpha_save, beta_save, &z_seed, r_l_save);
       komega_cocg_getcoef(alpha_save, beta_save, &z_seed, r_l_save);
       komega_bicg_getcoef(alpha_save, beta_save, &z_seed, r_l_save);

Parameters

   .. code-block:: fortran

      REAL(8),INTENT(OUT) :: alpha_save(iter_old) ! (for "CG_R_restart", "CG_C_restart")
      COMPLEX(8),INTENT(OUT) :: alpha_save(iter_old) ! (Other)
   ..
   
      The parameters :math:`\alpha` of the (Bi)CG method at each iteration.

   .. code-block:: fortran

      REAL(8),INTENT(OUT) :: beta_save(iter_old) ! (for "CG_R_restart", "CG_C_restart")
      COMPLEX(8),INTENT(OUT) :: beta_save(iter_old) ! (Other)
   ..                   

      The parameters :math:`\beta` of the (Bi)CG method at each iteration.

   .. code-block:: fortran

      REAL(8),INTENT(OUT) :: z_seed ! (for "CG_R_restart", "CG_C_restart")
      COMPLEX(8),INTENT(OUT) :: z_seed ! (Other)
   ..                   

      Seed shift.

   .. code-block:: fortran

      REAL(8),INTENT(IN) :: r_l_save(nl,iter_old) ! ("CG_R_restart")
      COMPLEX(8),INTENT(IN) :: r_l_save(nl,iter_old) ! (Other)
   ..                   

      The projected residual vectors at each iteration.

.. _getvec:
      
\*_getvec
~~~~~~~~~

Get the residual vectors to use the restart calculation.
To call these routines,
``itermax`` in the :ref:`init` routine must not be ``0``.

Syntax

   Fortran

   .. code-block:: fortran

       CALL komega_cg_r_getvec(r_old)
       CALL komega_cg_c_getvec(r_old)
       CALL komega_cocg_getvec(r_old)
       CALL komega_bicg_getvec(r_old, r_tilde_old)

   C/C++

   .. code-block:: c

       komega_cg_r_getvec(r_old);
       komega_cg_c_getvec(r_old);
       komega_cocg_getvec(r_old);
       komega_bicg_getvec(r_old, r_tilde_old);

Parameters

   .. code-block:: fortran

      REAL(8),INTENT(OUT) :: r_old(ndim) ! (for "CG_R_getvec")
      COMPLEX(8),INTENT(OUT) :: r_old(ndim) ! (Other)
   ..

      The residual vector at the second last step in the previous calculation.

   .. code-block:: fortran

      COMPLEX(8),INTENT(OUT) :: r_tilde_old(ndim)
   ..

      The shadow residual vector at the second last step in the previous calculation.

\*_getresidual
~~~~~~~~~~~~~~

Get the values of 2-norm of the residual vector at each shift points.
These routines can be called from anywhere between :ref:`init`
and :ref:`finalize` .
These routines do not affect the calculation results.

Syntax

   Fortran

   .. code-block:: fortran

       CALL komega_cg_r_getresidual(res)
       CALL komega_cg_c_getresidual(res)
       CALL komega_cocg_getresidual(res)
       CALL komega_bicg_getresidual(res)

   C/C++

   .. code-block:: c

       komega_cg_r_getresidual(res);
       komega_cg_c_getresidual(res);
       komega_cocg_getresidual(res);
       komega_bicg_getresidual(res);

Parameters

   .. code-block:: fortran

      REAL(8),INTENT(OUT) :: res(nz)
   ..

      The values of 2-norm of the residual vector at each shift points are
      returned.
      The solution at a shift point which has converged is not updated any
      more, and the value at the iteration where it converged is returned
      (0 if it had converged long before the end of the replayed iterations
      of a restart).

komega_bicg_getdiag
~~~~~~~~~~~~~~~~~~~

Get the scalars of the most recent call of ``komega_bicg_update``
(shifted BiCG only).
It is meant for finding out where a breakdown (``status(2)`` = 2, 3, 4)
or NaN/Inf (``status(2)`` = 5) appeared.
No communication is done, so that it can be called on any process
anywhere between :ref:`init` and :ref:`finalize`;
it does not affect the calculation results.

Syntax

   Fortran

   .. code-block:: fortran

       CALL komega_bicg_getdiag(stage, iter, seed, values)

   C/C++

   .. code-block:: c

       komega_bicg_getdiag(&stage, &iter, &seed, values);

Parameters

   .. code-block:: fortran

      INTEGER,INTENT(OUT) :: stage
   ..

      How far the update went.
      ``0``: no update yet. ``2``: :math:`\rho` was computed. ``3``: :math:`\beta`.
      ``5``: the denominator of :math:`\alpha`. ``6``: :math:`\alpha`.
      ``7``: the projected residual ``r_l`` and the recurrences of the shifted equations are being checked.
      ``8``: they passed. ``9``: the data for the restart were stored and ``x`` was updated.
      ``10``: the residual vectors were updated. ``11``: seed switching. ``13``: the norm of the residual was computed.
      ``15``: the update was completed.
      When the update stops with a breakdown or NaN/Inf, this is the last stage it reached.

   .. code-block:: fortran

      INTEGER,INTENT(OUT) :: iter, seed
   ..

      The iteration of that update and the index of the seed frequency.

   .. code-block:: fortran

      COMPLEX(8),INTENT(OUT) :: values(14)
   ..

      (The number of the elements is ``KOMEGA_BICG_DIAG_VALUE_COUNT`` in ``komega.h``.)
      ``values(1)``, ``values(2)``: the inner product of the shadow residual vector and the residual vector
      (:math:`\rho`) on this process and summed over the processes.
      ``values(3)``: :math:`\beta`.
      ``values(4)``, ``values(5)``: the inner product of the shadow residual vector and
      :math:`(z_{\rm seed} - H)` times the residual vector, on this process and summed.
      ``values(6)``: the denominator of :math:`\alpha`.
      ``values(7)``, ``values(8)``: the previous and the new :math:`\alpha`.
      ``values(9)``, ``values(10)``: the first local element of the updated residual vector and
      of the updated shadow residual vector.
      ``values(11)``, ``values(12)``: the squared norm of the residual vector on this process and summed.
      ``values(13)``, ``values(14)``: :math:`z_{\rm seed}` and :math:`\pi_{\rm seed}`.
      Elements which were not computed before the update stopped are zero.

.. _finalize:
      
\*_finalize
~~~~~~~~~~~

Release memories of the arrays stored in the library.

Syntax

   Fortran

   .. code-block:: fortran

       CALL komega_cg_r_finalize()
       CALL komega_cg_c_finalize()
       CALL komega_cocg_finalize()
       CALL komega_bicg_finalize()

   C/C++

   .. code-block:: c

       komega_cg_r_finalize();
       komega_cg_c_finalize();
       komega_cocg_finalize();
       komega_bicg_finalize();

Sample codes for using shifted BiCG library
-------------------------------------------

As a typical example, the usage of shifted BiCG library is shown below.

.. code-block:: fortran

   PROGRAM my_prog
     !
     USE komega_bicg, ONLY : komega_bicg_init, komega_bicg_restart, &
     &                       komega_bicg_update, komega_bicg_getcoef, &
     &                       komega_bicg_getvec, komega_bicg_finalize
     USE solve_cc_routines, ONLY : input_size, input_restart, &
     &                             projection, &
     &                             hamiltonian_prod, generate_system, &
     &                             output_restart, output_result
     !
     IMPLICIT NONE
     !
     INTEGER,SAVE :: &
     & ndim,    & ! Size of Hilvert space
     & nz,      & ! Number of frequencies
     & nl,      & ! Number of Left vector
     & itermax, & ! Max. number of iteraction
     & iter_old   ! Number of iteraction of previous run
     !
     REAL(8),SAVE :: &
     & threshold ! Convergence Threshold
     !
     COMPLEX(8),SAVE :: &
     & z_seed ! Seed frequency
     !
     COMPLEX(8),ALLOCATABLE,SAVE :: &
     & z(:)         ! (nz): Frequency
     !
     COMPLEX(8),ALLOCATABLE,SAVE :: &
     & ham(:,:), &
     & rhs(:), &
     & v12(:), v2(:), & ! (ndim): Working vector
     & v14(:), v4(:), & ! (ndim): Working vector
     & r_l(:), & ! (nl) : Projeccted residual vector 
     & x(:,:) ! (nl,nz) : Projected result 
     !
     ! Variables for Restart
     !
     COMPLEX(8),ALLOCATABLE,SAVE :: &
     & alpha(:), beta(:) ! (iter_old) 
     !
     COMPLEX(8),ALLOCATABLE,SAVE :: &
     & r_l_save(:,:) ! (nl,iter_old) Projected residual vectors
     !
     ! Variables for Restart
     !
     INTEGER :: &
     & iter,    & ! Counter for Iteration
     & status(3)
     !
     LOGICAL :: &
     & restart_in, & ! If .TRUE., sestart from the previous result
     & restart_out   ! If .TRUE., save datas for the next run
     !
     ! Input Size of vectors, numerical conditions
     !
     CALL input_size(ndim,nl,nz)
     CALL input_condition(itermax,threshold,restart_in,restart_out)
     !
     ALLOCATE(v12(ndim), v2(ndim), v14(ndim), v4(ndim), r_l(nl), &
     &        x(nl,nz), z(nz), ham(ndim,ndim), rhs(ndim))
     !
     CALL generate_system(ndim, ham, rhs, z)
     !
     WRITE(*,*)
     WRITE(*,*) "#####  CG Initialization  #####"
     WRITE(*,*)
     !
     IF(restart_in) THEN
       !
       CALL input_restart(iter_old, zseed, alpha, beta, r_l_save)
       !
       IF(restart_out) THEN
          CALL komega_bicg_restart( &
          &    ndim, nl, nz, x, z, itermax, threshold, &
          &    status, iter_old, v2, v12, v4, v14, alpha, &
          &    beta, z_seed, r_l_save)
       ELSE
          CALL komega_bicg_restart( &
          &    ndim, nl, nz, x, z, 0, threshold, &
          &    status, iter_old, v2, v12, v4, v14, alpha, &
          &    beta, z_seed, r_l_save)
       END IF
       !
       ! These vectors were saved in BiCG routine
       !
       DEALLOCATE(alpha, beta, r_l_save)
       !
       IF(status(1) /= 0) GOTO 10
       !
     ELSE
        !
        ! Generate Right Hand Side Vector
        !
        v2(1:ndim) = rhs(1:ndim)
        v4(1:ndim) = v2(1:ndim)
        !
        IF(restart_out) THEN
           CALL komega_bicg_init(ndim, nl, nz, x, z, itermax, threshold)
        ELSE
           CALL komega_bicg_init(ndim, nl, nz, x, z, 0, threshold)
        END IF
        !
     END IF
     !
     ! BiCG Loop
     !
     WRITE(*,*)
     WRITE(*,*) "#####  CG Iteration  #####"
     WRITE(*,*)
     !
     DO iter = 1, itermax
        !
        ! Projection of Residual vector into the space
        ! spaned by left vectors
        !
        r_l(1:nl) = projection(v2(1:nl))
        !
        ! Matrix-vector product
        !
        CALL hamiltonian_prod(Ham, v2, v12)
        ! This example assumes Hermitian Ham. For general Ham,
        ! replace the next call by the adjoint product H^dagger*v4.
        CALL hamiltonian_prod(Ham, v4, v14)
        !
        ! Update result x with BiCG
        !
        CALL komega_bicg_update(v12, v2, v14, v4, x, r_l, status)
        !
        WRITE(*,'(a,i,a,3i,a,e15.5)') "lopp : ", iter, &
        &                             ", status : ", status(1:3), &
        &                             ", Res. : ", DBLE(v12(1))
        IF(status(1) < 0) EXIT
        !
     END DO
     !
     IF(status(2) == 0) THEN
        WRITE(*,*) "  Converged in iteration ", ABS(status(1))
     ELSE IF(status(2) == 1) THEN
        WRITE(*,*) "  Not Converged in iteration ", ABS(status(1))
     ELSE IF(status(2) == 2) THEN
        WRITE(*,*) "  Alpha becomes infinity", ABS(status(1))
     ELSE IF(status(2) == 3) THEN
        WRITE(*,*) "  Pi_seed becomes zero", ABS(status(1))
     ELSE IF(status(2) == 4) THEN
     WRITE(*,*) "  Residual & Shadow residual are orthogonal", &
     &          ABS(status(1))
     END IF
     !
     ! Total number of iteration
     !
     iter_old = ABS(status(1))
     !
     ! Get these vectors for restart in the Next run
     !
     IF(restart_out) THEN
        !
        ALLOCATE(alpha(iter_old), beta(iter_old), r_l_save(nl,iter_old))
        !
        CALL komega_bicg_getcoef(alpha, beta, z_seed, r_l_save)
        CALL komega_bicg_getvec(v12,v14)
        !
        CALL output_restart(iter_old, z_seed, alpha, beta, &
        &                   r_l_save, v12, v14)
        !
        DEALLOCATE(alpha, beta, r_l_save)
        !     
     END IF
     !
   10 CONTINUE
     !
     ! Deallocate all intrinsic vectors
     !
     CALL komega_bicg_finalize()
     !
     ! Output to a file
     !
     CALL output_result(nl, nz, z, x, r_l)
     !
     DEALLOCATE(v12, v2, v14, v4, r_l, x, z)
     !
     WRITE(*,*)
     WRITE(*,*) "#####  Done  #####"
     WRITE(*,*)
     !
   END PROGRAM my_prog


.. _cwrapper:

Convenience layer for C/C++ (komega_wrap.h)
-------------------------------------------

``komega_wrap.h`` is a header-only layer on top of the shifted BiCG routines
for C/C++ programs. It contains only ``static inline`` functions which call
the routines above, so no additional library is needed.
It runs the whole sequence of :ref:`init` (or :ref:`restart`), :ref:`update`,
:ref:`getcoef`, :ref:`getvec` and :ref:`finalize`;
the user supplies the matrix-vector products as callback functions.

.. code-block:: c

   #include <mpi.h>          /* only for MPI programs; before komega_wrap.h */
   #include "komega_wrap.h"

   /* out = H v and out = H^dagger v (products without the shift) */
   void my_matvec(const double _Complex *v, double _Complex *out, void *ctx);
   void my_matvec_dagger(const double _Complex *v, double _Complex *out, void *ctx);
   /* r_l[i] = <l_i|v>, i = 0, ..., nl-1 */
   void my_project(const double _Complex *v, double _Complex *r_l, void *ctx);

   komega_bicg_problem p = {0};
   komega_bicg_state state = {0};   /* restart data; optional */
   int code, iter;

   p.ndim = ndim;                   /* long; checked against the range of int */
   p.nl = nl;
   p.nz = nz;
   p.z = z;
   p.itermax = itermax;
   p.threshold = threshold;
   p.matvec = my_matvec;
   p.matvec_dagger = my_matvec_dagger;
   p.project = my_project;          /* NULL: the first nl components */
   p.ctx = &my_data;                /* passed to the callbacks */
   komega_bicg_set_comm(&p, MPI_COMM_WORLD);   /* only for MPI programs */

   code = komega_bicg_solve(&p, rhs, x, &state, residual, &iter);
   if (code != KOMEGA_CONVERGED)
     printf("%s\n", komega_status_message(code));

   /* Continue the same run for at most p.itermax more iterations */
   code = komega_bicg_solve(&p, NULL, x, &state, residual, &iter);

   /* Solutions at other shifts without any matrix-vector product */
   p.nz = nz_new;
   p.z = z_new;
   code = komega_bicg_recalc(&p, &state, x_new, residual_new);

   komega_bicg_state_free(&state);

-  Arguments: ``z`` is ``double _Complex[nz]``, ``rhs`` is ``double _Complex[ndim]``,
   ``x`` is ``double _Complex[nl * nz]`` and ``residual`` is ``double[nz]``
   (the 2-norm of the residual vector at each shift).
   ``komega_bicg_solve`` returns the projected solutions in
   ``x[i + nl * k]`` (``i``: component, ``k``: shift).
   ``state``, ``residual`` and ``iter`` can be ``NULL`` when they are not needed
   (``residual`` also in ``komega_bicg_recalc``).

-  ``komega_bicg_solve`` starts a new run from ``rhs`` when ``state`` is ``NULL`` or empty
   (initialized with ``= {0}``, or after ``komega_bicg_state_free``).
   When ``state`` holds the data of a previous call, that run is continued:
   ``rhs`` is not used, ``ndim``, ``nl`` and the projection must be those of the saved run,
   and ``x`` is recomputed from the saved data before the iteration goes on.
   ``p.itermax`` (at least 1) is the number of iterations of one call, and
   ``iter`` returns the total number including those of the previous calls.
   Call ``komega_bicg_state_free`` before using the same ``state`` for another problem,
   and when the data are no longer needed.

-  ``komega_bicg_recalc`` uses ``ndim``, ``nl``, ``nz``, ``z``, ``threshold`` and the communicator
   of the problem description; the callbacks and ``itermax`` are not used.

-  The interface uses the C99 type ``double _Complex``.
   In C++ this type is an extension of the compiler (GCC and Clang provide it);
   an array of ``std::complex<double>`` has the same layout
   and can be passed with ``reinterpret_cast<double _Complex *>``.

-  The returned value is one of the following.
   ``komega_status_message`` gives the corresponding message.

   .. list-table::
      :header-rows: 1

      * - Name
        - Value
        - Meaning
      * - ``KOMEGA_CONVERGED``
        - 0
        - Converged.
      * - ``KOMEGA_ITERMAX``
        - 1
        - Not converged within ``itermax`` iterations.
      * - ``KOMEGA_ALPHA_DIVERGED``
        - 2
        - Breakdown: :math:`\alpha` diverged.
      * - ``KOMEGA_PI_SEED_ZERO``
        - 3
        - Breakdown: :math:`\pi_{\rm seed}` became 0.
      * - ``KOMEGA_SHADOW_ORTHOGONAL``
        - 4
        - Breakdown: the residual vector is orthogonal to the shadow residual vector.
      * - ``KOMEGA_NONFINITE``
        - 5
        - NaN or Inf appeared.
      * - ``KOMEGA_ERR_ARG``
        - -1
        - Invalid argument (e.g. ``ndim`` larger than ``INT_MAX``). The library was not called.
      * - ``KOMEGA_ERR_NOMEM``
        - -2
        - Memory allocation failed.

-  Restart data are stored in ``komega_bicg_state`` for any ``nl``
   when the returned value is ``KOMEGA_CONVERGED`` or ``KOMEGA_ITERMAX``.
   Its members are ``iter``, ``z_seed``, ``alpha[iter]``, ``beta[iter]``,
   ``r_l[nl*iter]``, ``v2[ndim]``, ``v12[ndim]``, ``v4[ndim]`` and ``v14[ndim]``;
   ``ndim`` and ``nl`` are members, too.
   To keep the data in a file, write ``ndim``, ``nl``, ``iter``, ``z_seed`` and the contents of the arrays.
   To read them back, call ``komega_bicg_state_alloc(&state, ndim, nl, iter)``
   for a ``state`` which was initialized with ``= {0}``
   (it returns ``KOMEGA_CONVERGED`` on success and sets ``ndim``, ``nl`` and ``iter``),
   then set ``state.z_seed`` and fill the arrays.

-  ``komega_bicg_recalc`` cannot extend the saved iterations.
   It returns ``KOMEGA_ITERMAX`` if a new shift is not converged with them.

-  In an MPI program, ``ndim`` is the local dimension,
   the callbacks act on the local part of the vectors,
   and the projection callback (which must not be ``NULL``) has to return the globally reduced values.
   All processes have to call the functions together.
   An invalid argument or a failed allocation on one process is reported on all of them
   (``KOMEGA_ERR_ARG`` / ``KOMEGA_ERR_NOMEM``), and none of them enters the solver;
   this needs ``<mpi.h>`` to be included before ``komega_wrap.h``.

-  Only one calculation of this library (of any of the four methods) can be active at a time
   because the library keeps its state in global variables shared by them.
   The callbacks must not call any routine of this library.

.. _ss:

Sakurai-Sugiura method (libkomega_ss)
-------------------------------------

The following two routines compute the eigenvalues of :math:`{\hat H}` inside a circle
on the complex plane and their weights
from the projected solutions of the shifted solvers (see :ref:`ssalgorithm`).
They are in a separate library, ``libkomega_ss``, which has to be linked
in addition to ``libkomega`` (``-lkomega_ss -lkomega``) and which needs LAPACK.
The Fortran module is ``komega_ss``; the prototypes for C/C++ are in ``komega.h``.
These routines keep no internal state and do not communicate:
they can be called at any time and, in an MPI program, on any process
(the input ``g`` must be the globally reduced projection).

The procedure is as follows.

#. Get the quadrature points ``z(1:nq)`` on the circle with ``komega_ss_points``.
#. Solve :math:`(z_j - {\hat H}) {\boldsymbol x}_j = {\boldsymbol v}_b` for all the points at once
   with ``komega_bicg_*`` or ``komega_cocg_*`` (``nz = nq``, the shifts are ``z``),
   with the projection ``r_l(a)`` :math:`= {\boldsymbol u}_a^\dagger {\boldsymbol r}` (``a = 1, ..., nl``).
   For the block version (``nl > 1``) repeat this for the right-hand sides
   :math:`{\boldsymbol v}_1, \ldots, {\boldsymbol v}_{nl}`.
   The projected solutions ``x(1:nl,1:nq)`` are ``g(1:nl,b,1:nq)``.
#. Call ``komega_ss_eig``.

komega_ss_points
~~~~~~~~~~~~~~~~

Syntax

   Fortran

   .. code-block:: fortran

       CALL komega_ss_points(nq, center, radius, z)

   C/C++

   .. code-block:: c

       komega_ss_points(&nq, &center, &radius, z);

Parameters

   .. code-block:: fortran

      INTEGER,INTENT(IN) :: nq
   ..

      The number of the quadrature points; 16 - 32 when the eigenvalues are well separated
      from the circle, more (e.g. 64 - 128) when many eigenvalues lie close to it.
      More points do not increase the number of the matrix-vector products per iteration of the solver
      (see :ref:`tutorialss`).

   .. code-block:: fortran

      COMPLEX(8),INTENT(IN) :: center
      REAL(8),INTENT(IN) :: radius
   ..

      The center :math:`\gamma` and the radius :math:`\rho` of the circle.

   .. code-block:: fortran

      COMPLEX(8),INTENT(OUT) :: z(nq)
   ..

      The quadrature points
      :math:`z_j = \gamma + \rho \exp[2 \pi i (j - 1/2) / n_q]`.

komega_ss_eig
~~~~~~~~~~~~~

Syntax

   Fortran

   .. code-block:: fortran

       CALL komega_ss_eig(nq, nl, center, radius, g, nmom, tol, neig, eig, weight, status)

   C/C++

   .. code-block:: c

       komega_ss_eig(&nq, &nl, &center, &radius, g, &nmom, &tol, &neig, eig, weight, status);

Parameters

   .. code-block:: fortran

      INTEGER,INTENT(IN) :: nq
      COMPLEX(8),INTENT(IN) :: center
      REAL(8),INTENT(IN) :: radius
   ..

      The same values as those given to ``komega_ss_points``.

   .. code-block:: fortran

      INTEGER,INTENT(IN) :: nl
   ..

      The number of the projection vectors and of the right-hand sides.
      ``1`` is the ordinary method. With ``nl > 1`` (block version),
      eigenvalues up to ``nl``-fold degeneracy are resolved.

   .. code-block:: fortran

      COMPLEX(8),INTENT(IN) :: g(nl,nl,nq)
   ..

      ``g(a,b,j)`` :math:`= {\boldsymbol u}_a^\dagger (z_j - {\hat H})^{-1} {\boldsymbol v}_b`.
      In C/C++ (indices from 0) this element is ``g[a + nl*(b + nl*j)]``,
      and ``weight(a,b,i)`` below is ``weight[a + nl*(b + nl*i)]``.

   .. code-block:: fortran

      INTEGER,INTENT(IN) :: nmom
   ..

      The number of the (block) moments. The size of the Hankel matrices is ``nl*nmom``,
      which must be larger than the number of the eigenvalues inside and near the circle.
      ``2*nmom`` must not exceed ``nq``.

   .. code-block:: fortran

      REAL(8),INTENT(IN) :: tol
   ..

      The singular values of the Hankel matrix which are not larger than
      ``tol`` times the largest one are dropped (:math:`0 \le` ``tol`` :math:`< 1`; e.g. ``1d-12``).
      The Hankel matrix is that of ``g(a,b,:)`` multiplied by :math:`2^{p_a + q_b}`.
      The integers :math:`p_a`, :math:`q_b` are chosen so that the non-zero elements are of the order one
      (they minimize the sum of :math:`(\log_2 |g_{ab}| + p_a + q_b)^2`,
      :math:`|g_{ab}|` being the largest element of ``g(a,b,:)``, and are rounded to integers).
      Therefore the result does not depend on the lengths of
      :math:`{\boldsymbol u}_a` and :math:`{\boldsymbol v}_b`.
      Whatever ``tol`` is, the singular values which are not larger than
      ``nl*nmom`` :math:`\times` ``(2*nmom+2)`` :math:`\times \varepsilon \times g_{\rm max}`
      are dropped as well (:math:`\varepsilon`: the machine epsilon,
      :math:`g_{\rm max}`: the largest element of the scaled ``g``).
      This is the level of the rounding error of the moments: ``tol = 0`` means this level.
      If all the moments are below it (for example when ``g`` is a constant),
      the rank and ``neig`` are 0;
      an eigenvalue outside the circle which is not negligible (see Remarks) still counts in the rank.
      A pole whose residue is below this level relative to the other elements
      of the scaled ``g`` cannot be found.

   .. code-block:: fortran

      INTEGER,INTENT(OUT) :: neig
   ..

      The number of the eigenvalues found inside the circle.

   .. code-block:: fortran

      COMPLEX(8),INTENT(OUT) :: eig(nl*nmom)
   ..

      The eigenvalues (the first ``neig`` elements) in the ascending order of the real part.

   .. code-block:: fortran

      COMPLEX(8),INTENT(OUT) :: weight(nl,nl,nl*nmom)
   ..

      ``weight(a,b,i)`` is the residue of ``g(a,b)`` at ``eig(i)``;
      for a Hermitian :math:`{\hat H}` it is
      :math:`\langle {\boldsymbol u}_a | \phi_i \rangle \langle \phi_i | {\boldsymbol v}_b \rangle`
      with the eigenvector :math:`\phi_i`.
      A degenerate eigenvalue appears as many times as it is resolved
      (once with ``nl = 1``), and only the sum of the weights of its copies is meaningful.

   .. code-block:: fortran

      INTEGER,INTENT(OUT) :: status(2)
   ..

      ``status(1)``: ``0`` for success, ``1`` if an argument is invalid,
      ``2`` if LAPACK failed or a result overflowed, and ``3`` if NaN or Inf is in the input.
      ``neig`` is 0 unless ``status(1)`` is 0.

      ``status(2)``: the numerical rank of the Hankel matrix.
      If it equals ``nl*nmom``, the Hankel matrix may be too small
      and ``nmom`` (or ``nl``) should be increased.

Remarks

-  An eigenvalue outside the circle at the scaled distance
   :math:`|\xi| = |\lambda - \gamma| / \rho > 1` still enters the moments
   with the factor :math:`1 / (1 + \xi^{n_q})`.
   Those close to the circle therefore use up a part of the ``nl*nmom`` dimensions;
   they are computed as well and then discarded.
   Choose the circle so that its boundary does not pass close to an eigenvalue.
-  The eigenvectors are not computed.
-  The accuracy is limited by that of ``g``: use a tight convergence threshold in the solver.
-  No error code tells that ``nmom`` or ``nq`` is too small.
   The result must not be trusted when ``status(2)`` equals ``nl*nmom``;
   compare the eigenvalues obtained with other ``nmom`` and ``nq``.
   :ref:`tutorialss` shows this with an example.
-  **The accuracy can fall with the number of eigenvalues inside the circle, and nothing signals it.**
   The following numbers were measured for a model given exactly,

   .. math::

      g_{ab}(z) = \sum_i \frac{a^{(i)}_a a^{(i)*}_b}{z - \lambda_i},

   on the circle of center 0 and radius 1 with ``nq`` = 128, ``nmom`` = 32 and ``tol`` = :math:`10^{-12}`,
   for real :math:`\lambda_i` at equal distances from -0.8 to 0.8.
   For ``nl`` = 1 all the weights are 1; for ``nl`` > 1 the components of :math:`{\boldsymbol a}^{(i)}`
   are independent complex normal random numbers of unit variance, and the median of five sets is given.
   The table shows the largest error of the eigenvalues in units of the radius,
   against the number of eigenvalues per channel (their number divided by ``nl``).
   These are measurements for this model, not bounds for other problems.

   .. csv-table::
      :header: "eigenvalues per channel", "``nl`` = 1", "``nl`` = 2", "``nl`` = 3", "``nl`` = 4"

      2, 4e-16, 1e-15, 1e-15, 4e-15
      4, 8e-15, 2e-13, 1e-12, 2e-13
      6, 1e-12, 2e-11, 5e-11, 8e-11
      8, 1e-10, 5e-09, 5e-09, 2e-08
      10, 2e-08, 6e-07, 2e-06, 4e-06

   In these runs:

   -  the error grew by about one digit for each further eigenvalue per channel;
   -  the relative errors of the weights were 1 to 40 times the errors of the eigenvalues;
   -  ``status(1)`` was 0, and the rank ``status(2)`` was the number of eigenvalues, below ``nl*nmom``;
   -  the pairs (``nq``, ``nmom``) = (32, 8), (64, 16), (64, 32), (128, 64) and (256, 64)
      (those with ``nl*nmom`` larger than the number of eigenvalues) gave the same medians within a factor of 4.
      With ``nmom`` = 64, one of the 40 eigenvalues of the last row for ``nl`` = 4 was not returned
      in two of the five sets (rank 39, error of 4e-02).

   With ``nl`` = 1, 12 eigenvalues gave 3e-06; with 14 and 16 eigenvalues only 13 and 14 were returned
   (errors of 6e-02 and 7e-02).
   Variations of the case of 8 eigenvalues with ``nl`` = 1 (1e-10 in the table):

   -  eigenvalues from :math:`-s` to :math:`s`: 4e-09 for :math:`s` = 0.6, 1e-06 for 0.4, 3e-02 for 0.2;
   -  weights :math:`10^{-d u_i}` with random :math:`u_i` uniform in [0, 1],
      the first weight 1 and the last :math:`10^{-d}` (median of five sets):
      4e-10, 3e-08, 2e-06 and 2e-01 for :math:`d` = 2, 4, 6 and 8;
   -  random positions, uniform in [-0.85, 0.85] with distances of at least 0.3 / (number of eigenvalues):
      median of 20 sets 2e-08 and worst 1e-06 (9e-07 and 2e-02 with 10 eigenvalues);
   -  other parameters: for ``nq`` = 32 to 512, ``nmom`` = 9 to 128 and ``tol`` = 0 to :math:`10^{-8}`
      the error stayed between 3e-11 and 5e-10.
      Increasing ``nq`` or ``nmom`` or changing ``tol`` did not recover the accuracy;
      these parameters still decide the quadrature error and the rank as described in the preceding remarks;
   -  one to four additional eigenvalues outside the circle at 1.05 to 3 (weight 1): 1e-10 to 4e-10
      (well separated from those inside, and with ``nq`` = 128 and ``nmom`` = 32, which leave room for them).

   A status of 0, a rank below ``nl*nmom`` and the agreement of the results of different ``nmom`` and ``nq``
   (preceding remark) can therefore all fail to reveal this loss.
   What helped in these experiments:

   -  fewer eigenvalues in the circle, which fill it (several small circles in place of a large one);
   -  more channels, provided that their vectors are independent.
      For 24 eigenvalues in one circle the error was 5e-02 for ``nl`` = 1 (16 eigenvalues returned),
      4e-02 for ``nl`` = 2, 5e-09 for ``nl`` = 3 and 8e-11 for ``nl`` = 4 (medians as in the table).
      A second channel with the same or a proportional vector changed nothing
      (1e-10 for 8 eigenvalues, against 2e-13 with an independent random vector).
      The right-hand sides can be solved together with :ref:`block`;
   -  as a test, the same eigenvalues from a second circle with another center and radius.
      This was tried with the center 0.07 and the radius 1.05 (same ``nq`` and ``nmom``) for the models above
      (4 to 12 eigenvalues for ``nl`` = 1, 8 to 40 for ``nl`` = 2 to 4),
      matching each computed eigenvalue with the nearest one of the second circle.
      For 91 % of the 1289 eigenvalues with a true error above :math:`10^{-13}`,
      the difference between the two estimates of the same eigenvalue was between 1/10 and 10 times the true error;
      for 4 % of them the true error was more than 10 times the difference, 9e+03 times at most.
      It is an indication, not a bound.
      The difference of the weights is a weaker test (between 1/10 and 10 times the true error for 90 %,
      but the true error was up to 2e+07 times larger).

   A reason is given in :ref:`ssalgorithm`.

.. _kpm:

Kernel polynomial method
------------------------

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
