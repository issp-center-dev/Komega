.. _solverobjects:

Solver objects of the shifted BiCG method (experimental)
=========================================================

.. warning::

   The routines of this page are **experimental**: they were added after version 3.0.0,
   and their names, arguments and codes may change before the next release.
   The routines of :ref:`usage` (``komega_bicg_init``, ...) are unchanged, and programs which use them
   need no change.

The routines of :ref:`usage` keep the state of the calculation inside the library,
so that a process can have only one solve at a time (see :ref:`solverstate`).
The routines of this page do the same iteration on an **object** which the calling program owns:

- several solves can be in progress in one process, advanced in any order,
  also together with a solve of ``komega_bicg_init``;
- no call ends the program: invalid arguments, a call which is not allowed and a failed allocation
  are reported by a code;
- after a failure the object is destroyed and a new one is created; nothing else has to be cleaned up;
- different objects can be used by different threads in any build of the library
  (``--enable-threadsafe`` is not needed for them);
- ``komega_bicg_green`` runs a whole solve with the matrix-vector products given as functions,
  which can report an error; with MPI an error on one process stops all of them.

Only the shifted BiCG method has objects in this version.
The results are the same numbers as those of ``komega_bicg_update``: the two interfaces run the same code.

The example programs are ``example/c/green_pair.c`` and ``example/fortran/green_pair.F90``
(:ref:`tutorialobjects`).

.. _solverobjects_life:

Life of an object
-----------------

.. list-table::
   :header-rows: 1
   :widths: 18 40 42

   * - State
     - Reached by
     - Allowed
   * - ``KOMEGA_SOLVER_NONE`` (0)
     - A handle which is ``NULL`` (C), a variable which was never created or was destroyed (Fortran)
     - ``create``, ``restart``, ``destroy`` (does nothing), ``getstate``, ``agree`` (returns ``|code|``), ``getdiag`` (Fortran only)
   * - ``KOMEGA_SOLVER_READY`` (1)
     - ``create``; ``restart`` which returned ``status(1) >= 0``
     - ``step``, the queries, ``destroy``
   * - ``KOMEGA_SOLVER_RUNNING`` (2)
     - ``step`` which returned ``status(1) > 0``
     - ``step``, the queries, ``destroy``
   * - ``KOMEGA_SOLVER_STOPPED`` (3)
     - ``step`` or ``restart`` which returned ``status(1) < 0`` with the code 0 (converged) or 1 (``itermax``)
     - The queries, ``destroy``; ``step`` returns the same status again
   * - ``KOMEGA_SOLVER_FAILED`` (4)
     - ``step`` or ``restart`` with a code from 2 to 5 (breakdown, NaN or Inf)
     - The queries, ``destroy``; ``step`` returns the same status again

- ``create`` and ``restart`` need an object in the state ``KOMEGA_SOLVER_NONE``.
  On an object in another state they return -1 and leave the object as it is.
- ``create`` either succeeds, or returns a code and leaves nothing allocated; ``x`` is not touched then.
- The shifts ``z`` and ``threshold`` must be finite numbers (-1 otherwise).
- ``destroy`` is valid in every state and any number of times.
- ``status`` has the meaning of :ref:`update`.
  ``x`` is treated as there: a failure found before the update of an iteration leaves it at the values of the last completed iteration.

Return codes of the routines (``info`` in Fortran):

.. list-table::
   :header-rows: 1
   :widths: 35 65

   * - Code
     - Meaning
   * - 0
     - Success
   * - ``KOMEGA_SOLVER_ERR_ARG`` (-1)
     - Invalid argument, or the call is not allowed in the state of the object. Nothing was changed (``restart`` sets its ``status`` to -1, the code, 0).
   * - ``KOMEGA_SOLVER_ERR_MEMORY`` (-2)
     - An allocation failed. Nothing is left allocated.

.. _solverobjects_c:

C interface
-----------

The prototypes are in ``komega.h``. The integer and real input scalars are passed by value, unlike in the routines of :ref:`usage`
(``z_seed`` of ``restart`` is passed by address, as the other complex data).
The object is an opaque handle, ``komega_bicg_solver *``, which must be ``NULL`` before ``create``.

.. code-block:: c

   #include "komega.h"

   komega_bicg_solver *s = NULL;
   int info, status[3] = {0, 0, 0};

   info = komega_bicg_solver_create(&s, ndim, nl, nz, x, z, itermax, threshold, comm);
   if (info != 0) { /* -1 or -2; s is still NULL */ }

   /* v2 = right-hand side, v4 = shadow vector (for example the same vector) */
   while (status[0] >= 0) {
     /* r_l = projection of v2,  v12 = H v2,  v14 = H^dagger v4 */
     komega_bicg_solver_step(s, v12, v2, v14, v4, x, r_l, status);
   }
   komega_bicg_solver_destroy(&s);   /* s is NULL again */

.. code-block:: c

   int komega_bicg_solver_create(komega_bicg_solver **s, int64_t ndim, int nl, int nz,
                                 double _Complex *x, const double _Complex *z,
                                 int itermax, double threshold, const int *comm);
   int komega_bicg_solver_restart(komega_bicg_solver **s, int64_t ndim, int nl, int nz,
                                  double _Complex *x, const double _Complex *z,
                                  int itermax, double threshold, int *status, int iter_old,
                                  double _Complex *v2, double _Complex *v12,
                                  double _Complex *v4, double _Complex *v14,
                                  const double _Complex *alpha_save,
                                  const double _Complex *beta_save,
                                  const double _Complex *z_seed,
                                  const double _Complex *r_l_save, const int *comm);
   void komega_bicg_solver_step(komega_bicg_solver *s, double _Complex *v12,
                                double _Complex *v2, double _Complex *v14,
                                double _Complex *v4, double _Complex *x,
                                const double _Complex *r_l, int *status);
   int komega_bicg_solver_getcoef(komega_bicg_solver *s, double _Complex *alpha_save,
                                  double _Complex *beta_save, double _Complex *z_seed,
                                  double _Complex *r_l_save);
   int komega_bicg_solver_getvec(komega_bicg_solver *s, double _Complex *r_old,
                                 double _Complex *r_tilde_old);
   int komega_bicg_solver_getresidual(komega_bicg_solver *s, double *res);
   int komega_bicg_solver_getdiag(komega_bicg_solver *s, int *stage, int *iter, int *seed,
                                  double _Complex *values);
   int komega_bicg_solver_getstate(komega_bicg_solver *s, int *iter, int *status);
   int komega_bicg_solver_agree(komega_bicg_solver *s, int code);
   void komega_bicg_solver_destroy(komega_bicg_solver **s);

-  The arrays, ``itermax``, ``threshold`` and ``status`` are those of :ref:`init`, :ref:`restart`, :ref:`update`,
   :ref:`getcoef`, :ref:`getvec`, :ref:`getresidual` and :ref:`getdiag` of the shifted BiCG method.
-  ``ndim`` is the (local) dimension as a 64-bit integer. At present it must not exceed ``INT_MAX`` (-1 otherwise).
-  ``komega_bicg_solver_restart``: ``iter_old`` must be 1 or more (-1 otherwise; ``create`` starts a solve without
   iterations to replay). After the return value 0 the object exists, also when the replay of the
   restart data stopped (``status[0] < 0``): it must be destroyed. After another return value ``*s`` is unchanged
   (``NULL`` if it was ``NULL``) and ``status`` is ``{-1, return value, 0}``.
-  ``komega_bicg_solver_step`` with ``s == NULL`` returns ``status = {-1, -1, 0}``.
-  ``komega_bicg_solver_getcoef`` returns -1 for an object created with ``itermax = 0`` (no restart data are kept).
   The number of stored iterations is the ``iter`` of ``komega_bicg_solver_getstate``.
-  ``komega_bicg_solver_getstate`` returns the state (``KOMEGA_SOLVER_NONE`` for ``NULL``),
   the number of iterations done and the ``status`` of the last ``restart`` or ``step``.
   ``iter`` and ``status`` must not be ``NULL``.
-  ``komega_bicg_solver_getdiag`` returns the diagnostics of the last iteration **of this object** (-1 for ``NULL``).
   ``komega_bicg_getdiag`` (:ref:`getdiag`) reports only the solve of ``komega_bicg_init``.
-  ``komega_bicg_solver_agree`` returns 0 if ``code`` is 0 on all the processes of the communicator of the object,
   and otherwise the largest ``|code|`` among them (without MPI, and for ``NULL``: ``|code|``).
   ``INT_MIN``, which has no absolute value, counts as ``INT_MAX``.
   It is a collective call. A program which writes the loop itself uses it to let all the processes
   leave the loop together when, for example, its matrix-vector product failed on one of them.
-  ``komega_bicg_solver_destroy`` sets ``*s`` to ``NULL``. It makes no MPI call.
-  A handle is not checked beyond ``NULL``. Using a copy of a handle after ``destroy``, or destroying such a copy,
   is an error of the calling program which the library cannot detect.

.. _solverobjects_fortran:

Fortran interface
-----------------

The module is ``komega_bicg``; the object is a variable of ``TYPE(komega_bicg_solver)``,
whose components are private. A variable which was never given to ``create`` is in the state ``KOMEGA_SOLVER_NONE``.
The routines follow the rules of :ref:`solverobjects_c`; only the differences are listed below.

.. code-block:: fortran

   USE ISO_C_BINDING, ONLY : C_INT64_T
   USE komega_bicg, ONLY : komega_bicg_solver, komega_bicg_solver_create, &
   &                       komega_bicg_solver_step, komega_bicg_solver_destroy

   TYPE(komega_bicg_solver) :: s
   INTEGER :: info, status(3)

   CALL komega_bicg_solver_create(s, INT(ndim, C_INT64_T), nl, nz, x, z, itermax, threshold, info)
   IF(info /= 0) STOP "create failed"   ! -1 or -2
   status(1:3) = 0
   DO WHILE(status(1) >= 0)
      ! r_l = projection of v2,  v12 = H v2,  v14 = H^dagger v4
      CALL komega_bicg_solver_step(s, v12, v2, v14, v4, x, r_l, status)
   END DO
   CALL komega_bicg_solver_destroy(s)

.. code-block:: fortran

   CALL komega_bicg_solver_create(s, ndim, nl, nz, x, z, itermax, threshold, info, comm)
   CALL komega_bicg_solver_restart(s, ndim, nl, nz, x, z, itermax, threshold, status, &
   &                               iter_old, v2, v12, v4, v14, alpha_save, beta_save, &
   &                               z_seed, r_l_save, info, comm)
   CALL komega_bicg_solver_step(s, v12, v2, v14, v4, x, r_l, status)
   CALL komega_bicg_solver_getcoef(s, alpha_save, beta_save, z_seed, r_l_save, info)
   CALL komega_bicg_solver_getvec(s, r_old, r_tilde_old, info)
   CALL komega_bicg_solver_getresidual(s, res, info)
   CALL komega_bicg_solver_getdiag(s, stage, iter, seed, values)
   CALL komega_bicg_solver_getstate(s, state, iter, status)
   code_all = komega_bicg_solver_agree(s, code)
   CALL komega_bicg_solver_destroy(s)

-  ``ndim`` is ``INTEGER(C_INT64_T)``; the other integers are default integers. ``comm`` is optional
   (its keyword is ``comm``, also in ``komega_bicg_green``).
-  ``komega_bicg_solver_getdiag`` has no ``info``. The diagnostics of the last iteration stay in the variable after ``destroy``,
   until it is created again.
-  ``info`` and the states are those of :ref:`solverobjects_life`; the constants ``KOMEGA_SOLVER_NONE``, ...,
   ``KOMEGA_SOLVER_ERR_ARG``, ``KOMEGA_SOLVER_ERR_MEMORY`` and ``KOMEGA_SOLVER_CALLBACK_FAILED`` are public in the module.
-  The object holds allocatable arrays. Fortran releases them when a local variable goes out of scope,
   so that a forgotten ``destroy`` of a local object leaks nothing; an object with ``SAVE`` or in a module stays until ``destroy``.
-  Do not copy an object by assignment (``s2 = s1``): this is not supported.

.. _solverobjects_green:

The whole solve with products given as functions
------------------------------------------------

``komega_bicg_green`` computes the projected solutions ``x`` of
:math:`(z_k {\hat I} - {\hat H}) {\boldsymbol x}_k = {\boldsymbol b}` for all the shifts.
It creates an object of its own, runs the loop and destroys the object,
so that it can be called while other solves are in progress, also from inside a matrix-vector product.

.. code-block:: c

   typedef int (*komega_matvec_cb)(void *ctx, int64_t ndim, const double _Complex *v,
                                   double _Complex *hv);
   typedef int (*komega_project_cb)(void *ctx, int64_t ndim, int nl,
                                    const double _Complex *v, double _Complex *r_l);

   int komega_bicg_green(int64_t ndim, int nl, int nz, const double _Complex *z,
                         const double _Complex *rhs, double _Complex *x, int itermax,
                         double threshold, komega_matvec_cb matvec,
                         komega_matvec_cb matvec_adj, komega_project_cb project,
                         void *ctx, double *res, int *status, int *cb_code,
                         const int *comm);

.. code-block:: fortran

   CALL komega_bicg_green(ndim, nl, nz, z, rhs, x, itermax, threshold, matvec, matvec_adj, &
   &                      status, project, ctx, res, cb_code, comm)

.. list-table::
   :header-rows: 1
   :widths: 22 78

   * - Argument
     - Meaning
   * - ``ndim``, ``nl``, ``nz``, ``z``, ``threshold``
     - As in :ref:`init`. ``ndim`` is a 64-bit integer (``INTEGER(C_INT64_T)`` in Fortran).
   * - ``rhs``
     - The right-hand side :math:`{\boldsymbol b}` (``ndim`` elements). The shadow vector is the same vector.
   * - ``x``
     - Output, ``nl * nz`` elements: the projected solutions, as in :ref:`update`.
   * - ``itermax``
     - The largest number of iterations, 1 or more.
   * - ``matvec``, ``matvec_adj``
     - ``hv`` :math:`= {\hat H}{\boldsymbol v}` and ``hv`` :math:`= {\hat H}^\dagger{\boldsymbol v}`.
       ``hv`` must be overwritten (not added to). They return 0, or another value for an error.
   * - ``project``
     - ``r_l[i]`` :math:`= \langle l_i | {\boldsymbol v} \rangle`; with MPI the value reduced over the processes.
       ``NULL`` (absent in Fortran): the first ``nl`` components of ``v``, which is allowed only without a communicator
       (not with ``MPI_COMM_SELF`` either) and needs ``nl <= ndim``.
   * - ``ctx``
     - A pointer which is passed to the three functions as it is (``TYPE(C_PTR)`` in Fortran, for example ``C_LOC`` of a variable with ``TARGET``).
       May be ``NULL`` / absent (the functions then receive ``NULL`` / ``C_NULL_PTR``).
   * - ``res``
     - Output, may be ``NULL`` / absent: the residual norm of every shift (:ref:`getresidual`).
   * - ``status``
     - Output (may be ``NULL`` in C; required in Fortran): as in :ref:`update`.
   * - ``cb_code``
     - Output, may be ``NULL`` / absent: the largest absolute value which the three functions returned
       on any process, when the code is 8; 0 otherwise. (``INT_MIN`` counts as ``INT_MAX``.)
   * - ``comm``
     - The communicator (:ref:`solverobjects_mpi`); ``NULL`` / absent without MPI.

The return value of the C function, and ``status(2)`` in both languages, is

.. list-table::
   :header-rows: 1
   :widths: 35 65

   * - Code
     - Meaning
   * - 0 to 5
     - As in :ref:`update` (0 converged, 1 ``itermax`` reached, 2 to 4 breakdown, 5 NaN or Inf)
   * - ``KOMEGA_SOLVER_CALLBACK_FAILED`` (8)
     - One of the three functions returned a value which is not 0. ``x`` holds the result of the last completed iteration.
       ``status(1)`` is minus the number of completed iterations, and -1 if there is none (it is never 0 at a stop).
   * - -1, -2
     - Invalid argument, memory; ``status`` is ``(-1, code, 0)`` and no iteration was done.

In Fortran the three functions are ``BIND(C)`` functions with the interfaces ``komega_matvec_cb`` and ``komega_project_cb``
of the module (see ``example/fortran/green_pair.F90``):

.. code-block:: fortran

   FUNCTION matvec(ctx, ndim, v, hv) RESULT(ierr) BIND(C)      ! komega_matvec_cb
     TYPE(C_PTR),VALUE :: ctx
     INTEGER(C_INT64_T),VALUE :: ndim
     COMPLEX(C_DOUBLE_COMPLEX),INTENT(IN) :: v(*)
     COMPLEX(C_DOUBLE_COMPLEX),INTENT(INOUT) :: hv(*)
     INTEGER(C_INT) :: ierr

   FUNCTION project(ctx, ndim, nl, v, r_l) RESULT(ierr) BIND(C)   ! komega_project_cb
     TYPE(C_PTR),VALUE :: ctx
     INTEGER(C_INT64_T),VALUE :: ndim
     INTEGER(C_INT),VALUE :: nl
     COMPLEX(C_DOUBLE_COMPLEX),INTENT(IN) :: v(*)
     COMPLEX(C_DOUBLE_COMPLEX),INTENT(INOUT) :: r_l(*)
     INTEGER(C_INT) :: ierr

The three functions are called **on every process in every iteration**, in the order ``project``, ``matvec``, ``matvec_adj``,
also when one of them already returned an error in that iteration:
another process may be waiting for this one inside the same function (a halo exchange, a reduction).
Their values are reduced over the communicator once per iteration, and all the processes leave together.
A function must therefore remain callable after an error of its own or of the two others.

After any return, nothing of the solve is left in the library, and the call can be repeated.
``komega_bicg_green`` does not keep restart data for the caller; use the objects for a restart.

.. _solverobjects_mpi:

MPI and threads
---------------

- The communicator is given as in :ref:`init` (C: the address of a Fortran handle, ``MPI_Comm_c2f``).
  It is **borrowed**: the library neither duplicates nor frees it, and it must stay valid until ``destroy``.
  The library does not call ``MPI_Init`` or ``MPI_Finalize``.
- A library built **without** MPI refuses a communicator (-1).
- A library built **with** MPI requires a communicator as soon as MPI is initialized (-1 otherwise).
  For a solve which is local to the process give ``MPI_COMM_SELF``.
  Before ``MPI_Init`` (or in a program which never calls it) no communicator is needed.
  This is stricter than ``komega_bicg_init``, which accepts the absence of a communicator and then reduces nothing,
  silently giving wrong results for distributed vectors.
- All the processes of the communicator call ``create``, ``restart``, ``step``, ``agree`` and ``komega_bicg_green`` together.
  Each of these returns the same code and the same ``status`` on all of them, also when, on one process only,
  an argument is invalid (a size, a missing function, a handle which is already in use) or an allocation fails:
  the process which finds the error takes part in the reduction in which the others agree on the code.
  The local dimension may differ between the processes.
- ``nl``, ``nz``, ``itermax``, ``threshold``, the shifts ``z`` and, for ``restart``, ``iter_old``, ``alpha_save``, ``beta_save``
  and ``z_seed`` must be the same on all the processes. They are compared, element by element, when the object is created,
  and a difference gives -1 on all the processes. ``nl * nz`` and ``nl * itermax`` (``restart``: ``nl * MAX(itermax, iter_old)``) must not exceed ``INT_MAX`` (-1).
  ``komega_bicg_restart`` compares nothing; NaN or Inf in its scalars on one process is reported on all of them as code 5.
- Two things can not be agreed on and must be the same everywhere: whether a communicator is given (and which),
  and whether the handle given to ``step`` or ``agree`` is ``NULL`` (in Fortran: an object in the state ``KOMEGA_SOLVER_NONE``).
- Two objects may use the same communicator when they are used by one thread.
- One object must not be used by two threads at the same time.
  Different objects can be used by different threads in any build of the library,
  provided that the BLAS library is thread-safe; with MPI the program needs ``MPI_THREAD_MULTIPLE``
  and a different communicator for each thread.
  With ``--enable-threadsafe`` the solve of ``komega_bicg_init`` is one per thread, as before.

.. _solverobjects_compat:

Relation to the routines of version 3.0.0
-----------------------------------------

- ``komega_bicg_init``, ``_restart``, ``_update``, ``_getcoef``, ``_getvec``, ``_getresidual``, ``_getdiag`` and ``_finalize``
  have the same names, arguments, ``status`` and results as before. Inside the library they now act on one object
  which the module keeps (one per thread with ``--enable-threadsafe``).
  Their two run-time errors are kept as they were: a second ``*_init`` before ``*_finalize`` and a ``*_finalize`` without ``*_init`` end the program.
- ``komega_wrap.h`` (:ref:`cwrapper`) is unchanged and still uses these routines: one ``komega_bicg_solve`` at a time.
- Restart data are interchangeable: what ``komega_bicg_solver_getcoef`` / ``_getvec`` return can be given to
  ``komega_bicg_restart`` and the other way round.
- The other three shifted solvers (``komega_cg_r``, ``komega_cg_c``, ``komega_cocg``) and the block solver have no objects yet.
  A solve of one of them, or of ``komega_bicg_init``, and any number of objects can be in progress at the same time.
