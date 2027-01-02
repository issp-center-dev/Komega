.. _cwrapper:

Convenience layer for C/C++ (komega_wrap.h)
-------------------------------------------

``komega_wrap.h`` is a header-only layer on top of the shifted BiCG routines
for C/C++ programs. It contains only ``static inline`` functions which call
the shifted BiCG routines (:ref:`usage`), so no additional library is needed.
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
   (the 2-norm of the residual vector at each shift;
   ``DBL_MAX`` of ``<float.h>`` for every shift when a new run failed in its first iteration
   before a residual vector was computed, see :ref:`getresidual`).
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
        - Breakdown: :math:`\pi` of a shift which has not converged became 0 (the shift is at a Ritz value).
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
   The callbacks must not call any routine of this library which uses that state
   (``komega_bicg_solve``, ``komega_*_init``, ...).
   The solver objects of :ref:`solverobjects` (experimental) are not subject to this limit:
   they and ``komega_bicg_green`` can be used while a ``komega_bicg_solve`` is active, also inside a callback.

