.. _solverstate:

State of the solvers: design for separate states, MPI, memory and compatibility
===============================================================================

.. admonition:: Status of this page
   :class: important

   This is a design proposal (`Issue #37 <https://github.com/issp-center-dev/Komega/issues/37>`_),
   written against version 3.0.0.
   Its first step has been **implemented for the shifted BiCG method** as an experimental interface:
   :ref:`solverstate_status` lists what exists, how it differs from the sketches below,
   and which of the open points it had to settle provisionally. The reference of these routines is :ref:`solverobjects`.
   Everything else in :ref:`solverstate_proposal` and the later sections is still a **proposal**
   and not part of the library; the names there are placeholders to be decided in the review
   (:ref:`solverstate_decisions`).
   The sections :ref:`solverstate_current` and :ref:`solverstate_problems` describe version 3.0.0;
   for the shifted BiCG method the state is no longer in the module variables named there.

The aim is that an application can hold several calculations at the same time
(two operators, two right-hand sides, an inner solve inside a matrix-vector product, one solve per thread,
several objects in a Python session), that a failure of one of them leaves the others intact,
and that the same design carries the block solver, Python and device (GPU) memory,
while every program written for version 3.0.0 keeps working.

A reader with little time can read four parts:
:ref:`solverstate_problems` (what is wrong today, with the evidence),
:ref:`solverstate_proposal` (what is recommended and why),
:ref:`solverstate_status` (what has been implemented), and
:ref:`solverstate_decisions` (what the review has to decide).
The other sections are the material behind them.

.. contents::
   :local:
   :depth: 1

.. _solverstate_current:

Current architecture (version 3.0.0)
------------------------------------

The statements of this section were read from the source files named in each table; those marked "source" rest on the reading alone.
Those marked "run" were also checked by the experiments of :ref:`solverstate_experiments`.

Libraries and entry points
~~~~~~~~~~~~~~~~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 18 34 48

   * - Library
     - Routines (``BIND(C)``)
     - Where the state of a calculation is
   * - ``libkomega``
     - ``komega_{cg_r,cg_c,cocg}_{init,restart,update,getcoef,getvec,getresidual,finalize}``,
       the same for ``bicg`` plus ``komega_bicg_getdiag`` (29 routines)
     - Module variables of ``komega_parameter``, ``komega_vals_{r,c}``, ``komega_vecs_{r,c}``
       (``komega_vals.F90``) and of each solver module
   * - ``libkomega``
     - ``komega_kpm_{init,update,finalize,dos,green}``
     - Module variables of ``komega_kpm`` (``init``/``update``/``finalize``);
       ``dos`` and ``green`` have no state
   * - ``libkomega_block``
     - ``komega_bbicg_{init,update,getresidual,finalize}``
     - Module variables of ``komega_bbicg_vals``, and ``comm``, ``lmpi``, ``lz_conv`` of ``komega_parameter``
   * - ``libkomega_expm``
     - ``komega_expm_{init,update}``
     - Arrays of the caller (``basis``, ``rwork``, ``iwork``); no module variable
   * - ``libkomega_ss``
     - ``komega_ss_{points,eig}``
     - None (pure post-processing)

The four libraries export 42 C symbols in total.
``komega_wrap.h`` and ``komega_expm_wrap.h`` contain only ``static inline`` functions and types:
they have no static variable, and all their data are in structures and arrays of the caller.

.. _solverstate_inventory:

Inventory of the state
~~~~~~~~~~~~~~~~~~~~~~

Every module variable of ``src/*.F90`` is in the following table.
All of them have the ``SAVE`` attribute (explicitly, or through an initial value), and with
``--enable-threadsafe`` all of them are ``!$OMP THREADPRIVATE``
(in 3.0.0 ``lmpi`` of ``komega_parameter`` was missing from the directive and stayed shared by the threads;
it was added after 3.0.0).
"Life" is the interval in which the value is meaningful.
The last column is where the variable goes in the design proposed below.

.. list-table::
   :header-rows: 1
   :widths: 21 23 16 20 20

   * - Variables (module)
     - Role
     - Life
     - Shared by
     - Destination
   * - ``comm``, ``lmpi`` (``komega_parameter``)
     - Fortran handle of the communicator, and whether it is used.
       Read by the reductions of ``komega_math``
       (``ddotMPI``, ``zdotcMPI``, ``zdotuMPI``, ``zgramMPI``, ``dabsmax``, ``komega_finite_all``)
     - Set by ``*_init``; never reset
     - Four shifted solvers and the block solver
     - Member of each state; the reductions take it as an argument
   * - ``ndim``, ``nl``, ``nz``, ``itermax``, ``iter``, ``iz_seed``, ``threshold``, ``resnorm`` (``komega_parameter``)
     - Sizes, counter, seed index, convergence threshold, residual norm of the seed
     - ``*_init`` to ``*_finalize``
     - Four shifted solvers
     - Members of the state of a shifted solver
   * - ``lz_conv(nz)`` (``komega_parameter``)
     - Shifts already converged.
       Its allocation status also serves as the mark "a solve is active"
     - Allocated by ``*_init``, released by ``*_finalize``
     - Four shifted solvers; allocated by the block solver as the mark only
     - Member of the state; the mark is no longer needed
   * - ``z_seed``, ``rho``, ``alpha``, ``alpha_old``, ``beta``, ``z``, ``pi``, ``pi_old``, ``pi_save``,
       ``alpha_save``, ``beta_save`` (``komega_vals_r``)
     - Scalars of the recurrence, shifts, and the history kept for the restart (real)
     - ``*_init`` to ``*_finalize``; the history only if ``itermax > 0``
     - ``komega_cg_r`` and ``komega_cg_c``
     - Members of the state (real variant)
   * - The same names (``komega_vals_c``)
     - The same, complex
     - The same
     - ``komega_cocg`` and ``komega_bicg``
     - Members of the state (complex variant)
   * - ``v3``, ``p``, ``r_l_save`` (``komega_vecs_r``)
     - Previous residual (``ndim``), search directions projected (``nl * nz``),
       history of the projected residual (``nl * itermax``)
     - ``*_init`` to ``*_finalize``
     - ``komega_cg_r``
     - Members of the state; ``v3`` is a large vector (see :ref:`solverstate_vectors`)
   * - ``v3``, ``v5``, ``p``, ``r_l_save`` (``komega_vecs_c``)
     - The same, complex; ``v5`` is the previous shadow residual of BiCG
     - ``*_init`` to ``*_finalize``
     - ``komega_cg_c``, ``komega_cocg``, ``komega_bicg``
     - Members of the state; ``v3``, ``v5`` are large vectors
   * - ``res_conv(nz)`` (each of the four solver modules)
     - Residual norm of each converged shift at the iteration where it was frozen
     - ``*_init`` to ``*_finalize``
     - Not shared
     - Member of the state
   * - ``bicg_diag_stage``, ``bicg_diag_iter``, ``bicg_diag_seed``, ``bicg_diag_values(14)`` (``komega_bicg``)
     - Diagnostics of the last update, returned by ``komega_bicg_getdiag``
     - From ``komega_bicg_init`` on; kept after ``finalize``
     - Not shared
     - Members of the state
   * - 30 variables of ``komega_bbicg_vals``
       (``nd``, ``ns``, ``nlb``, ``nzb``, ``itermaxb``, ``iterb``, ``ifail``, ``linit``, ``thresholdb``, ``bnorm``,
       the previous blocks ``v3``, ``v5``, the small matrices and the work arrays)
     - State of the shifted block BiCG method. ``linit`` marks an active solve, ``ifail`` is a sticky failure code
     - ``komega_bbicg_init`` to ``komega_bbicg_finalize``
     - Not shared (but see ``comm``, ``lmpi``, ``lz_conv``)
     - Members of the state of the block solver
   * - 17 variables of ``komega_kpm``
       (``kpm_comm``, ``kpm_lmpi``, sizes, counters, ``kpm_linit``, ``kpm_ldone``, scaling,
       ``kpm_mu0``, ``kpm_mu1``, the previous vector ``kpm_vold``)
     - State of the Chebyshev recurrence, with a communicator of its own
     - ``komega_kpm_init`` to ``komega_kpm_finalize``
     - Not shared
     - Members of the state of the KPM
   * - None (``komega_expm``, ``komega_ss``, ``komega_math``)
     - ---
     - ---
     - ---
     - ``komega_expm`` already has the proposed property: its state is an object of the caller

For comparison, the sample application keeps its own state in the module ``shiftk_vals``
(the Hamiltonian, the right-hand side, the namelist values and the error code of ``libshiftk``).
It is a state of the application and is outside the scope of this design;
``libshiftk`` is one of the callers that a state object must serve.

Which calculations can be active at the same time
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 40 60

   * - Combination
     - Result in 3.0.0
   * - Two solves of the same shifted solver
     - The second ``*_init`` ends the program: run-time error of ``ALLOCATE`` (run)
   * - ``komega_bicg`` and ``komega_cocg``; ``komega_cg_r`` and ``komega_cg_c``
     - The same: they share ``komega_vals_c`` / ``komega_vals_r`` (run for the first pair)
   * - A real and a complex shifted solver (e.g. ``komega_cg_r`` and ``komega_bicg``)
     - The same: both allocate ``lz_conv`` of ``komega_parameter`` (run)
   * - A shifted solver active, then ``komega_bbicg_init``
     - Refused cleanly with the status code 7, nothing is changed (run)
   * - The block solver active, then ``*_init`` of a shifted solver
     - The program ends: ``lz_conv`` is already allocated (run)
   * - Two block solves
     - The second ``komega_bbicg_init`` returns the status code 7 (source)
   * - Two KPM runs
     - The second ``komega_kpm_init`` returns the status code 4, on all processes (source)
   * - KPM or the time evolution, during a solve of a shifted solver
     - Works; the result of the shifted solve is unchanged to the last bit (run)
   * - Several time evolutions
     - Work: each has its own ``basis``, ``rwork``, ``iwork`` (source; ``komega.h`` states it)

In short, at most one solve of the five solvers which use ``komega_parameter`` can exist in a process
(in a thread, with ``--enable-threadsafe``).
Of these five, only the block solver reports the conflict with a status; the four shifted solvers end the program.
The KPM, which is independent of them, also reports a second KPM calculation with a status.

Memory: who owns what
~~~~~~~~~~~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 30 35 35

   * - Data
     - Owner
     - Remark
   * - Residual vectors ``v2`` (and ``v4``), products ``v12`` (and ``v14``), of length ``ndim``
     - Caller
     - Passed to every ``*_update``; the library keeps no pointer to them between the calls.
       ``*_update`` overwrites ``v12`` (``v14``) as work space
   * - Projected solutions ``x(nl, nz)`` and projected residual ``r_l(nl)``
     - Caller
     - ``x`` is accumulated by the library in the array of the caller; ``r_l`` is filled by the caller
   * - Previous residuals ``v3`` (``v5``), ``p``, ``pi``, the history for the restart
     - Library
     - Allocated in ``*_init`` without ``STAT``: an allocation failure ends the program.
       The block solver allocates with ``STAT`` and returns the status code 7
   * - Restart data on the side of the caller (``alpha_save``, ``beta_save``, ``r_l_save``, ``z_seed``, ``v12``, ``v14``)
     - Caller
     - Copied out by ``*_getcoef`` / ``*_getvec`` into arrays of the caller, and copied in again by ``*_restart``
   * - ``basis``, ``rwork``, ``iwork`` of the time evolution
     - Caller
     - They are the whole state; the layout is documented in ``komega_expm.F90``
   * - Vectors and restart data of ``komega_bicg_solve`` (``komega_wrap.h``)
     - The wrapper (``malloc`` / ``free``); the structure ``komega_bicg_state`` belongs to the caller
       and is released with ``komega_bicg_state_free``
     - The structure is replaced only when all the processes have allocated the new one

MPI
~~~

- The library never calls ``MPI_Init``, ``MPI_Finalize``, ``MPI_Comm_dup``, ``MPI_Comm_free`` or ``MPI_Abort``.
  It only calls ``MPI_Allreduce`` (``komega_math.F90``, with ``USE mpi``).
- The communicator is an optional argument of ``*_init`` / ``*_restart``: a Fortran handle
  (``INTEGER``; from C a pointer to ``int`` holding ``MPI_Comm_c2f(comm)``, or ``NULL``).
  The shifted solvers and the block solver store it in ``komega_parameter``; the KPM in ``kpm_comm``;
  the time evolution in ``iwork(9)``.
  The library borrows it: the caller must keep it valid until ``*_finalize``.
- In a library built without ``--with-mpi`` the communicator argument is accepted and ignored.
  The library has no routine which tells how it was built, nor its version.
- The vectors are distributed by the caller; only scalars are reduced.
  Where a routine stops on data of one process, the decision is reduced before any process leaves the routine, in these places:
  non-finite values in ``*_update`` of the shifted and block solvers (``komega_finite_all``);
  the arguments and the allocation in ``komega_bbicg_init``; the arguments in ``komega_kpm_init`` and in the routines of the time evolution;
  sizes and allocations in ``komega_wrap.h`` (``komega_agree_``).
  The allocations without ``STAT`` are not covered (``*_init`` of the shifted solvers, also when it is called by ``*_restart``; ``kpm_vold`` in ``komega_kpm_init``):
  a failure there ends one process while the others go on.

Threads
~~~~~~~

- Default build: the module variables are shared by all the threads.
  Calls of the five solvers of ``komega_parameter`` from two threads are a data race (source).
- ``--enable-threadsafe`` (experimental; not built in CI at 3.0.0): the module variables are ``THREADPRIVATE``,
  in 3.0.0 except ``lmpi`` of ``komega_parameter`` (:ref:`the list above <solverstate_inventory>`), which stayed shared (source).
  One solve per thread was then possible as long as all the threads made the same choice about the communicator:
  every ``*_init`` writes ``lmpi``, so that a solve with a communicator and one without on two threads disturbed the reductions of each other
  (measured after 3.0.0: a wrong solution, or ``MPI_Allreduce`` with an invalid communicator, depending on the order of the two ``*_init``),
  and two ``*_init`` at the same moment were formally a data race on it.
  After 3.0.0 ``lmpi`` was added to the directive, and CI builds this option and runs one solve per thread
  (``test/test_threadsafe.F90``; the four shifted solvers, and a solve with a communicator next to one without).
  The state is bound to the thread: ``init``, ``update`` and ``finalize`` of a solve must run on the same thread.
  Two solves on one thread remain impossible.

Restart data
~~~~~~~~~~~~

The library defines no file format. The restart data of a shifted solver are arrays of the caller:
the number of iterations done, ``alpha_save`` and ``beta_save`` (one value per iteration),
``r_l_save(nl, iter)``, ``z_seed``, and the vectors ``v2``, ``v12`` (and ``v4``, ``v14`` for BiCG).
``*_restart`` replays the scalars, which also gives the solution at new shifts without matrix-vector products.
Formats on disk belong to the callers: the structure ``komega_bicg_state`` of ``komega_wrap.h``,
``TriDiagComp.dat`` and ``ResVec.dat`` of ShiftK, and the files of :math:`{\mathcal H}\Phi`.
The block solver, the KPM and the time evolution have no restart.

What the released interface fixes
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

- The 42 C symbols, their arguments (everything by reference, ``int`` sizes, the optional communicator)
  and the meaning of ``status``.
- The eight installed Fortran modules
  (``komega_cg_r``, ``komega_cg_c``, ``komega_cocg``, ``komega_bicg``, ``komega_kpm``, ``komega_ss``, ``komega_expm``, ``komega_bbicg``)
  with their public routines.
- The types and functions of ``komega_wrap.h`` and ``komega_expm_wrap.h``.
- **Not** fixed: the modules ``komega_parameter``, ``komega_vals_*``, ``komega_vecs_*``, ``komega_math`` and ``komega_bbicg_vals``.
  Their ``.mod`` files are not installed, so that no Fortran program can use them.
  Their variables are however exported symbols of ``libkomega.so`` (40 symbols of the form ``__komega_*_MOD_*`` with gfortran),
  and ``libkomega_block.so`` refers to three of them (``comm``, ``lmpi``, ``lz_conv``) and to routines of ``komega_math``:
  the four libraries of one installation must come from the same release.
- The shared-library versions: ``libkomega`` 1:0:1 (``libkomega.so.0``), the three other libraries 0:0:0.
- The sizes are ``int`` (32 bits): the local dimension of a vector is limited to :math:`2^{31}-1`.

.. _solverstate_experiments:

Experiments
~~~~~~~~~~~

``doc/design/state_exp.c`` calls the library in the ways listed above, one case per process, and
``doc/design/run_experiments.sh`` builds and runs it against an installed library.
Result with version 3.0.0 (serial build, gfortran 13.3.0, OpenBLAS):

.. list-table::
   :header-rows: 1
   :widths: 22 78

   * - Case
     - Observation
   * - ``twice``
     - Second ``komega_bicg_init``: "Attempting to allocate already allocated variable 'z'", exit status 2
   * - ``bicg_cocg``
     - ``komega_cocg_init`` during a BiCG solve: the same error in ``komega_cocg.F90``
   * - ``cgr_bicg``
     - ``komega_bicg_init`` during a solve of ``komega_cg_r``: the same error for ``lz_conv``
   * - ``bicg_block``
     - ``komega_bbicg_init`` during a BiCG solve returns the status (-1, 7, 0) and succeeds after ``komega_bicg_finalize``;
       ``komega_bicg_init`` during the block solve ends the program
   * - ``finalize_only``
     - ``komega_bicg_finalize`` without ``init``: "Attempt to DEALLOCATE unallocated 'z'", exit status 2
   * - ``nested``
     - ``komega_bicg_solve`` called from the matrix-vector product of another ``komega_bicg_solve``:
       the inner ``init`` ends the program
   * - ``fail_lowlevel``
     - After an update which stopped with the code 5 (NaN), ``init`` without ``finalize`` ends the program:
       a failed solve leaves the state allocated
   * - ``fail_then_solve``
     - With ``komega_bicg_solve``, which always calls ``finalize``: a solve stopped with the code 5 is followed by
       a solve of another matrix which agrees with the direct solution within :math:`1.7\times10^{-16}`
   * - ``with_kpm_expm``
     - A KPM run and a time evolution in the middle of a BiCG solve: both end normally, and the BiCG result
       is identical to that of the same solve alone (difference 0) and agrees with the direct solution within :math:`4.9\times10^{-16}`
   * - ``handle_roundtrip``
     - See :ref:`solverstate_handle`

.. code-block:: bash

   $ sh doc/design/run_experiments.sh install_dir "-llapack -lblas"

``install_dir`` is the installation prefix of a serial build (a relative path is taken from the directory of the call).
The script also builds and runs ``handle_roundtrip`` (last row).

.. _solverstate_problems:

Constraints of the present design
---------------------------------

1. **One solve per process.** An application cannot keep the Green's functions of two operators
   (or of two right-hand sides) in progress, and it cannot use a shifted solver inside the matrix-vector product
   of another solve (case ``nested``).
   The limit is not visible in the interface: the program ends in the run-time library of the compiler.
2. **A failure must be followed by** ``finalize``. After a breakdown or a non-finite value the state stays allocated;
   a caller which leaves its loop through an error path of its own (an exception in Python or C++, an early ``return``)
   without calling ``*_finalize`` makes the next ``*_init`` end the program (case ``fail_lowlevel``).
   ``*_finalize`` without ``*_init`` also ends it (case ``finalize_only``), so that an unconditional clean-up is not possible either.
3. **Allocation failures of the shifted solvers and the KPM are not reported** (``ALLOCATE`` without ``STAT``);
   ``*_init`` of the shifted solvers has no status argument through which to report them.
4. **The communicator is a property of the process**, not of a calculation: the last ``*_init`` decides
   which communicator the reductions of the shifted and block solvers use.
5. **Threads.** The default build cannot be called from two threads; the thread-safe build binds each solve to a thread
   and was not tested in 3.0.0 (after 3.0.0, CI runs the four shifted solvers on several threads).
6. **Callbacks cannot report an error.** ``komega_matvec_fn`` and ``komega_project_fn`` return ``void``;
   an application whose product fails can only produce NaN on purpose, or end the program.
7. **A handle alone would not help.** If an object were added which only points to the module variables,
   two objects would still share them: the state itself has to move.
8. **The location of the vectors is implicit.** All vectors are host arrays, and the library applies BLAS to them;
   nothing in the interface says where a vector is, which a device back end needs (:ref:`solverstate_vectors`).
9. **Sizes.** ``int`` dimensions, and no routine to ask the library for its version or for the MPI support.

.. _solverstate_options:

Options
-------

A. **Keep the module variables.** Document the limit; make ``init`` return an error instead of ending the program.
B. **A Fortran derived type holds the state.** One type per solver, with allocatable components;
   every routine takes the object as its first argument. No module variable is left.
C. **An opaque handle for C over the derived type of B.** C receives a pointer which only the library can interpret;
   Fortran programs use the type directly.
D. **The state in work arrays of the caller**, as ``komega_expm`` does today (``rwork``, ``iwork``, ``basis``).

.. list-table::
   :header-rows: 1
   :widths: 22 18 20 20 20

   * - Item
     - A (module variables)
     - B (derived type)
     - C (handle over B)
     - D (caller's arrays)
   * - Independent calculations, alternation on one thread
     - No
     - Yes
     - Yes
     - Yes
   * - One calculation per thread
     - Only with ``THREADPRIVATE``, bound to the thread
     - Yes, objects are independent
     - Yes
     - Yes
   * - C and Fortran interoperation
     - As today
     - Fortran only: a type with allocatable components is not interoperable
     - C through the handle, Fortran through the type
     - As today (plain arrays)
   * - Who allocates and releases
     - Library, at ``init`` / ``finalize``
     - Library; released by a routine, and automatically when a local object goes out of scope
     - Library: ``create`` / ``destroy``
     - Caller; sizes must be computed by the caller
   * - Report of an allocation failure
     - Needs a new argument
     - Status of the creating routine
     - Status of ``create``
     - Not needed in the library
   * - Communicator
     - One per process
     - One per object
     - One per object
     - One per object (in ``iwork``)
   * - Block solver, variable number of columns (`#41 <https://github.com/issp-center-dev/Komega/issues/41>`_)
     - Possible
     - Natural (components change size)
     - Natural
     - Awkward: the sizes change during the run
   * - Device memory (`#46 <https://github.com/issp-center-dev/Komega/issues/46>`_)
     - One device state per process
     - A component describes the location; buffers kept as separate pointers
     - The same, hidden from C
     - The caller would have to allocate device buffers with a layout private to the library
   * - Python (`#40 <https://github.com/issp-center-dev/Komega/issues/40>`_)
     - One active object per process (as ``python/komega.py`` enforces today)
     - Not callable through ``ctypes``
     - A ``void *`` per object; released in ``__del__`` / a context manager
     - Possible, with NumPy arrays as work space
   * - Compatibility with 3.0.0
     - Full
     - Old routines kept as a layer (below)
     - The same
     - Old routines kept as a layer
   * - Internal layout can change later without breaking callers
     - Yes
     - Yes, if the components are ``PRIVATE``
     - Yes
     - No: sizes and layout become part of the interface
   * - Amount of change in the solvers
     - Small
     - Every reference to a module variable becomes a component reference
     - B plus a thin layer
     - As B

.. _solverstate_proposal:

Recommended architecture
------------------------

**B and C together**: the state of each solver is a Fortran derived type; Fortran callers use the type,
C callers an opaque handle made from it; and the routines of 3.0.0 remain, as a thin layer over one object
which the library keeps for them.

Reasons:

- In B with C the state leaves the module variables (constraint 7), which every other item needs.
  A does not do this; D does, and is discussed next.
- D is attractive for its simplicity and is kept where it exists (``komega_expm``), but the shifted solvers
  hold a history whose size grows with ``itermax``, and the block solver will change its width
  (`#41 <https://github.com/issp-center-dev/Komega/issues/41>`_): making their layout public would freeze it.
- A handle without B, or a registry of integer handles pointing to module variables, would leave the global state in place.
- The opaque handle works with the compilers in use: see :ref:`solverstate_handle`.

Layers
~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 6 30 64

   * - Layer
     - Name
     - Content
   * - 0
     - Kernels
     - The recurrences, written on a state object passed as an argument. No module variable.
       The reductions take the communicator of the object
       (``komega_math`` already has such routines: ``komega_zdotc_comm`` and the others used by the KPM and the time evolution)
   * - 1
     - State-explicit reverse communication (new)
     - ``create`` / ``restart`` / ``step`` / queries / ``destroy`` on an object: the present routines with one more argument, and a status everywhere
   * - 2
     - Routines of 3.0.0 (kept)
     - ``komega_bicg_init`` and the others, unchanged in name, arguments and status.
       Each solver module keeps one object ("the default state") for them; they call layer 1 on it
   * - 3
     - Callback-driven interface (`#39 <https://github.com/issp-center-dev/Komega/issues/39>`_)
     - One description of the operator (products, projection, context, communicator) used by several methods;
       ``komega_wrap.h`` remains and is re-expressed on layer 1

The default state of layer 2 is the only module variable which holds a state after the migration.
It is the state of the calculation started through the old routines, which by their signature can only have one;
no object of layers 1 and 3 refers to it. With ``--enable-threadsafe`` it is ``THREADPRIVATE`` as today.

Sketch for Fortran (proposal, not an existing interface)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: fortran

   ! PROPOSAL - these names do not exist in Komega 3.0.0
   USE komega_bicg_solver_mod, ONLY : komega_bicg_solver, komega_bicg_create, &
   &                                  komega_bicg_step, komega_bicg_destroy
   TYPE(komega_bicg_solver) :: s1, s2      ! components are PRIVATE
   INTEGER :: st1(3), st2(3), info
   !
   ! comm is OPTIONAL as in the routines of 3.0.0: it is omitted in both calls in a serial program
   CALL komega_bicg_create(s1, ndim1, nl, nz, x1, z, itermax, threshold, info, comm)
   IF(info /= 0) STOP 1                    ! e.g. no memory; nothing is left allocated
   CALL komega_bicg_create(s2, ndim2, nl, nz, x2, z, itermax, threshold, info, comm)
   IF(info /= 0) STOP 1                    ! (a routine which returns instead destroys s1 first)
   !
   st1 = 0; st2 = 0
   DO WHILE (st1(1) >= 0 .OR. st2(1) >= 0)
      IF(st1(1) >= 0) THEN                 ! one iteration of the first problem
         ! (the caller fills r_l1, v12a = H1 v2a and v14a = H1^dagger v4a here)
         CALL komega_bicg_step(s1, v12a, v2a, v14a, v4a, x1, r_l1, st1)
      END IF
      IF(st2(1) >= 0) THEN                 ! one iteration of the second problem
         ! (the same with H2 for r_l2, v12b and v14b)
         CALL komega_bicg_step(s2, v12b, v2b, v14b, v4b, x2, r_l2, st2)
      END IF
   END DO
   CALL komega_bicg_destroy(s1)            ! allowed in every state, also twice
   CALL komega_bicg_destroy(s2)

The type has no pointer component and a finalizer is not required for correctness:
allocatable components of a local object are released by the language when the object goes out of scope.

Sketch for C (proposal, not an existing interface)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: c

   /* PROPOSAL - these names do not exist in Komega 3.0.0 */
   typedef struct komega_bicg_solver komega_bicg_solver;   /* opaque */

   komega_bicg_solver *s1 = NULL, *s2 = NULL;
   int st1[3] = {0}, st2[3] = {0};

   /* returns 0, or a negative code (argument, memory); *s stays NULL on failure.
      comm_or_NULL: pointer to the Fortran handle of the communicator; NULL in a serial program */
   if (komega_bicg_create(&s1, ndim1, nl, nz, x1, z, itermax, threshold, comm_or_NULL) != 0) return 1;
   if (komega_bicg_create(&s2, ndim2, nl, nz, x2, z, itermax, threshold, comm_or_NULL) != 0) {
     komega_bicg_destroy(&s1);   /* the only clean-up needed on an error path */
     return 1; }

   while (st1[0] >= 0 || st2[0] >= 0) {
     if (st1[0] >= 0) { /* r_l, H v, H^dagger v of problem 1 */
       komega_bicg_step(s1, v12a, v2a, v14a, v4a, x1, r_l1, st1); }
     if (st2[0] >= 0) { /* the same for problem 2 */
       komega_bicg_step(s2, v12b, v2b, v14b, v4b, x2, r_l2, st2); }
   }
   komega_bicg_destroy(&s1);   /* sets s1 = NULL; a NULL handle is ignored */
   komega_bicg_destroy(&s2);

The generic form ``komega_create`` / ``komega_solve`` / ``komega_destroy`` on one handle type
``komega_solver`` belongs to layer 3: there the handle holds the description of the operator and the method,
and is implemented with the per-solver objects of layer 1.
Whether layer 1 is public in C or only layer 3 is a point for the review (item 2 of :ref:`solverstate_decisions`).

Note that ``komega_wrap.h`` already defines a structure named ``komega_bicg_state`` (the restart data of the caller).
The new objects therefore need another word; "solver" is used here.

.. _solverstate_handle:

How the handle is made
~~~~~~~~~~~~~~~~~~~~~~

``create`` allocates a pointer to the derived type (``ALLOCATE`` with ``STAT``), and returns ``C_LOC`` of it;
every other routine receives the ``TYPE(C_PTR)`` by value and obtains the object with ``C_F_POINTER``;
``destroy`` releases it with ``DEALLOCATE`` of that pointer.
No table of handles is kept in the library, which would be a new global state needing a lock.

``doc/design/handle_roundtrip.F90`` and ``handle_roundtrip.c`` do this for a type with an allocatable component.
With gfortran 13.3.0 and ``-fcheck=all``: two objects are independent, the second one is intact after the first is destroyed,
and 100000 cycles of creation and destruction run without an error or a leak reported by valgrind
(``run_experiments.sh`` runs the program under valgrind when that is installed).
The gfortran manual describes the use of ``C_LOC`` and ``C_F_POINTER`` for this purpose [gfortran-cptr]_.
A report on the gfortran mailing list warns that releasing an object through the pointer obtained from
``C_F_POINTER`` did not work with every compiler [gfortran-roundtrip]_: the pattern has to be part of the tests
on each compiler supported (gfortran, Intel, and the compilers of the target machines); it was run here with gfortran only.

.. _solverstate_states:

States of an object (proposal)
------------------------------

.. list-table::
   :header-rows: 1
   :widths: 16 44 40

   * - State
     - Entered by
     - Allowed next
   * - (none)
     - Declaration (Fortran), ``NULL`` handle (C); ``destroy``; a ``create`` or ``restart`` which failed
     - ``create``, ``restart``; ``destroy`` (no effect)
   * - READY
     - ``create``, or ``restart`` when the replayed state is not converged
     - ``step``, queries, ``destroy``
   * - RUNNING
     - ``step`` which returned ``status(1) > 0``
     - ``step``, queries, ``destroy``
   * - STOPPED
     - ``step`` or ``restart`` which returned ``status(1) < 0`` with the code 0 (converged) or 1 (``itermax``)
     - Queries (``getcoef``, ``getvec``, ``getresidual``), ``destroy``; ``step`` returns the same status again
   * - FAILED
     - ``step`` or ``restart`` with a code :math:`\geq 2` (breakdown, non-finite value, later: linear dependence in a block),
       or an error reported by a callback (layer 3)
     - Queries of what was stored before the failure, ``destroy``; ``step`` returns the same status again

Rules:

- ``create`` and ``restart`` start from the state (none). Each either succeeds completely, or
  (invalid argument, no memory) returns a status and leaves nothing allocated and the object in the state (none).
- ``destroy`` is valid in every state and is the only clean-up a caller needs on its error paths.
  After it the object is in the state (none) and the same variable can be given to ``create`` again.
- A call which is not allowed in the present state returns a status (argument error) and changes nothing:
  in particular ``create`` or ``restart`` on an object which is not in the state (none) leaves that object as it is.
  No call ends the program.
- ``x`` is the array of the caller and is treated as in 3.0.0: a failure detected before the update of an iteration leaves it
  at the values of the last completed iteration.
- The layer 2 routines keep their present behaviour, including the two run-time errors
  (second ``init``, ``finalize`` without ``init``), unless the review decides to make them harmless
  (the second ``init`` releases the previous state, the lone ``finalize`` does nothing: item 4 of :ref:`solverstate_decisions`).

.. _solverstate_errors:

Errors
~~~~~~

- The meaning of ``status(1:3)`` and of the codes 0 to 7 is kept in layers 1 and 2
  (for layer 3 see item 14 of :ref:`solverstate_decisions`). New conditions get new codes; the codes of
  ``komega_wrap.h`` (-1 argument, -2 memory) are used for what the library could not report before.
- Layer 3 callbacks return ``int`` (0 for success). A non-zero value from any process is reduced over the communicator
  before any process leaves the solve, the object goes to FAILED, and the value is returned to the caller together with a code
  "callback failed". The ``void`` callbacks of ``komega_wrap.h`` remain as they are.
- In layer 1 the loop belongs to the caller. For a failure on one process only, a small collective routine
  (the present ``komega_agree_`` of ``komega_wrap.h``, made public) lets all the processes take the same decision before they leave their loops.
- Routines to ask for the version of the library and whether it was built with MPI are added, so that a caller can
  detect a mismatch before the first solve.

MPI (proposal)
--------------

- The library does not initialize or finalize MPI and does not duplicate communicators: this is unchanged.
- The communicator is a property of an object. It is borrowed: the caller keeps it valid until ``destroy``,
  and ``destroy`` makes no MPI call, so that an object may also be destroyed after ``MPI_Finalize``.
- Different objects may use different communicators, for instance two halves of ``MPI_COMM_WORLD`` solving two problems.
- All the processes of the communicator of an object call the same routine of that object in the same order
  (as today). Calls of *different* objects may be interleaved on one thread;
  when two objects use the same communicator, all its processes interleave them in the same way,
  because the reductions on one communicator are matched by their order (item 6 of :ref:`solverstate_decisions`).
  Objects whose communicators have no process in common are not tied to each other.
  When two different communicators share processes, these processes also call the two objects in the same order:
  a blocking reduction may not complete before the other processes of its communicator take part in it, so that opposite orders can block for ever.
- A serial library asked for a communicator keeps accepting it in layer 2 (compatibility);
  in layers 1 and 3 it is an argument error, since the reductions would silently be local.
  For the same reason an MPI library refuses, in layers 1 and 3, an object without a communicator while MPI is initialized,
  unless the caller states that the calculation is local to the process. The only MPI routine needed for this is ``MPI_Initialized``.
- The C interface keeps the Fortran handle (``int``, from ``MPI_Comm_c2f``) so that ``komega.h`` does not need ``mpi.h``;
  the inline helper which takes an ``MPI_Comm`` stays in the wrapper header.

Threads (proposal)
------------------

The following situations are distinguished.

.. list-table::
   :header-rows: 1
   :widths: 34 66

   * - Situation
     - Rule
   * - Several objects used in turn by one thread
     - Always allowed. This is the acceptance test of the first implementation step
   * - Different objects used by different threads at the same time
     - Allowed in any build (no ``--enable-threadsafe`` needed), provided that the callbacks and the BLAS are thread-safe.
       With MPI, the MPI library must be initialized with ``MPI_THREAD_MULTIPLE`` and the objects must have
       different communicators: collective operations on one communicator must not run concurrently
   * - One object used by two threads at the same time
     - Not allowed; the caller serializes. The library may use OpenMP inside a routine as it does today
   * - Routines of 3.0.0 (layer 2)
     - One solve per solver module in a process, or in a thread with ``--enable-threadsafe``
       (today: one solve of the five solvers of ``komega_parameter`` together; see :ref:`solverstate_compat`)

.. _solverstate_vectors:

Vectors, blocks and device memory
---------------------------------

Sizes and columns
~~~~~~~~~~~~~~~~~

- New routines take the local dimension as a 64-bit integer. The first implementation may still reject values above
  :math:`2^{31}-1` (the BLAS in use takes 32-bit sizes), but the signature will not have to change.
- A block of vectors is described by the local dimension, the leading dimension, and the *current* number of columns,
  which may become smaller than the initial one (`#41 <https://github.com/issp-center-dev/Komega/issues/41>`_).
  The object keeps the map from the current columns to the original right-hand sides.
- The products for several columns at once and the column-by-column fallback
  (`#44 <https://github.com/issp-center-dev/Komega/issues/44>`_) are callbacks of layer 3 and need nothing more from the object.
- Projection: the caller supplies ``r_l`` (layer 1) or a projection callback (layer 3), as today.
  The projected quantities (``x``, ``r_l``, ``p``, the scalars of the recurrence and the restart history) are small and always in host memory.

Large vectors and where they are
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The large vectors are ``v2``, ``v12`` (``v4``, ``v14``) of the caller and ``v3`` (``v5``) of the object.
On them the solvers only do: copy, scaling, ``axpy``-type updates, inner products (with the reduction over the processes),
norms and non-finite tests, and for the block solver Gram matrices and products with small matrices.
The proposal is to collect these operations behind one internal interface ("vector back end"), chosen per object:

- **Host back end** (default, the only one in a CPU build): BLAS on host arrays, exactly the present code.
- **Device back end** (`#46 <https://github.com/issp-center-dev/Komega/issues/46>`_): the same operations on buffers in device memory.
  It is built into a separate library, as ``libkomega_ss``, ``libkomega_expm`` and ``libkomega_block`` are,
  so that ``libkomega`` keeps depending on BLAS only and a CPU installation has no GPU dependency.

Rules for the location and the synchronization:

1. Every large vector has one declared location for the whole life of an object: host, or one device.
   It is fixed at ``create`` and can be asked for.
2. The library never copies a large vector between the host and a device implicitly.
   With the host back end and a product computed on a device (the example of `#45 <https://github.com/issp-center-dev/Komega/issues/45>`_),
   the transfers are those of the caller's product, and the caller is responsible for them.
3. With the device back end the vectors passed to ``step`` are device buffers, and the product writes its result on the device.
   The library returns only the small quantities to the host (inner products, ``status``, ``x``).
   ``getvec`` and the restart copy vectors to the host on request; this is the only transfer of a whole vector.
4. A failure of a device allocation is reported by ``create`` like a failed host allocation, and ``destroy`` releases device buffers
   in every state.
5. An object with the device back end verifies at ``create`` that its operations really run on the device
   (for OpenMP: ``omp_is_initial_device()`` evaluated inside a ``target`` region), and returns an error otherwise.
   A silent execution on the host is never reported as a device run.

Facts taken from the documentation, on which the device part relies:

- OpenMP provides routines to allocate memory on a device and to associate it with host storage
  (``omp_target_alloc``, ``omp_target_associate_ptr``, ``omp_target_is_present``, ``omp_target_memcpy``) [libgomp-devmem]_.
  Buffers of an object can therefore be kept as explicit pointers.
- Mapping a Fortran object whose derived type has allocatable components was not supported by GCC before version 15
  according to the implementation status of the GOMP project [gomp-status]_.
  The design therefore does **not** map the state object: the object stays on the host and holds the device buffers as separate members.

None of the device part has been run; it is a policy for `#46 <https://github.com/issp-center-dev/Komega/issues/46>`_ to test.

.. _solverstate_compat:

Compatibility with version 3.0.0
--------------------------------

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - Item
     - Commitment
   * - C symbols and arguments
     - The 42 symbols stay, with the same arguments. Nothing is removed in the 3.x series
   * - ``status``
     - Same values in the same situations. New codes only for situations which could not be reported before
   * - Fortran sources
     - Programs using the eight installed modules compile without change. The module names and the public routines stay
   * - ``komega_wrap.h``, ``komega_expm_wrap.h``
     - Types, functions and codes stay. ``komega_wrap.h`` is re-expressed on layer 1 (step 2), so that each call of
       ``komega_bicg_solve`` has its own object; the time evolution already keeps its state in the arrays of the caller.
       What ``komega_bicg_getdiag`` returns after the wrapper is then to be decided (item 2 of :ref:`solverstate_decisions`)
   * - Numerical results
     - The kernels do the same operations in the same order: results of layer 2 are expected to be identical to 3.0.0 to the last bit
       for the same build options. This is tested (below), not assumed
   * - Restart data
     - The arrays of ``*_getcoef`` / ``*_getvec`` / ``*_restart`` keep their content and meaning in layers 1 and 2:
       data saved by a program of 3.0.0 (ShiftK, :math:`{\mathcal H}\Phi`, ``komega_bicg_state``) can be used by the new routines and conversely.
       Versioned restart files for the block solver are the subject of `#43 <https://github.com/issp-center-dev/Komega/issues/43>`_
   * - Shared-library versions
     - Adding routines gives ``libkomega`` 2:0:2 by the rule in ``src/Makefile.am``: the soname stays ``libkomega.so.0``
       and programs linked with 2.0.0 or 3.0.0 keep running. The same for the other libraries (1:0:1)
   * - Internal symbols
     - ``__komega_parameter_MOD_*`` and the other module-variable symbols disappear or change.
       They were never usable from Fortran (no ``.mod`` installed), but ``libkomega_block.so`` of 3.0.0 refers to three of them:
       a ``libkomega_block`` of 3.0.0 does not work with a newer ``libkomega``. The four libraries must be installed from one release, which is stated in the manual
   * - What becomes possible in layer 2 as a side effect
     - Each solver module has its own default state, so that e.g. a BiCG and a COCG solve through the old routines no longer collide,
       and ``komega_bbicg_init`` no longer returns the code 7 because a shifted solver is active.
       ``komega.h`` documents that code 7; whether to keep the refusal is a point for the review (item 5 of :ref:`solverstate_decisions`)

How to test that existing programs are unaffected
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The tests, examples and Python scripts of the tag ``v3.0.0`` are taken unchanged and run against the new library.

.. code-block:: bash

   # 1. Sources of 3.0.0 against the new library (source compatibility, results)
   $ git worktree add ../compat <new-branch>
   $ cd ../compat
   $ git checkout v3.0.0 -- test example python app
   $ ./configure ... && make && KOMEGA_REQUIRE_PYTHON=1 make check

   # 2. Programs linked with 3.0.0 run with the new shared libraries (binary compatibility)
   $ OLD=/absolute/path/of/prefix300     # v3.0.0 built and installed here
   $ NEW=/absolute/path/of/prefix_new    # the new version built and installed here
   $ cp -r $OLD/share/komega/example/c work && cd work
   $ make KOMEGA=$OLD BLAS_LIBS=... green_chain eigen_ss dos_kpm evolve_chain eigen_block
   $ for p in green_chain eigen_ss dos_kpm evolve_chain eigen_block; do
   >   LD_LIBRARY_PATH=$NEW/lib ./$p || echo "FAILED: $p"; done

   # 3. No exported routine was lost
   $ nm -D --defined-only $OLD/lib/libkomega*.so | awk '$2 == "T" && $3 !~ /_MOD_/ {print $3}' | sort > old
   $ nm -D --defined-only $NEW/lib/libkomega*.so | awk '$2 == "T" && $3 !~ /_MOD_/ {print $3}' | sort > new
   $ comm -23 old new        # must print nothing

These three steps are expected to pass without any change to the sources of 3.0.0.
The experiments of ``doc/design/state_exp.c`` are not part of them, and their outcome does change:
the conflicts between two different solvers (``bicg_cocg``, ``cgr_bicg``, ``bicg_block``) disappear as described in the last row of the table above,
while three cases within one solver (``twice``, ``finalize_only``, ``fail_lowlevel``) keep ending the program in layer 2,
unless the review makes them harmless (item 4 of :ref:`solverstate_decisions`).
``nested`` calls ``komega_bicg_solve`` inside the product of another ``komega_bicg_solve``: item 4 cannot make it work,
since the inner solve would take the state of the outer one. It works once ``komega_wrap.h`` stands on layer 1 (step 2; test T3).

.. _solverstate_plan:

Migration in steps
------------------

Each step is a pull request which keeps ``make check`` and the compatibility tests above passing.

.. list-table::
   :header-rows: 1
   :widths: 6 44 22 28

   * - Step
     - Change
     - Issue
     - Visible to users
   * - 0
     - This design
     - `#37 <https://github.com/issp-center-dev/Komega/issues/37>`_
     - No
   * - 1
     - ``komega_math``: the reductions used by the shifted and block solvers take the communicator as an argument
       (the routines with ``_comm`` exist already). Version and build queries
     - `#39 <https://github.com/issp-center-dev/Komega/issues/39>`_
     - Two query routines
   * - 2
     - BiCG: derived type, layer 1 in Fortran and C, layer 2 on the default state, ``komega_wrap.h`` on layer 1. Acceptance test "two problems in turn"
     - `#39 <https://github.com/issp-center-dev/Komega/issues/39>`_
     - New routines; old ones unchanged
   * - 3
     - The same for ``komega_cg_r``, ``komega_cg_c``, ``komega_cocg`` (one text with type variants), for the block solver
       (its state is already private to one module) and for the KPM. ``komega_parameter``, ``komega_vals_*`` and ``komega_vecs_*`` are removed
     - `#39 <https://github.com/issp-center-dev/Komega/issues/39>`_
     - New routines
   * - 4
     - Layer 3: operator description, callbacks returning a code, the same operator for BiCG, KPM, time evolution and the block solver;
       the collective agreement routine becomes public
     - `#39 <https://github.com/issp-center-dev/Komega/issues/39>`_
     - New header / module
   * - 5
     - Python interface on the handles: several solver objects per process, released by the garbage collector or a context manager
     - `#40 <https://github.com/issp-center-dev/Komega/issues/40>`_
     - Python package
   * - 6
     - Block solver: variable number of columns in the object, compression of dependent right-hand sides; restart and recalculation with a versioned container;
       callbacks for several columns
     - `#41 <https://github.com/issp-center-dev/Komega/issues/41>`_,
       `#43 <https://github.com/issp-center-dev/Komega/issues/43>`_,
       `#44 <https://github.com/issp-center-dev/Komega/issues/44>`_
     - New status codes and routines
   * - 7
     - Vector back end; device back end in a library of its own, for one solver and one device first
     - `#46 <https://github.com/issp-center-dev/Komega/issues/46>`_
     - New library

Steps 5 to 7 do not depend on each other. The example of `#45 <https://github.com/issp-center-dev/Komega/issues/45>`_
uses the routines of 3.0.0 and needs none of the steps.

.. _solverstate_tests:

Regression tests planned
------------------------

.. list-table::
   :header-rows: 1
   :widths: 8 62 30

   * - No.
     - Test
     - From step
   * - T1
     - **Acceptance condition.** Two different problems (different matrices, dimensions and shifts) solved in turn, one iteration each,
       in C and in Fortran: both results agree with the direct solutions within the tolerance of the existing tests,
       and are identical to the last bit to the results of the same solves done one after the other
     - 2
   * - T2
     - **Acceptance condition.** As T1, but a NaN is injected into one problem in the middle: that object ends with the code 5,
       the other one converges to the same bits as without the failure; the failed object can be destroyed and created again
     - 2
   * - T3
     - A solve started inside the matrix-vector product of another solve (case ``nested``) gives both results correctly
     - 2
   * - T4
     - Life cycle: ``destroy`` in every state, twice, and of a never created object; ``step`` after a stop; ``create`` with invalid arguments;
       simulated allocation failure (as the ``malloc`` shim of ``python/test_shiftk.py``): status returned, nothing leaked (valgrind or sanitizer run)
     - 2
   * - T5
     - Compatibility: the three procedures of :ref:`solverstate_compat` in CI, including the unchanged tests of 3.0.0
     - 1
   * - T6
     - Restart across the layers: data saved with the routines of 3.0.0 are continued with layer 1 and conversely; recalculation at new shifts
     - 2
   * - T7
     - MPI (2 and 4 processes, under ``timeout``): two objects on the same communicator in turn; two objects on two halves of
       ``MPI_COMM_WORLD``; a failure on one process only (non-finite value, allocation, callback error in step 4) ends on all processes
       with the same code and without a hang
     - 2 (callback error: 4)
   * - T8
     - Threads: two objects driven by two OpenMP threads in the default build, results equal to the serial ones (run with a thread sanitizer where available)
     - 2
   * - T9
     - Handle round trip (``doc/design/handle_roundtrip``) with every compiler of the CI
     - 2
   * - T10
     - Block solver, KPM: T1 and T2 for two block solves and for two KPM runs, with the code of each family for the non-finite value
       (5 in the block solver, 3 in the KPM); a block solve and a shifted solve in turn
     - 3
   * - T11
     - Python: several solver objects alive, an exception raised in a callback, objects released in any order
     - 5
   * - T12
     - Device back end: same physical quantity and tolerance as the host back end and as the example of #45 (product on the device, vectors on the host);
       count of transfers of whole vectors (zero per iteration); a run which falls back to the host is reported as an error
     - 7

Findings of the integration trials
----------------------------------

Two pieces of work done in parallel with this note used the released interface from outside and reported what was hard.
`Issue #36 <https://github.com/issp-center-dev/Komega/issues/36>`_ wrote a skill and templates which integrate the library
into small external C and Fortran projects (serial and MPI), against versions 3.0.0 and 2.0.0.
`Issue #45 <https://github.com/issp-center-dev/Komega/issues/45>`_ wrote an example whose matrix-vector product runs on a GPU with OpenMP ``target``.
In addition, four agents without any knowledge of the library applied the skill to four small projects
(a spin chain in C, a ring in Fortran, a non-Hermitian chain, and a spin chain in C against 2.0.0).
All four integrations succeeded, with differences of :math:`3\times10^{-15}` to :math:`3\times10^{-13}` from independent references computed with NumPy.
The column "Evidence" uses three words:
"measured" means that the finding was observed in a run there; "source" that it was read from the code; "trial" that one of these agents reported it.
Since all four integrations succeeded, the findings marked "trial" are points of friction, not obstacles.
`#49 <https://github.com/issp-center-dev/Komega/pull/49>`_ is the pull request of `#38 <https://github.com/issp-center-dev/Komega/issues/38>`_ (CMake package and pkg-config files).
The last column says how this design answers it.

.. list-table::
   :header-rows: 1
   :widths: 32 16 52

   * - Finding
     - Evidence
     - Answer of this design
   * - The installed files carry no version: no macro in ``komega.h``, no routine.
       The soname is the same in 2.0.0 and 3.0.0 (``libkomega.so.0``), so that a program built with the headers of 3.0.0
       can meet a library of 2.0.0 at run time, whose ``status`` has other meanings
     - Measured (both releases built)
     - Version macros in the header and a version routine in the library (step 1), compared by the new layers at ``create``:
       a header and a library of different versions are an error there.
       The soname rule itself is unchanged (additions do not change it); point 13 of the review asks whether that is enough
   * - Whether the library was built with MPI cannot be asked.
       A serial library given a communicator ignores it; an MPI library called without one sums locally. Both are silent
     - Source for the code path; measured that correct use gives the same result on 1 to 4 processes
     - A query routine (step 1). In layers 1 and 3: a communicator given to a serial library is an argument error,
       and so is a missing communicator in an MPI library when MPI is initialized and the caller did not state that the calculation is local
       (point 7 of the review). Layer 2 is unchanged
   * - The convenience wrapper exists for BiCG only, and ``komega_bicg_solve`` hides what the loop knows:
       ``status[2]`` (the seed, or the shift which caused the stop) is not returned, and the diagnostics are not returned either: they can only be read by a separate call of ``komega_bicg_getdiag``
       after the wrapper has returned (they are kept after ``finalize``, until the next ``komega_bicg_init``)
     - Source
     - An object with an explicit life (layer 1) keeps the status and the diagnostics until ``destroy``.
       Layer 3 is for all the methods, and a query returns the code, the shift concerned and the seed separately
   * - The shadow vector of the wrapper is fixed to the right-hand side; the usual remedy of the breakdown code 4 needs the low-level loop
     - Source
     - The operator description of layer 3 takes an optional shadow vector
   * - ``status`` means something different in each family (shifted solvers, block solver, KPM, time evolution, Sakurai-Sugiura):
       the code 2 is "alpha diverged" in one and "singular block" in another. ``status[2]`` is the seed or the shift at fault, depending on the code
     - Source
     - The existing routines keep their codes (compatibility). Whether the new layers use one enumeration for all the families,
       with the seed and the shift at fault as separate values, is point 14 of the review; the proposal is to do so in layer 3
   * - A second ``init`` before ``finalize`` ends the program; the state is shared by the four shifted solvers and the block solver,
       so that a library which uses :math:`K\omega` internally cannot be combined with an application which does too
     - Source there; measured here (:ref:`solverstate_experiments`)
     - The subject of this note: separate objects (layers 1 and 3). The old routines are limited to one calculation per solver module (today: one for the five solvers together)
   * - Memory exhaustion inside the library is not reported
     - Source
     - ``create`` allocates with ``STAT`` and returns a code agreed by all the processes
   * - BiCG needs :math:`H^\dagger v` and nothing checks it: with the product of a non-Hermitian :math:`H` given twice,
       the wrapper returned "not converged" after 200 iterations on a chain of 6 sites, with values wrong by :math:`4.7\times10^{-2}`.
       COCG for a complex Hermitian matrix uses the wrong inner product without any sign
     - Measured
     - Layer 3 offers an optional test of the operator before the solve (:math:`\langle u|Hv\rangle` against :math:`\langle H^\dagger u|v\rangle`,
       and the symmetry which the chosen method assumes), two products each. A method without the adjoint is outside this design (point 15)
   * - The local dimension is ``int``; the wrapper takes ``long`` and refuses values above ``INT_MAX``
     - Source
     - 64-bit local dimension in the new signatures (:ref:`solverstate_vectors`, point 8)
   * - A callback must overwrite its output, while many host routines add into it (``out += H v``).
       The adapter then needs one more pass over the vector to clear it
     - Measured (C fixture of that kind)
     - The operator description of layer 3 states the convention of each product: "overwrites" or "adds".
       For "adds" the library clears the output before the call (point 16)
   * - The projection ``r_l`` is the caller's task at every iteration, before the update; a missing conjugate gives wrong values with a normal status
     - Source
     - Layer 3 takes the projection as a callback or as the vectors themselves, and can verify it once against the right-hand side.
       Layer 1 keeps the present rule
   * - The threshold is absolute for the shifted solvers and relative for the block solver
     - Source
     - Kept in the existing routines. Layer 3 names the convention explicitly in the description of the calculation (point 14)
   * - Local decisions to stop must be reduced by the caller before it leaves its loop
     - Measured (MPI template)
     - The public agreement routine (:ref:`solverstate_errors`)
   * - Scalars by address, indices in ``status`` starting at 1, ``x`` in column-major order
     - Source
     - The new C routines take scalars by value and document the layout; the indices returned by the query of layer 3 are stated to start at 0 in C (point 14)
   * - The ``.mod`` files depend on the compiler and its version, and a C program must be linked with the Fortran compiler.
       The stamp in a module file is a format number, not a compiler version, so that compatibility is found only by compiling something
     - Measured; trial
     - Not a matter of the state. #49 records the Fortran compiler and the link line, but does not compare the compiler of the consumer with the module files (point 17).
       The handles of layers 1 and 3 are ``BIND(C)`` and can be used from any Fortran compiler through ``ISO_C_BINDING`` without the ``.mod`` files
   * - Nothing installed says which BLAS the library needs: BLAS is not a recorded dependency of ``libkomega.so``, and the consumer must guess the link line
     - Measured; trial
     - Answered by #49 (link lines of BLAS and LAPACK in the CMake package and the ``.pc`` files). Not a matter of this design
   * - Whether the OpenMP flag is needed at link time cannot be learned from the installation:
       ``configure`` adds it by default, yet ``libkomega`` built with gfortran has no reference to the OpenMP run-time
     - Measured; trial
     - Belongs to the files of #49. The build query of step 1 reports the options which change the compiled code
       (MPI, ``--enable-threadsafe``, ``zdot``), which #49 records only in part (MPI; point 17)
   * - No release number anywhere in an installation: with a prefix of 2.0.0 an agent could only establish "before 3.0.0".
       The number in the file name of the shared library is the interface version of libtool
     - Measured; trial
     - Version macros and version routine (step 1; first row of this table). #49 gives the number to CMake and pkg-config
   * - A Fortran user cannot read the interface: the ``.mod`` files are binary, and ``komega.h`` does not say which arguments are ``OPTIONAL``
     - Trial
     - The interface of layers 1 and 3 is installed as text (the ``BIND(C)`` interface blocks as a source file) in addition to the modules (proposal, point 17).
       For the existing routines this is a matter of the manual
   * - Neither ``komega_wrap.h`` nor the manual states that a callback must overwrite its output; the agent whose host product adds had to infer it
     - Trial
     - The convention is part of the operator description of layer 3 (point 16). A sentence in the present header can be added independently of this design
   * - ``komega_*_finalize()`` is declared without ``(void)`` (warnings with ``-Wstrict-prototypes``); the header of 2.0.0 has no ``extern "C"``
     - Trial; source
     - The new prototypes are written with ``(void)`` and inside ``extern "C"``, and the headers are compiled with strict warnings as C and as C++ in the tests of step 2.
       Correcting the present declarations does not change the binary interface
   * - No example of a correlation function :math:`\langle\psi|A^\dagger (z-H)^{-1} B|\psi\rangle`: every example uses unit vectors as right-hand side and projection
     - Trial
     - Layer 3 takes the projection vectors themselves (see the row on ``r_l``), and its tutorial uses a general projection vector.
       An example for the present interface is documentation work outside this design
   * - No C example of the low-level restart, and no wrapper for COCG and CG; on 2.0.0 there is no template with a context pointer or a check of non-finite values
     - Trial
     - Layer 3 covers all the methods with ``restart`` on the same handle (rows above). 2.0.0 is not changed
   * - The present callback hands host pointers only (``const double _Complex *v``, ``double _Complex *out``).
       With the product on a GPU every call transfers the input and the output (about :math:`32N` bytes for the dimension :math:`N`, estimated from the sizes of the arrays);
       vectors resident on the device need an extension of the interface
     - Source (interface and the transfers of the example of #45)
     - The location of the vectors is a declared property of an object, and the device back end passes device buffers to the product
       (:ref:`solverstate_vectors`). The example of #45 is the baseline of T12
   * - A ``target`` region can run on the host without any message. A test of ``omp_is_initial_device()`` inside the region detects it
     - Measured in the example of #45
     - Rule 5 of :ref:`solverstate_vectors`: the device back end checks this at ``create`` and reports a fallback as an error

Two findings concern the build of the library rather than its interface (generated files of autotools edited by hand, ``EXTRA_DIST`` for the tests)
and are not treated here.

.. _solverstate_status:

Implemented so far: the shifted BiCG method
-------------------------------------------

The first implementation step (`#39 <https://github.com/issp-center-dev/Komega/issues/39>`_) is in the library
as an **experimental** interface; its reference is :ref:`solverobjects` and its tutorial :ref:`tutorialobjects`.
Names, arguments and codes may still change before the next release. What exists:

.. list-table::
   :header-rows: 1
   :widths: 12 50 38

   * - Layer
     - In the library
     - Not yet
   * - 0
     - The recurrences of ``komega_bicg.F90`` take an object of ``TYPE(komega_bicg_solver)``
       and reduce over the communicator of that object (``komega_*_comm`` of ``komega_math``).
       No routine of the BiCG solver refers to ``komega_vals_c`` or ``komega_vecs_c`` any more
     - ``komega_cg_r``, ``komega_cg_c``, ``komega_cocg``, the block solver, the KPM (step 3);
       ``komega_parameter``, ``komega_vals_*`` and ``komega_vecs_*`` therefore stay
   * - 1
     - ``komega_bicg_solver_create``, ``_restart``, ``_step``, ``_getcoef``, ``_getvec``, ``_getresidual``, ``_getdiag``,
       ``_getstate``, ``_agree``, ``_destroy`` in Fortran (module ``komega_bicg``) and in C (opaque handle, ``komega.h``),
       with the states and rules of :ref:`solverstate_states`
     - The version and build queries of step 1
   * - 2
     - ``komega_bicg_init``, ... of 3.0.0 on one object kept by the module (``THREADPRIVATE`` with ``--enable-threadsafe``).
       Same symbols, arguments, ``status`` and results
     - ``komega_wrap.h`` still calls these routines (it was planned to move to layer 1 in step 2)
   * - 3
     - ``komega_bicg_green``: the whole solve with ``matvec``, ``matvec_adj`` and ``project`` given as functions
       which return a code, reduced over the communicator once per iteration (code 8, "callback failed")
     - An operator description shared by the methods; KPM, time evolution, block solver (step 4)

Differences from the sketches of this page, and why:

- The type is in the existing module ``komega_bicg``, not in a new module ``komega_bicg_solver_mod``:
  no new module file has to be installed, and the Fortran compatibility layer and the object share private routines.
- The routines are called ``komega_bicg_solver_*`` and not ``komega_bicg_create``, ...:
  ``komega_bicg_restart``, ``komega_bicg_getcoef``, ``komega_bicg_getvec``, ``komega_bicg_getresidual`` and ``komega_bicg_getdiag``
  are routines of 3.0.0 with other arguments, so that the short names would have been available for five of the ten routines only.
- The agreement routine is tied to an object (``komega_bicg_solver_agree``), which carries the communicator.
- A solve in progress through ``komega_bicg_init`` is still marked in ``komega_parameter`` (``lz_conv`` is allocated),
  because this is how the four shifted solvers and the block solver recognize each other in 3.0.0
  (second ``*_init``: run-time error; ``komega_bbicg_init``: code 7). Objects do not set this mark.

The decisions of :ref:`solverstate_decisions` have **not** been taken by the review.
Where this step needed one, it took the proposal of this page, or the most conservative choice for the compatibility with 3.0.0:

.. list-table::
   :header-rows: 1
   :widths: 5 25 35 35

   * - No.
     - Point
     - Taken in this step
     - What changes if the review decides otherwise
   * - 1
     - Names
     - ``komega_bicg_solver`` (type and C handle), ``komega_bicg_solver_*``, ``komega_bicg_green``,
       ``komega_matvec_cb`` / ``komega_project_cb``, ``KOMEGA_SOLVER_*``; no new module
     - A renaming in ``komega.h``, the module, the manual, the tests and the examples.
       **Cheap before a release, a break of source and binary compatibility after it**
   * - 2
     - Layer 1 public in C
     - Yes (10 functions). ``komega_wrap.h`` is not moved, so that ``komega_bicg_getdiag`` after the wrapper is as in 3.0.0
     - Not public: the 10 C symbols are removed and only ``komega_bicg_green`` remains for C
   * - 3
     - One type per solver
     - Yes: ``komega_bicg_solver``. The states and codes (``KOMEGA_SOLVER_*``) are named without the solver, for all the types to come
     - One generic type: the C handle and the Fortran type are renamed and gain a "kind"
   * - 4
     - Second ``init``, ``finalize`` without ``init``
     - Run-time errors kept, as in 3.0.0
     - Two branches in the compatibility routines; no change of the interface
   * - 5
     - Block solver during a shifted solve
     - Code 7 kept for a solve of ``komega_*_init``. Objects are independent of it: a block solve and objects can be in progress together
     - Nothing for the objects
   * - 6
     - Communicator
     - Borrowed; no ``MPI_Comm_dup`` / ``MPI_Comm_free``, and no MPI call in ``destroy`` (``create`` and ``restart`` are collective)
     - ``MPI_Comm_dup`` at ``create`` and ``MPI_Comm_free`` at ``destroy``: ``destroy`` must then come before ``MPI_Finalize``, and ``create`` can fail in MPI.
       **A change of the ownership rule after a release breaks programs silently**
   * - 7
     - Serial library given a communicator; MPI library given none
     - Argument error (-1) in the new routines; the MPI library accepts the absence only while MPI is not initialized.
       ``MPI_COMM_SELF`` states that a solve is local. The routines of 3.0.0 accept both as before
     - Accepting them silently removes two checks; no change of the interface
   * - 8
     - 64-bit local dimension
     - ``int64_t`` / ``INTEGER(C_INT64_T)`` in ``create``, ``restart``, ``komega_bicg_green`` and the callbacks; values above ``INT_MAX`` are refused
     - 32-bit: the type of one argument of three routines and two callback types changes. **ABI**
   * - 9
     - ``--enable-threadsafe``
     - Kept, for the routines of 3.0.0 only (their object is ``THREADPRIVATE``). Objects need no option
     - Nothing in this step
   * - 10
     - Mixing libraries of different releases
     - Does not arise yet: no symbol of 3.0.0 is removed, also none of the module variables (``komega_vals.F90`` is unchanged)
     - Arises in step 3
   * - 11, 12
     - Device back end, time evolution
     - Not touched
     - --
   * - 13
     - Version and soname
     - ``-version-info`` of ``libkomega`` 1:0:1 to 2:0:2 (routines added, none removed; the soname stays ``libkomega.so.0``).
       No version macro, no version routine, no check at ``create``
     - **ABI**: another soname rule would change the file name which programs load
   * - 14
     - One set of status codes in layer 3, indices from 0
     - Not introduced: ``komega_bicg_green`` returns the ``status`` of 3.0.0 (seed index from 1), the codes 0 to 5,
       8 for an error of a callback (0 to 7 are used by the shifted and block solvers), -1 and -2
     - The return values and ``status`` of ``komega_bicg_green`` change
   * - 15
     - Checks of the operator
     - None
     - An optional argument or a separate routine
   * - 16
     - Products which add into the output
     - Left to the caller; the manual and ``komega.h`` now state that the output must be overwritten
     - A flag and a clearing in ``komega_bicg_green``
   * - 17
     - What an installation says about itself
     - Nothing added
     - --

Choices which this page did not list, and which are equally open:

- A handle is checked against ``NULL`` only (no signature word in the object): a handle used after ``destroy`` through a copy is not detected.
- ``restart`` leaves an object in existence when the replay of the data stopped or failed (state STOPPED / FAILED),
  so that the queries work; only invalid arguments and a failed allocation leave the state (none).
- In ``komega_bicg_green`` the functions of the caller are called on every process in every iteration, also after one of them failed on that process,
  and their values are reduced once per iteration (not after each function).
- ``komega_bicg_green`` uses the right-hand side as the shadow vector and offers no restart.

Effect on the copy bundled in :math:`{\mathcal H}\Phi`: ``komega_bicg.F90`` is no longer the same text as that copy, which keeps the module variables.
The statements of the kernels (the shifted equations, the seed switch, the checks and the update) are the same ones with the prefix ``s%``
on every variable of the state; a correction of the recurrences is carried over by adding or removing that prefix.
The 3.0.0 routines, the object routines and ``komega_bicg_green`` are thin layers which have no counterpart there.
:math:`{\mathcal H}\Phi` is not changed by this step.

Tests of :ref:`solverstate_tests` which exist for this step
(``test/test_solver_object.c``, ``test/test_solver_object_f.F90``, ``test/test_solver_object_mpi.c``, all in ``make check``):
T1, T2, T3, T4 and T7 without the simulated allocation failure, T6 without the recalculation at new shifts, T8 (no thread sanitizer).
T5 was run by hand against a build of the tag ``v3.0.0`` and is not in the CI; T9 is covered by the C test in every job of the CI.
The allocation failures of T4 were simulated by hand (an ``LD_PRELOAD`` replacement of ``malloc`` which refuses every request from the *k*-th on, *k* = 0 ... 39):
``create``, ``restart`` and ``komega_bicg_green`` returned -2 with nothing left allocated; this is not in ``make check``.

The serial C test compares the two ways of solving bit by bit. The Fortran test compares them within :math:`10^{-9}`
and prints in its last line how many of its comparisons were identical bit by bit: the solver does the same operations
in the same order in both ways, but the results agree to the last bit only if the products of the caller and BLAS
round in the same way for arrays at other addresses. (A first version of this test computed the products with ``MATMUL``:
on x86_64 its results then differed in the last bits between two solves, and no longer with loops in a fixed order.)
The MPI test compares within :math:`10^{-9}` as well:
MPI does not promise that ``MPI_Allreduce`` adds the contributions of the processes in the same order in every call
(MPICH 5.0.3 on four processes changes the order after the first calls on a communicator),
so that two runs of the *same* 3.0.0 routines in one program already differ in the last bits there.

.. _solverstate_decisions:

Points to be decided in the review
----------------------------------

1. **Names.** "solver" for the objects (``komega_bicg_solver``), ``create`` / ``step`` / ``destroy`` for layer 1, and the module names.
   ``komega_bicg_state`` is already taken by ``komega_wrap.h``.
2. **Is layer 1 public in C**, or only layer 3 (callbacks)? Reverse communication is what :math:`{\mathcal H}\Phi` and the Fortran callers use; a public layer 1 roughly doubles the number of reverse-communication symbols.
   ``komega_wrap.h`` is planned to stand on layer 1 (step 2); being ``static inline``, it needs symbols of layer 1 which a C program can reach:
   if layer 1 is not public in C, it either uses internal symbols or waits for layer 3 (step 4).
   Connected with this: today ``komega_bicg_getdiag`` returns the diagnostics of the last ``komega_bicg_solve`` after the wrapper has returned.
   With an object of its own in the wrapper, either the wrapper copies them to the default state before it destroys its object
   (the behaviour of 3.0.0 is kept), or the change is stated as an exception to the compatibility.
3. **One type per solver or one generic type.** The proposal is one type per solver in layer 1 (real and complex arguments differ) and a generic handle in layer 3.
4. **Second** ``init`` **and** ``finalize`` **without** ``init`` **in the old routines:** keep the run-time errors (strictly the behaviour of 3.0.0),
   or make the second ``init`` release the previous state and the lone ``finalize`` do nothing.
5. **Block solver during a shifted solve:** keep returning the code 7, or allow it once the states are separate.
6. **Communicator:** borrowed (proposal) or duplicated by the library at ``create`` (isolation from the caller's use of the communicator,
   at the price of MPI calls in ``create`` / ``destroy`` and an order constraint with ``MPI_Finalize``).
7. **A serial library given a communicator, and an MPI library given none while MPI is initialized:**
   argument errors in the new layers (proposal) or silently accepted as in layer 2.
8. **64-bit local dimension** in the new signatures, with a 32-bit limit enforced at first.
9. ``--enable-threadsafe``: keep it for layer 2 only and say so, or retire it once layer 1 exists.
10. **Mixing libraries of different releases** (``libkomega_block`` 3.0.0 with a newer ``libkomega``) is declared unsupported;
    alternatively the three symbols are kept for one more release.
11. **Device back end as a separate library** and the rule that the library never transfers a large vector implicitly.
12. **Where the time evolution stands:** its state stays in the arrays of the caller (it already satisfies the goals),
    with an optional object in layer 3 for uniformity.
13. **Version and soname.** Version macros, a version routine and the check at ``create`` are proposed.
    Is a rule needed beyond the present one for the soname, given that 2.0.0 and 3.0.0 share ``libkomega.so.0`` while the meaning of ``status[2]`` differs?
14. **One set of status codes for all the families in layer 3** (with the seed and the shift at fault returned separately, indices from 0 in C,
    and the convention of the threshold named), while the existing routines keep theirs.
15. **Checks of the operator.** An optional test of the adjoint and of the assumed symmetry in layer 3.
    A method which does not need :math:`H^\dagger v` is a separate subject and would need its own issue.
16. **Products which add into the output:** a declared convention with the clearing done by the library (proposal),
    or left to the adapter of the caller as today.
17. **What an installation says about itself.** The build query of step 1 would report every option which changes the compiled code
    (MPI, ``--enable-threadsafe``, ``zdot``); #49 records the link lines, whether MPI is used, and the Fortran compiler, but not the other options,
    and does not compare the compiler of the consumer with the module files.
    Should the files of #49 carry the same list, and should the interface of the new layers be installed as text?

References
----------

.. [gfortran-cptr] The GNU Fortran Compiler, "Working with C Pointers",
   https://gcc.gnu.org/onlinedocs/gfortran/Working-with-C-Pointers.html
.. [gfortran-roundtrip] "c_loc -> c_ptr -> c_f_pointer round trip", gfortran mailing list, April 2017,
   https://gcc.gnu.org/pipermail/fortran/2017-April/048455.html
.. [libgomp-devmem] GNU libgomp, "Device Memory Routines",
   https://gcc.gnu.org/onlinedocs/libgomp/Device-Memory-Routines.html
.. [gomp-status] The GOMP project, implementation status of OpenMP in GCC,
   https://gcc.gnu.org/projects/gomp/
