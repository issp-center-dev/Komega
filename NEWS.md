# Changes of Kω

## Unreleased

- **Experimental** (names and arguments may change before the next release): solver objects of the
  shifted BiCG method. `komega_bicg_solver_create` / `_restart` / `_step` / `_getcoef` / `_getvec` /
  `_getresidual` / `_getdiag` / `_getstate` / `_agree` / `_destroy` do the iteration of
  `komega_bicg_update` on an object of the caller (C: an opaque handle in `komega.h`; Fortran:
  `TYPE(komega_bicg_solver)` of the module `komega_bicg`), so that several solves can be in progress
  in one process, in any order and on several threads, and a failed one is simply destroyed and
  created again; no call ends the program (invalid arguments and failed allocations are reported by
  a code). `komega_bicg_green` runs a whole solve from functions for `H v`, `H^dagger v` and the
  projection which return an error code; with MPI an error on one process stops all of them.
  Examples `example/c/green_pair.c` and `example/fortran/green_pair.F90`, reference "Solver objects
  of the shifted BiCG method", tutorial "Two Green's functions in one process".
  The routines of 3.0.0 (`komega_bicg_init`, ...) keep their names, arguments, `status` and
  results; inside the library they act on one object kept by the module. `komega_wrap.h`, the other
  three shifted solvers and the block solver are unchanged. `libkomega` gets `-version-info 2:0:2`
  (routines added; the soname stays `libkomega.so.0`).
- **Experimental** Python interface of the library: `komega.green(H, rhs, z, left=...)` computes
  the Green's functions `<l_a|(z_k - H)^-1|rhs>` at many frequencies from a NumPy array (or
  anything with `H @ v`) or from functions for `H v` and `H^dagger v`, and `komega.BiCGObject`
  does the same iteration step by step. Both work on the solver objects above, so several
  calculations can be in progress at once (also one inside the product of another); the result is
  a `complex128` array of shape `(nl, nz)`; a calculation which does not converge raises
  `komega.NotConverged`, an exception in a product is passed on, and the object of the library is
  released in every case. Serial only. `python/komega.py` stays a single file (ctypes, no compiled
  extension) installed in `share/komega/python`; a `pyproject.toml` next to it makes it
  installable with pip in a virtual environment, where `libkomega` is found through `KOMEGA_LIB`
  or, new, `pkg-config`. The package is not published on PyPI. The existing functions of
  `komega.py`, `shiftk.py` and the environment variables are unchanged; no library changes.
  Example `example/python/green_chain.py` (compared with `numpy.linalg.solve` and with the output
  of `example/c/green_chain.c`), reference "Python interface", tutorial "Green's functions from
  Python", tests `python/test_green.py` and `python/test_install.sh` (new virtual environment).
- Shifted block BiCG solver: deflation. `komega_bbicg_init_defl` accepts right-hand sides which are
  linearly dependent or zero (tolerance `deftol`, relative to each column) and returns the solutions
  of all the original columns; a block which loses rank during the iteration no longer ends it
  (narrower blocks when both blocks lose the same number of columns, a restart from the new right
  block otherwise, and also at a near breakdown). A column is left out when it is dependent at the
  rounding level, or small and without effect on the residuals at the level of the threshold; what
  is left out is followed and is part of the reported residual norms. `komega_bbicg_getdefl`
  returns the widths, the numbers of deflations and restarts and what was dropped from each
  right-hand side, `komega_bbicg_getresidual_col` the
  residual norm of each right-hand side at each shift. Python: `komega.solve_block(...,
  deflation=True, deftol=...)`. Examples `example/c/spin_block.c` and `python/spin_block.py`;
  tutorial "Dependent right-hand sides with the block solver".
  `komega_bbicg_init` is unchanged: it still returns the status 6 for such blocks, and its results
  for blocks of full rank are the same to the bit. No status code changed its meaning for existing
  callers; after `komega_bbicg_init_defl` the code 6 of `komega_bbicg_update` means that what was
  left out (of the right-hand sides or during the iterations) is above the threshold. For a block
  of full rank `komega_bbicg_init_defl` gives the numbers of `komega_bbicg_init` to the bit until
  the first column is left out or the first restart (if the shadow block was not replaced at the
  start); it costs one more Gram matrix of two blocks
  in each iteration. `libkomega_block` is now `-version-info 1:0:1` (new routines, same soname).
- New routine `komega_ss_diagnose` in `libkomega_ss` (C prototype in `komega.h`, Python
  `komega.ss_diagnose`): a post-processing step for the poles of `komega_ss_eig`. It gathers the
  poles closer than a given distance into clusters, sums their residue matrices and returns the
  singular values and the numerical rank of each sum (the number of states of the eigenvalue which
  the vectors see: a lower bound of the degeneracy), with the spread of each cluster and its
  distance to the others. The distance and the rank threshold are separate arguments.
  `komega_ss_eig` and its status are unchanged; the interface version of `libkomega_ss` goes from
  0:0:0 to 1:0:1 (routine added, soname unchanged). New examples `example/c/residue_rank.c` and
  `example/python/residue_rank.py` (a doubly degenerate excitation of the Heisenberg ring of 8
  sites, checked against a dense diagonalization), tutorial "How many states does a probe see?",
  and a section on what these ranks do and do not prove in the reference and the algorithm pages.
- `configure` also compares the values of BLAS `zdotc`/`zdotu` with sums written in Fortran and chooses
  `--disable-zdot` when they differ. OpenBLAS 0.3.26 and 0.3.27 return a wrong real part with their
  kernel `armv8sve` on aarch64 (Ubuntu 24.04 packages 0.3.26; the kernel is selected at run time, on
  processors with SVE for which OpenBLAS has no kernel of its own); the solvers with complex shifts
  then did not converge or gave wrong results without an error. When the values differ and
  `--enable-zdot` was given, the BLAS routines are still used and `configure` only gives a warning.
  LAPACK routines of such a library are not covered by this (`ZHEEV` was wrong with the same kernel).
  See "BLAS libraries whose ZDOTC / ZDOTU give wrong values" in the installation page of the manual.
- `make install` writes a CMake package (`lib/cmake/Komega`: `find_package(Komega CONFIG)`,
  targets `Komega::komega`, `Komega::block`, `Komega::ss`, `Komega::expm`) and pkg-config files
  (`komega.pc`, `komega-block.pc`, `komega-ss.pc`, `komega-expm.pc`), so that other projects find
  the libraries, the Fortran module files and the BLAS / LAPACK link lines without writing them by
  hand. The build with `configure` and `make` is unchanged. `example/cmake` builds the example
  programs in this way (manual: "Install").
- New example `example/c/green_square.c`: the matrix-vector product written with OpenMP target
  directives (it runs on a GPU when the compiler offloads, and on the host otherwise), the solver on
  the host. Tutorial "A matrix-vector product on a GPU (C, OpenMP target)", with times measured on one kind of machine.
  The library itself is unchanged and has no GPU code.
- `skills/komega-integration` (installed to `share/komega/skills`): a skill for coding agents
  (Claude Code) which adds Kω to an existing C, C++ or Fortran program — choice of the solver,
  templates with checks of the matrix-vector products of the host program, build files, a script
  that describes an installation. Tutorial "Integrating the library into your own program".
- The manual has a section "Development notes" with a design note on the state of the solvers
  (what 3.0.0 keeps in module variables, and a proposal for solver objects). Its first step, the
  solver objects of the shifted BiCG method, is the experimental interface of the first item above;
  the rest of the proposal is not implemented.
- `*_getresidual` of the four shifted solvers returns the largest number of the type
  (`HUGE(1d0)`, `DBL_MAX`) as long as no residual vector has been computed since `*_init`, in
  particular after a first iteration which ended with an error before it computed one. Until now
  it returned 0 or the residual of an earlier calculation of the process then, which looked like a
  converged result (also through `komega_bicg_solve` of `komega_wrap.h`).
- `make check` keeps a `PYTHONPATH` of the caller for the Python tests (it was replaced).
- `ShiftK.out`, `libshiftk` and `shiftk.py`: the verdict at the end of the iteration (the
  libraries in `src/` are unchanged).
  - A calculation which reached `maxloops` without convergence was reported as converged when the
    restart files were not written (`outrestart = .FALSE.`, the default): `Converged in iteration`
    in the output, `status` = (`maxloops`, 0, seed) from `shiftk_green`, `converged = True` in
    Python. `shiftk.py --method ss`, which solves without the restart files, then printed
    eigenvalues of an unconverged solution with the exit status 0. Now it is
    `Not Converged in iteration`, `status` = (-`maxloops`, 1, seed), `converged = False` and the
    exit status 3 of `--method ss`, as with the restart files.
  - `maxloops` counts the iterations of a restarted calculation together with those of the saved
    run, also without the restart files (it was `maxloops` further iterations then): a restart
    without the restart files needs a `maxloops` above the number of the saved iterations to iterate.
  - The restart of a saved run which had converged does no iteration and reports it as converged
    (it did one more iteration, which could end with `Alpha becomes infinity`); the restart of an
    unconverged run which had already done `maxloops` iterations or more reports `Not Converged`. Neither
    rewrites the restart files nor `residual.dat`. `maxloops` of the library (`shiftk_get_info`,
    `info()`) is no longer raised to the number of the saved iterations by such a restart.
  - `maxloops = 0` (or less) in the input file is the dimension, as in `shiftk_set_cg` (it gave
    "converged in 0 iterations" with G = 0).
- Japanese manual: `Convfactor` is the threshold of the 2-norm of the residual vector, as in the
  English manual and in the code (it said the squared norm divided by the dimension).
- `--enable-threadsafe` (experimental): the flag "use MPI or not" of the shifted solvers and of the
  block solver (`lmpi`) is now a value of the thread, like the rest of their state. Until now the
  threads shared it: in an MPI build, a thread that passed a communicator and one that did not
  disturbed the inner products of each other (wrong results, or `MPI_Allreduce` with an invalid
  communicator). Threads that all made the same choice were not affected. `make check` of such a
  build runs one calculation per thread (`test/test_threadsafe.F90`), and CI builds the option,
  with and without MPI. See `--enable-threadsafe` in the installation page of the manual for what
  the option needs (OpenMP, a thread-safe BLAS, the thread level of MPI).
- New examples: `example/fortran/green_cg_r.F90`, `green_cg_c.F90` and `green_cocg.F90` (one
  short program for each of the other three shifted solvers; `make solvers` / `make run_solvers`
  in the installed directory) and `example/c/green_chain_mpi.c` (shifted BiCG with the vectors
  distributed over MPI processes: local dimension, exchange of boundary values, a projection
  reduced over the processes, the communicator; `make green_chain_mpi` / `make run_mpi`). The
  Fortran tutorial has a section on the three programs and there is a new tutorial page
  "Vectors distributed over MPI processes". `make check` and the CMake project of the examples
  run them; the MPI one only in MPI builds, where `make check` runs it on one and on several
  processes (also through its installed `Makefile`) and the CMake project on one process.
- `make check` compiles a C++ program which includes `komega.h`, `komega_wrap.h` and
  `komega_expm_wrap.h` and calls the solvers with `std::complex<double>` data
  (`test/test_cxx.cpp`; skipped when there is no C++ compiler; the environment variable `CXX`
  chooses it), tests `status(2) = 3` (a shift on
  a Ritz value: the `pi` of that shift vanishes) for all the four solvers, and compares
  `dynamicalG.dat` of the samples `denovo` and `from_file` with the reference files shipped in
  their `output` directories (`python/test_shiftk.py`), which it also uses for a restart.
- `app/sample/denovo/output`: the restart files are now a complete set of one run.
  `RHSVec.dat0` (needed by `calctype = "restart"` since 3.0.0 when the right-hand side vector is
  generated) was missing, so that a restart from the shipped files was refused; `TriDiagComp.dat`
  and `ResVec.dat0` are replaced by those of the run that wrote it. `dynamicalG.dat` is unchanged.
  These three files depend on the random start vector of the run and are not reproduced by
  another run (see `README.md`).

## 3.0.0 (2026-12-28)

The first release since 2.0.0. The shifted solvers got error handling, tests and a C layer;
four methods were added, each with a reference section, a tutorial and an example program
in the manual (English and Japanese).

### New methods

All of them use the matrix only through matrix-vector products supplied by the caller,
as the shifted solvers do.

- **Sakurai-Sugiura method** (`komega_ss_points`, `komega_ss_eig`; library `libkomega_ss`, needs LAPACK):
  the eigenvalues inside a circle of the complex plane and their weights, from the projected
  solutions of the shifted solvers at quadrature points on the circle.
- **Kernel polynomial method** (`komega_kpm_init`, `_update`, `_dos`, `_green`, `_finalize`; in `libkomega`, BLAS only):
  Chebyshev moments, and from them the density of states and the Green's function
  with the Jackson or the Lorentz kernel, or without a kernel.
- **Krylov-subspace time evolution** (`komega_expm_init`, `komega_expm_update`; library `libkomega_expm`, needs LAPACK):
  `exp(cH)v` for a complex `c` (real and imaginary time) with adaptive sub-steps and an error estimate.
- **Shifted block BiCG** (`komega_bbicg_init`, `_update`, `_getresidual`, `_finalize`; library `libkomega_block`, needs LAPACK):
  several right-hand sides in one Krylov process. It has no deflation (it stops with a status
  of its own when the block becomes linearly dependent) and no restart.

`libkomega_ss` needs no MPI (it works on small projected arrays); the other three reduce their
inner products over the processes like the shifted solvers.

Linking: `-lkomega_ss`, `-lkomega_expm` and `-lkomega_block` are given before `-lkomega`,
followed by LAPACK and BLAS (for example `-lkomega_expm -lkomega -llapack -lblas`).
`libkomega_expm` and `libkomega_block` call routines of `libkomega`; `libkomega_ss` does not,
but it works on the solutions of the solvers in `libkomega`.

### C, C++ and Python

- `komega_wrap.h`: a header-only C layer over `komega_bicg_*`. The matrix is given as callback
  functions; `komega_bicg_solve` runs the loop, `komega_bicg_recalc` evaluates other frequencies
  from the saved data, status codes have names (`enum komega_code`) and messages,
  and an `MPI_Comm` can be passed as it is.
- `komega_expm_wrap.h`: the same for the time evolution (`komega_expm_apply`).
- `komega.h` can be included from C and from C++ (`extern "C"`), and declares all the new routines.
- `python/komega.py` calls the libraries through `ctypes` (for trying the library and for the
  tests; it is not a supported interface of the library). See `python/README.md`.
  `make install` puts it in `share/komega/python` next to `shiftk.py`, the Python front end
  of the sample program (below), which uses it.

### Shifted solvers (`komega_cg_r`, `komega_cg_c`, `komega_cocg`, `komega_bicg`)

- NaN or Inf (for example in the vectors given by the caller) stops the iteration with
  `status(2) = 5` instead of being propagated silently.
- A breakdown (`status(2)` = 2, 3, 4) or `status(2) = 5` found before the update returns at once:
  `x` keeps the value of the previous iteration.
- With MPI, every decision to stop is taken from quantities reduced over the processes,
  so that all the processes stop at the same iteration.
- The first iteration of all the four solvers is centred at the Rayleigh quotient of the
  right-hand side. With BiCG this removes a loss of accuracy which was observed when the
  right-hand side is close to an eigenvector; for the other three solvers no difference was
  measured in a scan over random cases.
- Shifts which have converged are frozen: their `pi` is no longer rescaled at seed switches.
  Before, a long iteration for the last shifts could overflow `pi` of the first converged ones
  and stop the solver, or make `*_restart` reject the saved data.
  `*_getresidual` returns, for a converged shift, the residual norm at its convergence
  (0 for a shift which was frozen while `*_restart` replayed the saved iterations: the
  residual norms of those iterations are not saved).
- `komega_bicg_getdiag`: the scalars of the last update, to find out where a breakdown appeared.
- `*_restart` stops with `status(2) = 5` when the saved data contain NaN or Inf, or when one appears in the replay.

### Sample program ShiftK

- The computational part of the sample program (Hamiltonian-vector product from a file or for
  the spin chain, ground state by LOBPCG, shifted COCG/BiCG iteration, restart files) is now a
  library, **`libshiftk`**, with the C header `shiftk.h` (usable from C++): `shiftk_run` does a
  whole input file; `shiftk_init`, `shiftk_set_ham_file` / `_chain`, `shiftk_set_rhs_file` /
  `_ground` / `shiftk_set_rhs`, `shiftk_green` (normal, restart, recalc), `shiftk_ham_prod`,
  `shiftk_energy_range`, the getters and `shiftk_finalize` do it step by step and in memory.
  Every function returns 0 or an error code; the library contains no `STOP`, and a file which
  can not be read or written, a wrong size in a file and a failed allocation are error codes
  too (not run-time errors which would end the calling program). The exception is the memory
  which `libkomega` allocates itself (the vectors of the solver and, with `outrestart`, the
  storage of `maxloops` iterations): its routines have no status for it, and the process ends
  if it runs out there. `libshiftk` tries the same amount first, which is not a guarantee.
  One calculation at a time in a process.
- **`ShiftK.out`** is a thin main program over this library. Input files, output files and
  messages are unchanged, apart from the points listed under "Compatibility" below.
- **`python/shiftk.py`** loads the library through `ctypes` (Python 3 and NumPy; serial):
  `python3 shiftk.py namelist.def` reads the input file of `ShiftK.out` and writes the same
  files. `--method kpm` and `--method ss` compute with methods `ShiftK.out` does not have, from
  the Hamiltonian of the library and the routines of this release: the Green's function by the
  kernel polynomial method (`output/dynamicalG_kpm.dat`, `output/kpm_moments.dat`) and the
  eigenvalues in a circle by the Sakurai-Sugiura method (`output/ss_eig.dat`). The same functions
  are available as a module (`import shiftk`). `make install` puts it in `share/komega/python`.
  The interval of the kernel polynomial method is checked: unless both `--emin` and `--emax` are given, the
  bounds by LOBPCG must be converged (`shiftk_energy_range` returns their residual and whether
  they are, and computes them again after `shiftk_set_cg` or while they are not), and a given interval which does not contain them is an error.
  For parallel calculations with MPI use `ShiftK.out`, or call the library from a program which
  has called `MPI_Init` (the library then uses `MPI_COMM_WORLD`; tested in `make check` of an
  MPI build); a program which has not, such as the Python front end, runs serially.
- `example/c/shiftk_green.c`: the library called from C, checked against a direct solution.
- `app/sample/restart`: a three-step example of an interrupted run, its restart and a
  recalculation at other frequencies.
- When the right-hand side vector is generated by the program (`InVec = ""`), it is saved with
  the restart files (`output/RHSVec.dat*`) and `calctype = "restart"` continues with the saved
  vector. Before, the vector was computed again in the restart; it starts from random numbers
  and its iteration is limited by `maxloops` too, so that after a run interrupted by a small
  `maxloops` the restart used another vector and gave a wrong result without any message.
- The manual has a new page on the sample program, "Library and Python front end"
  (English and Japanese), with the reference of the C interface, and three tutorial pages
  (the Python command, restart and recalculation, the C example).

### Bug fixes

- `komega_cg_r_finalize` did not deallocate `lz_conv` when `itermax` was 0, so that the next
  `komega_cg_r_init` failed.
- Out-of-bounds write to `v12(1)` when `ndim` is 0 (an empty MPI partition).
- `*_restart` with `0 < itermax < iter_old` wrote the restart history beyond the end of its
  arrays (see "Compatibility" below for the present rule).
- With a BLAS whose `zdotc`/`zdotu` return their result through a hidden argument
  (for example Accelerate on macOS) the library crashed unless `--disable-zdot` was given;
  see "Build" below.

### Build, tests and samples

- `configure` detects how the BLAS returns the result of `zdotc` and chooses `--disable-zdot`
  automatically when needed (and when cross-compiling). `--enable-zdot` and `--disable-zdot` override the test.
- `make -j`, `make dist` and `make distcheck` work.
- `make check` runs a test suite: the Fortran drivers, C tests of every solver and of the new
  methods against dense solutions, the example programs, multi-process tests in MPI builds,
  and, when Python 3 and NumPy are available, tests through the Python interface and the sample program
  (`ShiftK.out` and `shiftk.py` against each other and against dense solutions, restart and
  recalculation, the error codes of `libshiftk`).
- `make install` also installs `libshiftk` and `shiftk.h`, `shiftk.py` and `komega.py` to
  `share/komega/python`, the sample inputs of `ShiftK.out` to `share/komega/sample`
  and the example programs to `share/komega/example` (C and Fortran).
- The extension of the Fortran module files follows the compiler (not always `.mod`); the
  modules of the new methods are installed as well.
- The shared libraries have libtool version information. `libkomega` keeps its soname
  (`libkomega.so.0` on Linux; 2.0.0 had no version information, which libtool takes as 0:0:0):
  no routine of 2.0.0 was removed or changed.
- Continuous integration on GitHub Actions.

### Manual

- The manual of the library and the manual of the sample program are one manual per language
  now (`doc/en`, `doc/ja`), with one page per tutorial and per library, a table of the methods,
  these release notes, and on every page a link to the same page in the other language.
- `make docs` builds the HTML and the PDF of both languages (`doc/_build`); the Python packages
  it needs are listed in `doc/requirements.txt`. `make pngdocs` was removed.
- The manuals are published per version at https://issp-center-dev.github.io/Komega/ :
  `stable/` is the newest release (from 3.0.0 on), `latest/` the `master` branch, and each release
  keeps its own directory (`3.0.0/`, ...). Every page has a switch to the same page of the other versions, and
  the addresses of the manuals before 3.0.0 lead to the new pages. `doc/README.md` describes how
  the manual is built and published.

### Compatibility with 2.0.0

- **Routines.** The argument lists of all the routines of 2.0.0 (`*_init`, `*_restart`,
  `*_update`, `*_getcoef`, `*_getvec`, `*_getresidual`, `*_finalize` of the four solvers) are
  unchanged, in Fortran and in `komega.h`. Nothing was removed. A program written for 2.0.0
  compiles and links as before, with `-lkomega` and BLAS only.
- **`status(2)`.** The values 0 to 4 keep their meaning. The new value 5 (NaN or Inf) can be
  returned by `*_update` and `*_restart`. A program which takes every non-zero value for
  "`itermax` reached" should be changed to look at the value.
- **`status(3)`** is the index of the seed shift as before; when the iteration stops because of a
  breakdown or NaN/Inf found for a particular shift, it is the index of that shift.
- **`*_restart`** returns only 0, 1, 3 and 5 in `status(2)` (it replays the saved coefficients;
  2 and 4 belong to `*_update`). If `itermax` is positive and smaller than `iter_old`, the limit
  of the iterations is regarded as `iter_old`: `status(2) = 1` is returned unless the calculation
  has converged. (2.0.0 allocated the arrays of the restart data with `itermax` and wrote
  `iter_old` entries into them.)
- **Numbers.** The results agree with those of 2.0.0 within the convergence threshold, but not
  bit by bit: the centred first iteration and the frozen shifts change the rounding, and the
  number of iterations can differ by a few.
- **After a failure.** In 2.0.0 the update was carried out also when a breakdown was detected,
  so that `x` could contain Inf or NaN afterwards. Now a breakdown or NaN/Inf which is detected
  before the solution is updated leaves `x` at the value of the previous iteration. A failure
  which is found later in the same call (in the seed switch, in the residual norm, or because
  `x` itself overflowed) is returned after `x` was updated.
- **One solve at a time**, as in 2.0.0: the solvers keep their state in module variables,
  shared by the four solvers and by the block solver.
- **Build.** LAPACK is needed for `libkomega_ss`, `libkomega_expm`, `libkomega_block`, the tests,
  `libshiftk` and `ShiftK.out`; `libkomega` needs BLAS only, as before. An MPI build with gfortran 10 or
  later needs `-fallow-argument-mismatch` in `FCFLAGS`.
  `--disable-zdot` is now chosen automatically where it is needed (it was off by default).
- **`ShiftK.out`.**
  - The exit status is 1 after an error (unreadable input file, wrong dimension, invalid
    `calctype`, ...). In 2.0.0 a serial build ended with `STOP`, i.e. with the status 0;
    an MPI build called `MPI_ABORT`, as it still does.
  - A file which can not be opened or written ends the program with the status 1 and the
    message `ERROR ! Cannot open <file>` or `ERROR ! Cannot write <file>`. This includes a full disk: every output file is checked after
    it was closed (size and last line), because the Fortran run-time library does not always
    report it; 2.0.0 ended with the status 0 and truncated files. As a consequence the output
    files (`residual.dat`, `output/*`) must be regular files: a link to `/dev/null` is an error.
  - If LOBPCG has not converged within `maxloops`, a line
    `WARNING ! LOBPCG did not converge within maxloops.` with the residual is printed.
  - `calctype = "recalc"` with `outrestart = .TRUE.` leaves the restart files as they are.
    2.0.0 rewrote them after the recalculation: `output/ResVec.dat*` with residual vectors which
    had never been set in that run (the file was no longer usable for a restart), and
    `output/TriDiagComp.dat` again, with the seed frequency of the new grid.
  - A namelist group missing in the input file is reported as an error of the input file
    (status 1). In 2.0.0 the end of the file was not handled, and the program ended with a
    run-time error of the Fortran library.
  - `calctype = "restart"` of a calculation with a generated right-hand side vector
    (`InVec = ""`) needs `output/RHSVec.dat*`, which 2.0.0 did not write: such restart files
    of 2.0.0 are refused with a message. Restart files of calculations with `InVec` are read as before.
  - A missing or incomplete file of `InHam`, of `InVec` or of the restart data is an error with a
    message. 2.0.0 opened these files without checking that they exist and read them without
    checking the result, which ends in a run-time error of the Fortran library.
