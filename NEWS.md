# Changes of Kω

## 3.0.0

The first release since 2.0.0. The shifted solvers got error handling, tests and a C layer;
four methods were added, each with a reference section, a tutorial and an example program
in the library manual (English and Japanese).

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
  tests; it is not installed). See `python/README.md`.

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

<!-- PLACEHOLDER (to be filled before the release): ShiftK: computation as a library, driven from Python -->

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
  and, when Python 3 and NumPy are available, tests through the Python interface and the sample program.
- `make install` also installs the sample inputs of `ShiftK.out` to `share/komega/sample`
  and the example programs to `share/komega/example` (C and Fortran).
- The extension of the Fortran module files follows the compiler (not always `.mod`); the
  modules of the new methods are installed as well.
- The shared libraries have libtool version information. `libkomega` keeps its soname
  (`libkomega.so.0` on Linux; 2.0.0 had no version information, which libtool takes as 0:0:0):
  no routine of 2.0.0 was removed or changed.
- Continuous integration on GitHub Actions.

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
- **Build.** LAPACK is needed for `libkomega_ss`, `libkomega_expm`, `libkomega_block`, the tests
  and `ShiftK.out`; `libkomega` needs BLAS only, as before. An MPI build with gfortran 10 or
  later needs `-fallow-argument-mismatch` in `FCFLAGS`.
  `--disable-zdot` is now chosen automatically where it is needed (it was off by default).
