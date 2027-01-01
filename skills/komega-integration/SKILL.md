---
name: komega-integration
description: Integrate the Komega (Kω) shifted-Krylov library into an existing C, C++ or Fortran code (serial, OpenMP or MPI) that already has a Hamiltonian-vector product. Use when asked to add a Green's function, dynamical structure factor or spectrum at many frequencies with Komega (shifted CG, COCG, BiCG, block BiCG), a density of states (KPM), eigenvalues inside a contour (Sakurai-Sugiura) or a time evolution; to choose a Komega solver; to connect a matvec to the komega_* routines; or to diagnose a Komega status code, breakdown, NaN or non-convergence.
---

# Integrating Komega into an existing code

Komega (Kω) solves `(z_k - H) x_k = b` for many shifts `z_k` in one Krylov
process and returns the projections `<l_i|x_k>`, i.e. Green's functions
`G_ij(z) = <i|(z - H)^{-1}|j>`. The library never sees `H`: the host code
computes `H v` (and for BiCG `H^dagger v`) itself. Your task is to connect the
host's existing product to the library with the smallest possible change, and
to prove the result against an independent reference.

`${CLAUDE_SKILL_DIR}` below is the directory of this file (Claude Code
substitutes it; elsewhere read it as "the directory that contains SKILL.md").

## Rules

1. **Never write a Komega call from memory.** Every routine name, argument
   list and status code must be read from the *installed* `komega.h`,
   `komega_wrap.h` or the reference of the same release. Releases differ
   (step 2). If a routine is not declared in the installed header, it does
   not exist for this project: say so instead of using it. (Fortran: the
   `.mod` files cannot be read; the C header lists the same routines with
   the same arguments, see references/fortran-interface.md.)
2. **Keep the host's data layout.** Use its basis, its vector type, its
   index order and its MPI distribution as they are. Do not copy vectors
   into a new layout and do not re-implement the Hamiltonian.
3. **Small diff.** One new source file with the Komega loop, a few lines
   in the build system, at most one call site (none for a standalone
   program). Do not reformat or refactor unrelated code. The checks helper
   (`komega_host_checks.*`) is a test aid, see references/recipes.md.
4. **No silent fallback.** A status that is not "converged" is an error to
   report with its code, not a result. No CPU fallback reported as a GPU
   run, no serial run reported as an MPI run.
5. **Stay inside the project.** Do not edit the user's home directory or
   Claude settings, do not install software system-wide, do not commit,
   push or post anywhere unless the user asked for that.

## Procedure

### 1. Survey the host project

Read before writing. Record the answers in a short table for the report.

- Language(s), compiler(s), build system (Make, CMake, Autotools, other).
- Parallelism: MPI (which communicator the vectors live on), OpenMP, GPU.
- The matrix-vector product: its exact signature, whether it adds to or
  overwrites the output, whether it applies `H`, `H - E0` or `-H`, whether
  input and output may alias, what it does to halo/ghost elements.
- Vector type (real or complex, double precision?), length (global vs
  local), index base, storage order of multi-component vectors.
- Is `H` real symmetric, complex Hermitian, complex symmetric, or general?
  Is a product with `H^dagger` available? (Do not trust comments: step 4
  tests it.)
- Existing tests or reference data that can serve as a check.

### 2. Find out what the installed Komega provides

```sh
sh "${CLAUDE_SKILL_DIR}/scripts/komega_probe.sh" /path/to/komega/prefix
```

It lists the headers, the Fortran module files (and the compiler that wrote
them, to compare with the host compiler: `FC=<host compiler> sh ...`), the
libraries and what they need at link time (BLAS, OpenMP, MPI), a suggested
link line, and the routines the header declares. Then **read the installed
header**: for the wrapper path the comments of `komega_wrap.h` (the problem
structure and the block above `komega_bicg_solve`, about 60 lines) are the
specification; for the low-level path the top comment of `komega.h` and
the prototypes of the solver in use (references/c-interface.md says where). If no Komega is installed, ask the user where it is or
whether to build it (`./configure --prefix=... && make && make install`;
add `--with-mpi=yes FC=mpif90` for MPI, and with gfortran 10 or later also
`FCFLAGS="-O2 -fallow-argument-mismatch"`, without which the MPI build
stops with a compile error); do not vendor a copy silently.

`interface = before 3.0.0` means: only the four shifted solvers with the
low-level routines, no `komega_wrap.h`, no NaN/Inf status code, no KPM,
Sakurai-Sugiura, time evolution or block solver. Use
`templates/c/komega_green_lowlevel.c` or the Fortran template then, and tell
the user what the newer release would add.

### 3. Choose the method

Read [references/solver-selection.md](references/solver-selection.md). In
short, for `G(z)` at many `z`:

| `H` | shifts `z` | solver | products per iteration |
|---|---|---|---|
| real symmetric | real | `komega_cg_r` | `H v` |
| complex Hermitian | real | `komega_cg_c` | `H v` |
| real or complex **symmetric** (`H^T = H`) | complex | `komega_cocg` | `H v` |
| anything else, incl. complex Hermitian with complex `z` | complex | `komega_bicg` | `H v` and `H^dagger v` |
| several right-hand sides at once (3.x) | complex | `komega_bbicg` | block `H V`, `H^dagger W` |

`komega_bicg` with the same product for both callbacks is correct **only**
for a Hermitian `H`. If `H` is not Hermitian and the host has no adjoint
product, stop and report the options listed in solver-selection.md; do not
pass `H v` twice.

### 4. Write the connection

Start from the template that matches, copy it into the host project and
replace the parts marked `HOST:`:

- C, Komega 3.x: [templates/c/komega_green.c](templates/c/komega_green.c)
  (callbacks through `komega_wrap.h`) with
  [templates/c/komega_host_checks.h](templates/c/komega_host_checks.h).
- C, low-level loop (any release; other solvers than BiCG):
  [templates/c/komega_green_lowlevel.c](templates/c/komega_green_lowlevel.c).
- C with MPI: [templates/c/komega_green_mpi.c](templates/c/komega_green_mpi.c).
- Fortran (serial, and MPI with `-DUSE_MPI`):
  [templates/fortran/komega_green.F90](templates/fortran/komega_green.F90)
  with [templates/fortran/komega_host_checks.F90](templates/fortran/komega_host_checks.F90).
- Build: [templates/build/Makefile](templates/build/Makefile),
  [templates/build/CMakeLists.txt](templates/build/CMakeLists.txt). Both work
  with 2.0.0 and 3.0.0 (paths by hand). With a later installation for which
  the probe reports them, `CMakeLists.txt` uses the CMake package by itself,
  and the `Makefile` has a separate target `komega_green_pc` for pkg-config.

Details: [references/c-interface.md](references/c-interface.md),
[references/fortran-interface.md](references/fortran-interface.md),
[references/mpi-integration.md](references/mpi-integration.md). For KPM,
Sakurai-Sugiura, time evolution and the block solver the installed examples
(`PREFIX/share/komega/example/c/*.c`) are the templates; do not copy them
into the skill's files.

Points that go wrong most often:

- The library wants the **unshifted** product `H v`, and solves `(z - H) x = b`
  (not `H - z`). If the host's routine applies `H - E0`, shift `z` instead.
- The product must **overwrite** its output. A host routine that
  accumulates (`out += H v`) is wrapped: clear `out`, then call it.
- A correlation function `<psi|A^dagger (z - H)^{-1} B|psi>` is: right-hand
  side `B|psi>`, projection onto `A|psi>` kept by the caller
  ([references/recipes.md](references/recipes.md)).
- `r_l` is the projection of the **current** `v2`, computed *before* the
  products and the update of that iteration: `r_l(i) = <l_i|v2>`, the
  complex conjugate is on `l_i`.
- The convergence threshold is on the 2-norm of the residual, not relative
  to `|b|` (the block solver is the exception: relative).
- Only one solve of the shifted solvers can be active at a time (global
  state in the library): finish and `*_finalize` one before the next
  `*_init`, on every path, and do not call the library from inside an
  OpenMP parallel region.
- C callers link with the **Fortran** compiler that built the library;
  Fortran callers must use that same compiler for the `.mod` files.

Run `komega_host_probe()` (C) or the equivalent inner-product test once on
the host's operator before solving: it tells whether the claimed adjoint is
one, and whether `H` is Hermitian or symmetric.

### 5. Validate

Follow [references/validation.md](references/validation.md). The minimum:

1. a small instance of the host's own model compared with an independent
   direct solution at every shift (the dense solve of
   `komega_host_checks.h`, LAPACK, or a closed form), to at least 1e-8;
2. the status code and the residuals returned by the library;
3. with MPI: the same numbers with 1 process and with at least two other
   process counts, including one that leaves a process with few or no
   elements if the host allows it;
4. if restart or recalculation is used: continued = uninterrupted.

A converged status alone is not a validation.

### 6. Report

(Example tables: references/recipes.md.) Give the user, in this order: the change (files, lines), the build command
that was actually run, the comparison with the reference (numbers, not
"matches"), what was **not** verified (e.g. large sizes, other MPI
libraries, GPU), and the remaining constraints (single active solve, need
for `H^dagger`, version requirements). If something failed, the status
code and what [references/troubleshooting.md](references/troubleshooting.md)
says about it.

## Reference files

- [references/solver-selection.md](references/solver-selection.md): the
  mathematical preconditions of every method, as implemented.
- [references/recipes.md](references/recipes.md): correlation functions,
  threshold and `itermax`, what the delivered code contains (checks,
  output, parameters), example tables for the survey and the report.
- [references/c-interface.md](references/c-interface.md): C and C++.
- [references/fortran-interface.md](references/fortran-interface.md).
- [references/mpi-integration.md](references/mpi-integration.md).
- [references/validation.md](references/validation.md).
- [references/troubleshooting.md](references/troubleshooting.md): status
  codes, breakdowns, NaN, non-convergence, version mismatch, link errors.
- `scripts/komega_probe.sh`: what an installation provides.
- `tests/run_template_tests.sh`: compiles and runs the templates against an
  installation (`KOMEGA=/prefix sh tests/run_template_tests.sh`).
