# Recipes and conventions for the delivered code

## Correlation function `<psi|A^dagger (z - H)^{-1} B|psi>`

This is the usual request (dynamical structure factor, optical
conductivity, spectral function). The templates show the special case of
unit vectors; the general case differs in three places only:

1. **right-hand side** `b = B|psi>`: apply the host's operator once, before
   the solve;
2. **projection vector** `l = A|psi>`: apply once, keep it (C: in the
   `ctx` structure; Fortran: in the host's module), and compute in every
   iteration `r_l[0] = sum_k conj(l[k]) * v[k]` (`DOT_PRODUCT(l, v)`), with
   `nl = 1`. With MPI: reduce this sum over the communicator;
3. **result** `x[k] = <l|(z_k - H)^{-1}|b>` directly; nothing to
   post-process.

Several operators `A_1 ... A_nl` at once: `nl` projection vectors, `r_l[i]`
for each, `x[i + nl*k]`. Several right-hand sides: one solve each (or the
block solver, 3.x).

Shadow vector (BiCG, low-level loop): `v4 = b`. The wrapper does this
itself. `A = B` gives the diagonal element, whose spectral function
`-Im G / pi` is non-negative for a Hermitian `H`; for `A != B` it need not
be.

If `|psi>` is an eigenstate with energy `E0` and the spectrum is wanted as a
function of the excitation energy `omega`, use `z = omega + E0 + i eta`
(the library wants the unshifted `H`).

Normalize instead of loosening the threshold: with `|b|` far from 1 either
solve for `b / |b|` and multiply `G` by `|b|` (and by the norm of `l` if
that was normalized too), or set `threshold = tol * |b|`.

## Choosing `threshold` and `itermax`

- `threshold` is absolute (2-norm of the residual of the seed equation).
  The error of `G` is at most about `threshold * |l| / eta` for a Hermitian
  `H`. `tol * |b|` with `tol = 1e-10 ... 1e-12` is a reasonable default;
  say which value was used.
- `itermax`: the number of iterations grows like (band width) / `eta` and is
  bounded by the dimension in exact arithmetic. Use a generous limit (a few
  thousand, or `min(ndim, ...)` times a small factor) and treat reaching it
  as an error. It also sizes the restart storage (about
  `itermax * (2 + nl + nz)` numbers, complex for BiCG/COCG: the
  coefficients, the projected residuals and the `pi` of every shift), so do
  not set it to millions, least of all with many shifts.

## What is delivered

- **Files.** The new program or routine with the Komega loop is the one
  new source file of the integration. `komega_host_checks.h` /
  `komega_host_checks.F90` is a *test helper*: copy it next to the new file
  while validating; keep it only if the delivered code keeps a built-in
  check (below), otherwise remove it and say so.
- **Call site.** For a standalone program (a new `main`) there is no call
  site in the host: the only other change is the build file. For a routine
  inside the host, one call where the host has the vectors ready.
- **Parameters.** Take the model parameters from where the host takes them
  (its input file, its setup routine, its command line). If the host only
  has them hard-coded in its `main`, repeat them in one clearly marked
  place and tell the user; do not invent an input format.
- **Built-in check.** Keep the comparison with the dense reference in the
  delivered program only for small dimensions, and make that explicit:

  ```c
  if (ndim <= 2000) { /* dense check: memory ndim^2, time ndim^3 per shift */
    ... komega_host_direct(...) ...
  } else {
    printf("# dense check skipped (ndim = %ld)\n", ndim);
  }
  ```

  The probe of the adjoint (three products) is cheap at any size: keep it.
- **Output.** Write results only after the status is "converged" and the
  checks that were run have passed: on failure no output file (or a removed
  one), a message with the status code, and a non-zero exit status. Print
  17 significant digits (`%.16e`, `ES24.16`) when the file may be read back
  or compared; say what the columns are in a comment line or in the report
  if the format was not prescribed.

## Tables for the survey and the report

Survey (step 1), one line per item, with the file and line it was read
from:

| item | found |
|---|---|
| language / build | C99, `Makefile` (cc, `-O2 -Wall`) |
| parallelism | none (no MPI, no OpenMP) |
| product | `chain_multiply(c, v, out)`, `hamiltonian.c:6`; **adds** to `out`; applies `H` itself |
| vectors | `double _Complex[2^nsite]`, bit `i` = spin `i` |
| matrix | complex Hermitian (probe: Hermitian 5e-15, symmetric 7.7) |
| adjoint product | not needed (Hermitian) |
| existing checks | `main.c` prints two energies |

Report (step 6):

| item | value |
|---|---|
| files | new `green.c` (95 lines), `Makefile` +6 lines; host sources unchanged |
| Komega | `PREFIX`, interface 3.x, serial build, linked with `gfortran -fopenmp` |
| solver | `komega_bicg` through `komega_wrap.h` (complex Hermitian `H`, complex `z`) |
| run | 41 shifts, converged, 62 iterations, max residual 3e-13 |
| check | dense reference at all 41 shifts: max difference 2.9e-13 |
| not verified | sizes above dim 256; MPI; other compilers |
| constraints | one Komega solve at a time; `threshold` is absolute |
