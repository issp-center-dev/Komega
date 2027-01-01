# Validation

The integration is not finished until the new code reproduces numbers that
were obtained **without** Komega. "The solver reported convergence" only
says that the recurrences reached the threshold.

## 1. Small instance against a direct solution (always)

Take the host's own model at a size where `(z - H)` can be solved
directly (dimension up to a few thousand), with the host's own product.

- `komega_host_direct()` in `templates/c/komega_host_checks.h` (Fortran:
  `komega_host_direct` of `templates/fortran/komega_host_checks.F90`) builds
  the dense matrix column by column **from the product itself** and solves
  by Gaussian elimination, without LAPACK. It tests the Komega loop, the projection, the
  shifts and the sign conventions, but it inherits an error in the
  product.
- A reference that does not use the product at all is stronger: a closed
  form (the chain in the templates), LAPACK (`zgesv`) on a matrix assembled
  by independent code (LAPACK is then needed by the check only, not by
  `-lkomega`), an exact diagonalization the host already has, or
  published numbers.

Compare `G` at **every** shift, real and imaginary part, and print the
largest difference. Expected: about `threshold / eta` or better; the
templates require `1e-8` with `threshold = 1e-12`. Treat NaN as a failure
(`if (!(err <= tol))`, not `if (err > tol)`).

Vary what could hide an error: a projection vector different from the
right-hand side (off-diagonal `G_ij`), a complex right-hand side, a size
that is not a power of two, a non-zero real part of every shift.

## 2. What the library reports

- `status[1] == 0` (or `KOMEGA_CONVERGED`) on **every** process.
- `*_getresidual`: one number per shift (2-norm of the residual from the
  recurrences). Print the maximum. A shift that converged early keeps the
  value at which it was frozen. Read it after a converged stop only: after a
  failure in the first iteration it is 0 or stale in 2.0.0 / 3.0.0, and
  `DBL_MAX` / `HUGE(1d0)` in later versions.
- Number of iterations: for a Hermitian `H` of dimension `n` it cannot
  exceed about `n` in exact arithmetic; many more for a tiny problem is a
  sign of a wrong product or projection.

## 3. Sum rules and limits (cheap, physical)

For a Hermitian `H` and `G(z) = <b|(z - H)^{-1}|b>`:

- `-Im G(omega + i eta) / pi >= 0` at every `omega`.
- `integral d omega [-Im G / pi] = <b|b>` (use a frequency window wider
  than the spectrum by several `eta`; the Lorentzian tails converge
  slowly).
- For `|z|` large: `z G(z) -> <b|b>`, and `z (z G(z) - <b|b>) -> <b|H|b>`.

These catch a wrong normalization or sign that a self-consistent
comparison might not.

The frequency grid the user asked for is usually too narrow or too coarse
for the integral (it needs a spacing well below `eta` and a window beyond
the band edges by many `eta`). Do not judge the sum rule on that grid:

- evaluate `G` on a separate wide, fine grid for the check only. With
  restart data this costs no products (`komega_bicg_recalc`, or `*_restart`
  with `itermax = 0`), or simply add the extra shifts to the same solve;
- or use the large-`|z|` form, which needs one shift: at `z = i R` with `R`
  much larger than the band width, `z G(z)` equals `<b|b>` up to
  `O(|H| / R)`.

## 4. MPI

See the last section of `mpi-integration.md`: identical `G` for several
process counts, under `timeout`.

## 5. Restart and recalculation

If the integration saves restart data:

- interrupted (small `itermax`) + continued = uninterrupted, to the solver
  accuracy, with the same total number of iterations;
- recalculation at the original shifts reproduces `x`; at new shifts it
  agrees with a fresh solve, or reports "not converged" when the saved
  iterations are not enough (never silently);
- the data are written with 17 significant digits if they pass through a
  text file.

## 6. Production size

State explicitly what was *not* checked at the production size: there the
only evidence is the residual and the comparison of two thresholds or two
`eta`. Do not extrapolate the small-size agreement into a claim about the
large run.

## What to hand over

The commands that were run, the largest difference at each check, the
iteration counts, and the list of checks that were not run and why.
