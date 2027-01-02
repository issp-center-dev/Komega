# Choosing the method

All statements here describe Komega **3.0.0** as implemented. With another
release, read the installed `komega.h` first: a method that is not declared
there is not available (releases before 3.0.0 have only the four shifted
solvers).

## What is the quantity?

| Wanted | Method | Library to link | Needs |
|---|---|---|---|
| `G_ij(z) = <l_i|(z - H)^{-1}|b>` at many `z` (dynamical structure factor, optical conductivity, local DOS: `-Im G / pi`) | shifted CG / COCG / BiCG | `-lkomega` | BLAS |
| the same for several right-hand sides `b` in one Krylov process | shifted block BiCG (`komega_bbicg_*`) | `-lkomega_block -lkomega` | LAPACK, BLAS |
| density of states or `G(z)` over the whole spectrum with a fixed number of products, moderate resolution | kernel polynomial method (`komega_kpm_*`) | `-lkomega` | BLAS |
| eigenvalues inside a circle of the complex plane and their weights (poles and residues) | Sakurai-Sugiura (`komega_ss_*`), fed by a shifted solver | `-lkomega_ss -lkomega` | LAPACK, BLAS |
| `exp(c H) v` (real or imaginary time) with an error estimate | Krylov time evolution (`komega_expm_*`) | `-lkomega_expm -lkomega` | LAPACK, BLAS |

Do not add LAPACK to the link line *for Komega* when only `-lkomega` is
used: it needs BLAS only. A validation program is free to use LAPACK for
its own reference solution (then LAPACK is a dependency of that check, not
of the integration; the dense solve of `komega_host_checks` needs none).

## Shifted solvers: which of the four

The equation is `(z_k - H) x_k = b`, all `k` at once. Decide from the
**matrix** and from the **shifts**:

| Solver | `H` must be | `z` | vectors | products per iteration | adjoint needed |
|---|---|---|---|---|---|
| `komega_cg_r` | real symmetric | real | `double` | 1 | no |
| `komega_cg_c` | complex Hermitian | real | complex | 1 | no |
| `komega_cocg` | complex **symmetric**, `H^T = H` (a real symmetric `H` qualifies) | complex | complex | 1 | no |
| `komega_bicg` | any complex matrix | complex | complex | 2 (`H v2`, `H^dagger v4`) | yes |

Consequences that are easy to get wrong:

- A **complex Hermitian** `H` with complex `z` (the usual case of a spin or
  electron model with complex hoppings, at `omega + i eta`) is *not*
  symmetric: use `komega_bicg`, with the same product for `H` and
  `H^dagger`. `komega_cocg` would use the unconjugated inner product and
  give wrong results without an error.
- A **real symmetric** `H` with complex `z`: `komega_cocg` (one product per
  iteration, complex vectors). `komega_bicg` also works at twice the cost.
- The CG solvers take **real** shifts. `z - H` should not be singular or
  nearly so for the shifts used (real `z` inside the spectrum of a Hermitian
  `H` is exactly that case); expect breakdown codes or no convergence
  there. For spectra inside the band use a complex `z = omega + i eta`.
- The right-hand side of `komega_cocg` and `komega_bicg` may be any complex
  vector; `komega_bicg` also needs a shadow vector `v4` (a copy of the
  right-hand side is the usual choice).

### Test the operator instead of trusting a comment

`templates/c/komega_host_checks.h` has `komega_host_probe()`: with two
random vectors `u`, `v` it returns

- `adjoint_err = |<u|H v> - <H^dagger u|v>|`: must be at rounding level,
  otherwise the "adjoint" routine is not the adjoint;
- `hermitian_err = |<u|H v> - <H u|v>|`: rounding level means Hermitian;
- `symmetric_err = |u^T H v - v^T H u|` (no conjugation): rounding level
  means complex symmetric.

In Fortran the same three numbers are `DOT_PRODUCT(u, Hv)` against
`DOT_PRODUCT(Hdu, v)`, `DOT_PRODUCT(Hu, v)`, and `SUM(u*Hv)` against
`SUM(v*Hu)`. With MPI, sum the local values over the communicator.

### `H` is not Hermitian and the host has no `H^dagger v`

`komega_bicg` cannot be used as it is. Passing `H v` for both products is
wrong: in the test of this skill (`tests/nonhermitian_check.c`) the solver
then does not converge and the values it leaves are off by 5e-2. Options,
to put to the user:

1. `H` is complex symmetric (`symmetric_err` at rounding level): use
   `komega_cocg`, no adjoint needed.
2. `H = H_0 + (non-Hermitian part)` with a simple second term (absorbing
   potential, complex on-site energies, a self-energy): write the adjoint
   as `H_0 v` plus the conjugate-transposed second term. This is what
   `example/c/green_chain.c` of Komega does.
3. The host's routine works for any coefficients: call it with the
   parameters of `H^dagger`, i.e. **all** of
   - every off-diagonal term with its two indices swapped and its amplitude
     conjugated (the amplitude of `i -> j` becomes the conjugate of the one
     of `j -> i`), and
   - every diagonal (on-site) term conjugated as well: an absorbing
     `-i gamma` becomes `+i gamma`, a complex on-site energy its conjugate.

   Example: a chain with hopping amplitudes `t_right` (from site `i` to
   `i+1`), `t_left` (from `i+1` to `i`) and a sink `-i gamma` on the last
   site has the adjoint "`t_right` and `t_left` exchanged (and conjugated
   if complex), `gamma -> -gamma`". Forgetting the diagonal part gives an
   `adjoint_err` that is small but not at rounding level.

   Which element is which: do not rely on the names. Apply the product to
   the unit vector `e_j`; the result is column `j`, so `out[i] = H[i][j]`.
   An amplitude described as "hopping from `j` to `i`" sits in `H[i][j]`,
   and `(H^dagger)[i][j] = conj(H[j][i])`.
4. Otherwise the adjoint has to be implemented in the host code; Komega
   3.0.0 has no solver for a general matrix without it. Report this as a
   blocker; do not approximate.

After any of 2-4, `adjoint_err` must be at rounding level.

## Block BiCG (`komega_bbicg_*`, 3.x)

- For `nrhs` right-hand sides and `nl` projections:
  `x[a + nl*(b + nrhs*k)]`. One block product `H V` (and `H^dagger W`) per
  iteration, i.e. `nrhs` products each; the gain is in the number of
  iterations and in the full matrix `G_ab(z)`.
- With `komega_bbicg_init` the right-hand sides must be **linearly
  independent**: dependent columns give status 6 at `init`; a block that
  becomes dependent during the iteration gives status 6 in `update`.
  Versions after 3.0.0 have `komega_bbicg_init_defl`, which accepts
  dependent or zero columns and goes on when a block loses rank (only the
  first `info[0]` columns of `komega_bbicg_getdefl` are then in use).
- The threshold is **relative** to the norm of the right-hand sides.
- No restart or recalculation routines.
- Its `status` differs from that of the four solvers: `status[2]` is the
  shift with the largest residual (codes 0, 1, 6) or the shift that failed
  (codes 2, 5), counted from 1, or 0. Read the comment in `komega.h`.
- It shares the "one active solve" rule with the four shifted solvers.

## Kernel polynomial method (`komega_kpm_*`, 3.x)

- `H` Hermitian. All eigenvalues must lie in `[emin, emax]` given by the
  caller; the library only notices a divergence (status 2). Get the bounds
  from the host (Gershgorin, Lanczos, known band width) with a margin.
- `nmom` products fix the resolution, about `(emax - emin) / nmom` with
  the Jackson kernel. No convergence test: check the dependence on `nmom`.
- `idouble = 1` (moments of `<r|...|r>`, `nl = 1`, `nmom` even) halves
  the number of products.
- Has its own state: usable while a shifted solver is active, but only one
  set of moments at a time.

## Sakurai-Sugiura (`komega_ss_*`, 3.x)

- A post-processing: first solve at the quadrature points returned by
  `komega_ss_points` with `komega_bicg` / `komega_cocg` (one solve per
  right-hand side, `nl` of them, giving the `nl x nl` matrix `g`) or with
  `komega_bbicg`, then call `komega_ss_eig`.
- `2*nmom <= nq`, and `nl*nmom` must exceed the number of eigenvalues in
  and near the circle. `status[1]` = numerical rank; rank `= nl*nmom`
  means "increase nmom or nl".
- The accuracy can drop quickly with the number of eigenvalues per channel
  inside the circle while `status[0]` is 0. Use small circles, and compare
  with a second circle; treat an unconfirmed eigenvalue as unverified.
- With `nl > 1` a degenerate eigenvalue comes back several times; only the
  sum of the weights of the copies is meaningful. `komega_ss_diagnose`
  (added after 3.0.0: check `komega.h` or `komega_probe.sh`) sums them and
  gives the rank of the sum: a lower bound of the degeneracy, and the same
  for different eigenvalues closer than its distance argument.
- No MPI inside (it works on the small projected arrays); it needs LAPACK.

## Krylov time evolution (`komega_expm_*`, 3.x)

- `H` Hermitian (status 4 if the Krylov matrix shows otherwise).
  `coef = -i dt` (real time) or `-tau` (imaginary time).
- State is in arrays of the caller: several evolutions can be interleaved,
  also with a shifted solver.
- `status[1] = 1` is not an error: `est[0]` of the interval was done within
  `itermax` products; continue with `(1 - est[0]) * coef`.
- `komega_expm_wrap.h` has the callback form `komega_expm_apply()`.

## When Komega is not the tool

- One shift only, or a preconditioner is essential: an ordinary Krylov
  solver is more appropriate (shifted methods cannot be preconditioned in
  general).
- The lowest eigenpairs: Lanczos / LOBPCG of the host.
- Dense or small problems: LAPACK directly.
Say so rather than forcing the integration.
