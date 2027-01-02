# Troubleshooting

Start from the code, not from a guess. For the four shifted solvers
(3.0.0) `status[1]` / the return value of `komega_bicg_solve` is:

| code | meaning | first things to check |
|---|---|---|
| 0 | converged | still compare with a reference (validation.md) |
| 1 | `itermax` reached | see "No convergence" |
| 2 | alpha diverged | see "Breakdown" |
| 3 | `pi` of a shift became zero | see "Breakdown" |
| 4 | residual orthogonal to the shadow residual (COCG, BiCG) | see "Breakdown" |
| 5 | NaN or Inf appeared | see "NaN / Inf" |
| -1 (wrapper) | invalid argument; the library was not called | `ndim > INT_MAX`, `nl < 1`, missing callback, `itermax < 1`, `project == NULL` with a communicator, restart data of another size |
| -2 (wrapper) | allocation failed | memory; with MPI it is reported on all processes |

`status[2]` is the seed shift, **or**, when one shift caused the stop
(codes 3 and 5 found for a particular shift), that shift, 1-based. Report
it as "shift `z[status[2]-1]`" only together with the code. `x` must not
be used after a code other than 0 (after code 1 it holds unconverged
values).

For BiCG in 3.x, `komega_bicg_getdiag(&stage, &iter, &seed, values)`
(before `finalize`, so with the low-level loop) returns the scalars of the
last update; the list is in the comment of the installed `komega.h`. In
3.0.0: `stage` says how far the update went (15 = completed), `values[1]`
is `rho = <shadow r|r>` (zero: code 4), `values[5]` the denominator of
alpha and `values[7]` alpha (code 2), `values[12]` / `values[13]` the seed
shift and its `pi` (code 3), `values[11]` `<r|r>`. Print them all when
reporting a breakdown.

Other routines have their own codes (read `komega.h`): block BiCG
(2 singular block at a shift, 4 `W^dagger V` singular, 5 NaN/Inf, 6 linear
dependence, 7 not initialized / invalid / already active), KPM
(1 argument, 2 eigenvalue outside `[emin, emax]`, 3 NaN/Inf, 4 call
order), time evolution (1 `itermax` used: continue, 2 argument, 3 step too
large for `mmax`, 4 not Hermitian, 5 NaN/Inf, 6 LAPACK), Sakurai-Sugiura
(1 argument, 2 LAPACK/overflow, 3 NaN/Inf; `status[1]` = rank).

## NaN / Inf (code 5; or garbage with an older release)

1. The product returns NaN: uninitialized output elements (the routine
   *adds* to `out` and expects it zeroed), halo elements not exchanged,
   reading beyond the local dimension.
2. `r_l` is not set for all `nl` components.
3. The right-hand side is zero (then `rho = 0`: code 4) or contains NaN.
4. Overflow in a very long run with a small imaginary part: fixed in 3.0.0
   (converged shifts are frozen); with an older release update the library.
Releases before 3.0.0 do not detect NaN: the loop runs to `itermax`.
Add `isfinite` checks on `r_l` in the host loop there.

## Breakdown (codes 2, 3, 4)

- Wrong adjoint: run `komega_host_probe`; `adjoint_err` must be at rounding
  level. Using `H v` for `H^dagger v` with a non-Hermitian `H`, or
  `komega_cocg` with a Hermitian but not symmetric `H`, belongs here.
- The shadow vector `v4` is orthogonal to the right-hand side (code 4 at
  the first iteration): use `v4 = v2`.
- A shift coincides with an eigenvalue (real `z` in the spectrum): `z - H`
  is singular there. Add an imaginary part or move the shift.
- The right-hand side is an exact eigenvector: one iteration is enough, and
  3.0.0 handles it; an older BiCG can break down.
- A genuine breakdown of BiCG/COCG (rare): change the shadow vector for
  BiCG (e.g. a random vector), or perturb the shifts slightly, and say that
  this was done.

## No convergence (code 1)

- `itermax` too small: the number of iterations grows like
  (band width) / `eta`; print the residual history (the first element of
  `v12` after `update` is the residual norm of the seed; it is written
  only where `ndim > 0`, so not on an MPI process without elements).
- The threshold is absolute: a right-hand side of norm 1e6 with
  `threshold = 1e-12` asks for a relative 1e-18. Normalize the right-hand
  side and scale `G` back, or scale the threshold.
- The product is not linear or not the same operator from call to call
  (state left in the host, a different normalization, random phases).
- Same causes as under "Breakdown" (wrong adjoint is the usual one).
- With MPI: the inner products are local (no communicator, serial build).

## Wrong numbers with a converged status

- Sign convention: Komega solves `(z - H) x = b`. A host that defines
  `G = (H - z)^{-1}` or uses `omega - i eta` needs the sign or the
  conjugate changed.
- The host's routine applies `H - E0` or `-H`.
- Projection without the complex conjugate of `l`, or on a stale `v2`
  (computed after the update instead of before the products).
- `x` read with the wrong layout: `x[i + nl*k]` / `x(i,k)`.
- `nl` components of `r_l` but `x` dimensioned otherwise.

## Linear dependence (block solver, code 6)

At `init`: two right-hand sides are (numerically) parallel, or one is
zero. Remove the dependent ones in the host (QR / SVD of the block) and
reconstruct the missing columns of `G` by linearity; 3.0.0 has no
deflation. In `update`: the block lost rank during the iteration; solve
the right-hand sides in smaller groups or one by one with `komega_bicg`.
Versions after 3.0.0: start the solver with `komega_bbicg_init_defl`
instead, which handles both cases. Code 6 after `komega_bbicg_init_defl`
means something else: what was left out (of the right-hand sides with a
`deftol` above the threshold, or during the iterations) keeps the residual
above the threshold; `komega_bbicg_getresidual_col` names the columns and
shifts, and `x` is usable if these residuals are small enough.

## Version mismatch

Symptoms: `komega_wrap.h: No such file`, `undefined reference to
komega_bicg_getdiag` / `komega_kpm_init`, "module file created by a
different version", a status code 5 that never appears.

1. `sh scripts/komega_probe.sh PREFIX`: which interface is installed, and
   which compiler wrote the `.mod` files.
2. Is the header that is compiled against the one of the library that is
   linked (`-I` and `-L` of the same prefix; `ldd` on the executable)? A
   program bundling its own copy of Komega must not also link an installed
   one.
3. Before 3.0.0: use the low-level template; no wrapper, no NaN status,
   no KPM / SS / expm / block. Offer the upgrade, do not emulate the
   missing routines.

## Build and link errors

- `undefined reference to _gfortran_...` / `for_...`: the C program was
  linked with the C compiler. Link with the Fortran compiler.
- `undefined reference to zdotc_ / zaxpy_`: BLAS missing on the link line,
  after `-lkomega`. `zgesvd_`, `zgeev_`: LAPACK, needed only by
  `-lkomega_ss`, `-lkomega_expm`, `-lkomega_block`.
- `undefined reference to mpi_allreduce_`: the library is an MPI build;
  link with `mpif90`.
- `error while loading shared libraries: libkomega.so`: set the loader
  path or link with an rpath.
- `GOMP_...` undefined: add the OpenMP flag (`-fopenmp`) at link time.
- A second `*_init` before `*_finalize` aborts the program in the
  allocation ("already allocated"): one active solve at a time.
