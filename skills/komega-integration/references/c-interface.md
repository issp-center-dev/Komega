# C and C++ interface

Read the installed `komega.h`: its comments are the specification of the
release that is actually linked. What follows is the layout of 3.0.0.

## Conventions of `komega.h`

- Fortran routines with `BIND(C)`: **every scalar is passed by address**
  (`int *ndim`, `double *threshold`), arrays as pointers, no return value.
- Complex numbers are C99 `double _Complex`. In C++ use the compiler
  extension (GCC, Clang) and pass `std::complex<double>` arrays with
  `reinterpret_cast<double _Complex *>` (same layout).
- Array layout is column-major: `x[i + nl*k]` is component `i` at shift
  `k`; `r_l_save[i + nl*(it-1)]`.
- Indices *returned* by the library are 1-based (`status[2]`, the seed).
- `comm`: pointer to the **Fortran** communicator handle,
  `int f = (int)MPI_Comm_c2f(comm); komega_bicg_init(..., &f);`, or `NULL` (no reduction
  over processes).
- Link with the Fortran compiler that built the library
  (`gfortran -fopenmp obj.o -lkomega -lblas -lm`; `-fopenmp` is required
  only when `komega_probe.sh` reports `uses_openmp = yes` and is harmless
  otherwise; BLAS is not recorded in the library and must be named; the
  probe prints a suggested line), or add its run-time
  libraries by hand. See `templates/build/`.

## Where the specification is

- Wrapper path: the comments of the installed **`komega_wrap.h`** are
  enough, about 60 lines in three places: the `enum komega_code`, the
  comment "Problem description" above `komega_bicg_problem`, and the
  comment block above `komega_bicg_solve` (and `komega_bicg_recalc`).
  `komega.h` is then only needed for the meaning of the codes.
- Low-level path: in `komega.h` the comment block at the top (status,
  `itermax`, restart) and the prototypes of the one solver that is used;
  the blocks on KPM, SS, expm and the block solver can be skipped.

## Two ways to call the shifted BiCG solver

### `komega_wrap.h` (3.x): callbacks

`templates/c/komega_green.c`. Fill a `komega_bicg_problem` (initialize with
`= {0}`):

| member | meaning |
|---|---|
| `long ndim` | (local) dimension; must fit in `int` |
| `int nl`, `int nz`, `const double _Complex *z` | projections, shifts |
| `int itermax` | iterations allowed in this call (>= 1) |
| `double threshold` | on the 2-norm of the residual |
| `matvec`, `matvec_dagger` | `void f(const double _Complex *v, double _Complex *out, void *ctx)`; `out` is **overwritten** with the unshifted product (a host routine that accumulates, `out += H v`, needs `memset(out, 0, ...)` before it in the callback) |
| `project` | `void f(const double _Complex *v, double _Complex *r_l, void *ctx)`; `NULL` = first `nl` components (not allowed with a communicator) |
| `ctx` | passed to the callbacks |
| `has_comm`, `comm` | set by `komega_bicg_set_comm(&p, MPI_Comm)` |

`int code = komega_bicg_solve(&p, rhs, x, &state_or_NULL, residual_or_NULL, &iter_or_NULL);`

- Returns `enum komega_code`: 0 converged, 1 itermax, 2-4 breakdown,
  5 NaN/Inf, -1 invalid argument, -2 no memory;
  `komega_status_message(code)` gives the text.
- It calls `init`, loops, and calls `finalize` itself, on every path.
- With a `komega_bicg_state` (`= {0}`): on return with code 0 or 1 it holds
  the restart data; calling again with it continues the run (`itermax` =
  additional iterations); `komega_bicg_recalc(&p, &state, x, residual)`
  gives the solution at other shifts without any product. Free it with
  `komega_bicg_state_free`.
- **Limits of the wrapper** (use the low-level loop when they matter): it
  exists for BiCG only; it returns the code but not `status[2]` (which
  shift) and, because it finalizes, `komega_bicg_getdiag` can no longer be
  called afterwards; the callbacks must not call any `komega_*` routine.

### Low-level loop (all releases, all four solvers)

`templates/c/komega_green_lowlevel.c`:

```c
komega_bicg_init(&ndim, &nl, &nz, x, z, &itermax, &threshold, NULL);
/* v2 = rhs; v4 = shadow vector (copy of rhs) */
for (;;) {
  /* r_l[i] = <l_i|v2> of the current v2 */
  /* v12 = H v2; v14 = H^dagger v4 */
  komega_bicg_update(v12, v2, v14, v4, x, r_l, status);
  if (status[0] < 0) break;
}
if (status[1] == 0)
  komega_bicg_getresidual(res); /* optional; before finalize, and after a
                                   converged stop only (after a failure in
                                   the first iteration 2.0.0 and 3.0.0
                                   return 0 or a stale value, later
                                   versions DBL_MAX) */
komega_bicg_finalize();         /* on every path */
```

The other solvers have the same loop with fewer vectors:

| | `init` (x, z types) | `update` |
|---|---|---|
| `komega_cocg` | `double _Complex *x, *z` | `(v12, v2, x, r_l, status)`, all complex |
| `komega_cg_c` | `double _Complex *x`, `double *z` | `(v12, v2, x, r_l, status)`, complex vectors |
| `komega_cg_r` | `double *x`, `double *z` | `(v12, v2, x, r_l, status)`, all `double` |

Check the prototypes in the header before writing the call; in particular
`komega_cg_c_getcoef` returns real `alpha`, `beta`, `z_seed` and a complex
`r_l_save`.

In the low-level loop `v12` / `v14` must likewise be overwritten with the
products at every iteration (the library uses them as work space
afterwards), and the library has no callbacks: the host's data need no
`ctx`, but giving the product the callback signature, as the template does,
lets `komega_host_checks.h` test it.

The header of 2.0.0 has no `extern "C"` guard and writes the type as
`double complex`, which a C++ compiler does not accept even inside
`extern "C" { }` (checked with g++). A C++ host on 2.0.0 therefore keeps
the Komega calls in a `.c` file compiled with the C compiler, or declares
the few routines it calls itself (`extern "C"`, `double _Complex`, argument
lists copied from that header). The headers of 2.0.0 **and** 3.0.0 declare
`komega_*_finalize()` without `(void)` (reported by `-Wstrict-prototypes`;
harmless). The 2.0.0 header is a different file from the 3.x
header: compile against the one that belongs to the linked library.

`itermax`: the maximum number of iterations, and the size of the storage
for restart data. `itermax = 0` means no limit **and** no restart data
(`getcoef` / `getvec` must not be called then).

## `status[3]` of the four shifted solvers (3.0.0)

- `status[0]`: iteration count; negative = stop (converged or failed).
- `status[1]`: 0 converged / continuing, 1 itermax reached, 2 alpha
  diverged, 3 `pi_seed` became zero, 4 residual orthogonal to the shadow
  residual (COCG, BiCG), 5 NaN or Inf appeared.
- `status[2]`: index of the seed shift (1-based). When the stop was caused
  by one particular shift (a breakdown or NaN/Inf found for that shift) it
  is the index of *that* shift instead. So after a failure do not read it
  as "the seed" without looking at `status[1]`; for BiCG the seed is in
  `komega_bicg_getdiag` (`seed`), which only BiCG has.
- Releases before 3.0.0: codes 0-4 only (no NaN/Inf detection: add your own
  check of `r_l` / the residual), and `status[2]` is the seed. A code bundled
  inside another program (e.g. HPhi's copy) may differ again: read its
  source.
- `komega_bbicg_*`, `komega_kpm_*`, `komega_expm_*`, `komega_ss_eig` and
  `komega_ss_diagnose` each define their own `status`; none of the meanings above carries over.

## Restart with the low-level routines

After the loop (requires `itermax > 0`), and only when `status[1]` is 0 or
1 (after a breakdown or NaN/Inf the stored data are not to be continued
from; `finalize` is still called): `iter_old = abs(status[0])`;
`komega_bicg_getcoef(alpha, beta, &z_seed, r_l_save)` with arrays of
`iter_old` (and `nl*iter_old`) elements; `komega_bicg_getvec(r_old,
r_tilde_old)`; keep also the current `v2` and `v4`. To continue:
`komega_bicg_restart(..., status, &iter_old, v2, v12 = r_old, v4,
v14 = r_tilde_old, alpha, beta, &z_seed, r_l_save, comm)` instead of
`init`; note that here `v12`/`v14` are the **previous residuals**, not
products. If `status[0] > 0` after it, go on with the loop; call
`komega_bicg_finalize()` at the end as after `init`. `itermax` of
`restart` limits the **total** iteration count (`iter_old` included; pass
`iter_old + m` for `m` more iterations), unlike `p->itermax` of
`komega_bicg_solve`, which counts the additional ones.

Recalculation: with `itermax = 0` in `restart` and new shifts `z`, `x` is
the solution at those shifts from the saved data **only if**
`status[0] < 0` and `status[1] == 0` after the call. Saved iterations that
are not enough for the new shifts give `status[0] > 0` with
`status[1] == 0` (there is no iteration limit with `itermax = 0`), not
`status[1] == 1`: do not test `status[1]` alone. `komega_bicg_recalc`
makes this check and returns `KOMEGA_ITERMAX`. Details in
references/fortran-interface.md, "Restart and recalculation".

## Other methods

Use the installed example of the method as the starting point and the
comment block of `komega.h` as the specification:

| method | example in `PREFIX/share/komega/example/c/` |
|---|---|
| Sakurai-Sugiura | `eigen_ss.c`; `residue_rank.c` (`komega_ss_diagnose`: summed residues and their rank) |
| KPM | `dos_kpm.c` |
| time evolution | `evolve_chain.c` (`komega_expm_wrap.h`) |
| block BiCG (+ SS) | `eigen_block.c`; `spin_block.c` (`komega_bbicg_init_defl`: dependent right-hand sides) |
