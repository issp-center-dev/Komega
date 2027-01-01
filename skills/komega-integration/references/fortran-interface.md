# Fortran interface

## Modules

One module per solver; `USE` only what is called:

```fortran
USE komega_bicg, ONLY : komega_BICG_init, komega_BICG_update, &
&                       komega_BICG_getresidual, komega_BICG_finalize
```

| module | routines (prefix) |
|---|---|
| `komega_cg_r` | `komega_CG_R_*` |
| `komega_cg_c` | `komega_CG_C_*` |
| `komega_cocg` | `komega_COCG_*` |
| `komega_bicg` | `komega_BICG_*` (3.x: also `komega_BICG_getdiag`) |
| `komega_bbicg`, `komega_kpm`, `komega_ss`, `komega_expm` | 3.x only |

Check `ls PREFIX/include/*.mod` (or `scripts/komega_probe.sh`): a module
that is not installed cannot be used.

### Where the argument lists come from

A `.mod` file cannot be read like a header. Use, in this order:

1. the installed `komega.h`: every Fortran routine has the C prototype of
   the same name in lower case (`komega_BICG_init` = `komega_bicg_init`)
   with the **same arguments in the same order**; a C pointer to a scalar is
   a plain scalar argument in Fortran, `double _Complex *` is `COMPLEX(8)`,
   and the trailing `int *comm` of `*_init` / `*_restart` is an `OPTIONAL`
   integer that is simply left out without MPI;
2. the loop of `templates/fortran/komega_green.F90`, or the installed
   `PREFIX/share/komega/example/fortran/green_chain.F90` (3.x);
3. the compiler: the modules give explicit interfaces, so a call with a
   wrong number or type of arguments does not compile. Compiling a call is
   the check that the routine exists in this installation
   (`Symbol ... is not a member of module` = not in this release).

`komega_probe.sh` prints the stamp of the installed module files, e.g.
`GFORTRAN module version '15'`. That number is the *format* of the file,
not the compiler release (several gfortran releases share one), so it is
compared, not looked up: run the probe with `FC=<host compiler>` and read
`modules_usable_by_host_compiler`. Module files of other compilers have no
readable stamp: the probe then prints `unknown` for both and does not
compare; the compile test of a one-line program with `USE komega_bicg`
decides.

**The `.mod` files belong to the compiler, and the version of it, that
built the library.** A host compiled with another Fortran compiler cannot
`USE` them ("module file was created by a different version", "cannot read
module"). Then either rebuild Komega with the host's compiler (the clean
solution) or call the routines through explicit `INTERFACE` blocks with
`BIND(C)` copied from the argument lists of the installed `komega.h`; the
run-time libraries of both compilers must then be linked, which is fragile:
tell the user.

## The loop (reverse communication)

`templates/fortran/komega_green.F90`:

```fortran
v2(:) = rhs(:)          ! right-hand side
v4(:) = v2(:)           ! shadow vector (BiCG only)
CALL komega_BICG_init(ndim, nl, nz, x, z, itermax, threshold)  ! , comm) with MPI
DO
   r_l(1:nl) = ...      ! <l_i|v2> of the current v2
   v12 = H v2
   v14 = H^dagger v4    ! BiCG only
   CALL komega_BICG_update(v12, v2, v14, v4, x, r_l, status)
   IF(status(1) < 0) EXIT
END DO
IF(status(2) == 0) CALL komega_BICG_getresidual(res)  ! after a converged stop only
CALL komega_BICG_finalize()                           ! on every path
```

(After a failure in the first iteration `*_getresidual` of 2.0.0 and 3.0.0
returns 0 or the value of an earlier calculation; later versions return
`HUGE(1d0)`. Hence the test of `status(2)`.)

Types (double precision only):

| | `x(nl,nz)` | `z(nz)` | `v2`, `v12`, `r_l` |
|---|---|---|---|
| `CG_R` | `REAL(8)` | `REAL(8)` | `REAL(8)` |
| `CG_C` | `COMPLEX(8)` | `REAL(8)` | `COMPLEX(8)` |
| `COCG` | `COMPLEX(8)` | `COMPLEX(8)` | `COMPLEX(8)` |
| `BICG` | `COMPLEX(8)` | `COMPLEX(8)` | `COMPLEX(8)`, plus `v4`, `v14` |

- The integer arguments are default `INTEGER` (C `int`): a host with
  64-bit default integers (`-fdefault-integer-8`, `-i8`) must convert them,
  and `ndim` must fit in 32 bits.
- The dummy arrays are explicit-shape (`v2(ndim)`): pass contiguous arrays.
  A non-contiguous section makes the compiler copy it in and out on every
  call.
- `status(3)`:
  - `status(1)`: iteration count, negative when the loop must stop;
  - `status(2)`: 0 converged (or going on), 1 `itermax` reached, 2 alpha
    diverged, 3 `pi_seed` became zero, 4 residual orthogonal to the shadow
    residual (COCG, BiCG), 5 NaN or Inf (3.0.0 and later; older releases do
    not test: check `r_l` in the host loop);
  - `status(3)`: the seed shift, 1-based; since 3.0.0 the shift that caused
    the stop when one particular shift did.
- `itermax = 0`: no limit and no restart data.
- `comm` is an `OPTIONAL` last argument of `*_init` and `*_restart`.
- The library must not be called from inside an OpenMP parallel region
  (its state is in module variables; `--enable-threadsafe` builds make it
  per thread and are experimental).

## Restart and recalculation

Needs `itermax > 0` in `*_init` (the library then stores the coefficients).
Save the data only after a stop with `status(2) = 0` (converged) or `1`
(`itermax` reached): after a breakdown or NaN/Inf (2 to 5) the last stored
iteration is not a valid one and must not be continued from (the wrapper
`komega_bicg_solve` keeps no restart data then either). `*_finalize` is
called in every case.

```fortran
! after the loop, before finalize; only IF(status(2) == 0 .OR. status(2) == 1)
iter_old = ABS(status(1))
ALLOCATE(alpha(iter_old), beta(iter_old), r_l_save(nl,iter_old), r_old(ndim), r_tilde_old(ndim))
CALL komega_BICG_getcoef(alpha, beta, z_seed, r_l_save)
CALL komega_BICG_getvec(r_old, r_tilde_old)
CALL komega_BICG_finalize()
! keep: iter_old, alpha, beta, z_seed, r_l_save, r_old, r_tilde_old, v2, v4
! (17 significant digits if they go through a text file)

! later: continue (same or other shifts z)
v12(:) = r_old(:)          ! here v12 / v14 are the PREVIOUS RESIDUALS,
v14(:) = r_tilde_old(:)    ! not products
CALL komega_BICG_restart(ndim, nl, nz, x, z, itermax, threshold, status, &
&                        iter_old, v2, v12, v4, v14, alpha, beta, z_seed, r_l_save)   ! [, comm]
IF(status(1) > 0) THEN
   ! not yet converged: go on with the usual loop (project, products, update)
END IF
! ... after the loop (or at once, for a recalculation):
IF(status(2) == 0) CALL komega_BICG_getresidual(res)
CALL komega_BICG_finalize()          ! also after a restart, on every path
```

`itermax` of `*_restart` is the limit of the **total** iteration count,
`iter_old` included: to go on for `m` more iterations pass
`iter_old + m`. (A positive value not above `iter_old` stops at once with
`status(2) = 1` when the saved data are not converged. In `komega_wrap.h`
it is different: `p->itermax` of `komega_bicg_solve` counts the additional
iterations.)

**Recalculation** (other shifts from the saved data, without any product):
call `*_restart` with `itermax = 0` and the new `z`, skip the loop, then
`*_getresidual` (only when `status(2) == 0`) and `*_finalize` (always). `x` is then the solution at the new
shifts **only if** `status(1) < 0` and `status(2) == 0`. With `itermax = 0`
there is no iteration limit, so saved iterations which are not enough for
the new shifts are reported as `status(1) > 0` with `status(2) = 0`
("continue"), **not** as `status(2) = 1`: testing `status(2)` alone accepts
unconverged values. Either treat `status(1) > 0` as a failure of the
recalculation, or go on with the usual loop (nothing is stored for a later
restart then). `komega_bicg_recalc` of `komega_wrap.h` does this check
itself and returns `KOMEGA_ITERMAX`.

`komega_CG_*` and `komega_COCG_*` have the
same calls without `v4`, `v14`, `r_tilde_old`; `alpha`, `beta`, `z_seed` are
`REAL(8)` for the CG solvers. Compare with the prototypes in `komega.h`.

## Checks of the host side

`templates/fortran/komega_host_checks.F90` is the Fortran counterpart of
the C header: `komega_host_probe` (adjoint / Hermitian / symmetric test of
the product) and `komega_host_direct` (dense reference solution, no LAPACK).
The product is passed as a procedure `(v, out, ldagger)`; a host routine
with other arguments, or one that adds to its output, is wrapped in a few
lines (see the head of that file).
