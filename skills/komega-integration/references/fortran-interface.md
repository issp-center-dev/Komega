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
CALL komega_BICG_getresidual(res)
CALL komega_BICG_finalize()
```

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
- `status(3)`: as in `c-interface.md` (`status(1)` < 0: stop; `status(2)`
  code; `status(3)` seed or the shift that caused the stop, 1-based).
- `itermax = 0`: no limit and no restart data.
- `comm` is an `OPTIONAL` last argument of `*_init` and `*_restart`.
- The library must not be called from inside an OpenMP parallel region
  (its state is in module variables; `--enable-threadsafe` builds make it
  per thread and are experimental).

## Restart and recalculation

As described at the end of `c-interface.md`; the Fortran calls have the
same argument order (`komega_BICG_restart(ndim, nl, nz, x, z, itermax,
threshold, status, iter_old, v2, v12, v4, v14, alpha_save, beta_save,
z_seed, r_l_save [, comm])`). `v12` and `v14` are the previous residuals
from `komega_BICG_getvec`, not products.
