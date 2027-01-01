# MPI

## Division of labour

- The **host** distributes the vectors and does all the communication of
  the matrix-vector product. Komega never sends vector data.
- **Komega** only sums its inner products and norms over a communicator
  (`MPI_Allreduce`), and makes its stop decisions from these reduced
  numbers, so that every process gets the same `status`.
- The host calls `MPI_Init` / `MPI_Finalize`; the library calls neither.

## Requirements

1. The library was built with MPI (`configure --with-mpi=yes FC=mpif90`;
   gfortran 10 or later also needs
   `FCFLAGS="-O2 -fallow-argument-mismatch"` for that build).
   `scripts/komega_probe.sh` prints `built_with_mpi = yes` when the library
   refers to `MPI_Allreduce`. A serial build accepts the communicator
   argument and ignores it: every process then solves with its local part
   only, **without any error message**. The check in "Validation" below
   catches it.
2. The communicator is passed to `*_init` / `*_restart`:
   - Fortran: the optional last argument, `comm` (an `INTEGER` handle).
   - C: a pointer to the **Fortran** handle,
     `int fcomm = (int)MPI_Comm_c2f(comm); komega_bicg_init(..., &fcomm);`
   - `komega_wrap.h`: `komega_bicg_set_comm(&prob, comm)`; `<mpi.h>` must be
     included **before** `komega_wrap.h`.
   Omitting it (or `NULL`) in an MPI build also means "no reduction".
3. `ndim` is the **local** dimension, the vectors are the local parts
   without halo elements (inner products over halo copies would count
   elements twice). `ndim = 0` on a process is allowed.
4. `nl`, `nz`, `z`, `itermax`, `threshold` are the same on all processes.
5. The projection `r_l` must be the **globally reduced** value, identical
   on all processes (the caller's `MPI_Allreduce`); `x` is then identical
   on all processes too and can be printed by one of them.
6. All processes call every routine together, in the same order, on the
   communicator the vectors live on. If the host works on a
   sub-communicator (e.g. one per k-point or per replica), pass that one.

## Leaving the solver together

Any decision to stop that is taken from **local** data (a failed
allocation, a NaN test on the local part, a local dimension out of range)
must be agreed by all processes before any of them stops calling the
library; a process that leaves alone lets the others wait for ever in the
next reduction. Reduce the flag first (`MPI_Allreduce` with `MPI_MAX`),
as `templates/c/komega_green_mpi.c` does for its allocation. The `status`
returned by the library is already the same everywhere and may be used
directly.

## Build

Compile C sources with `mpicc`, link with `mpif90` (the MPI Fortran
wrapper of the compiler that built the library). The MPI library of the
host and of Komega must be the same one.

## Validation specific to MPI

- Run the same problem with 1 process and with at least two other process
  counts; `G` must agree to the solver's accuracy (the last digits and the
  iteration count may differ: the sums are taken in another order).
- Include a count that changes which process owns the projected element
  and the right-hand side, and, if the host allows it, one that leaves a
  process without elements.
- Run under `timeout`: a mismatch in the sequence of calls shows up as a
  hang, not as an error.
- If the results depend on the number of processes: the communicator was
  not given, the library is a serial build, halo elements are included in
  `ndim`, or the projection is not reduced.
