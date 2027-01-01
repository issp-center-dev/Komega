# Material of the design notes

Programs and scripts which belong to the design notes of the manual
(`doc/en/development/solver_state.rst`, `doc/ja/development/solver_state.rst`). They are not part of the library
and are not run by `make check`.

| File | Used by |
|---|---|
| `state_exp.c` | "State of the solvers": what happens in Komega 3.0.0 when several calculations are active (one case per process; several cases end with a run-time error of the library on purpose) |
| `handle_roundtrip.F90`, `handle_roundtrip.c` | "State of the solvers": an opaque C handle made of a Fortran derived type with allocatable components |
| `run_experiments.sh` | builds and runs the above against an installed (serial) library; runs `handle_roundtrip` under valgrind as well when valgrind is installed |

```sh
sh doc/design/run_experiments.sh PREFIX "-llapack -lblas"
```

`PREFIX` is the installation prefix of Komega (absolute, or relative to the
directory of the call); the second argument is the
BLAS / LAPACK link line of the system. `CC` and `FC` select the compilers.
