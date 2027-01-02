# Python interface and test tools of Kω

`komega.py` calls the libraries through `ctypes`. Two parts:

* **The Python interface of the library** (experimental): `komega.green`, the
  Green's function at many frequencies from a NumPy array or a function
  `v -> H v`, and `komega.BiCGObject`. They work on the solver objects of
  `libkomega`, so several calculations can be in progress at once. Described
  below and in the manual ("Python interface" in the library reference,
  "Green's functions from Python" in the tutorials).
* **Test tools**: the other functions of `komega.py` (`solve`, `recalc`,
  `ss_*`, `kpm_*`, `expm`, `solve_block`) are thin wrappers used to try the
  library and the sample program on small problems and to compare the results
  with dense direct solves. They are not a supported interface.

`shiftk.py` is the Python front end of the sample program (a command for the
input files of `ShiftK.out`, over `libshiftk`); it uses `komega.py` to load
the libraries. `make install` puts `komega.py`, `shiftk.py`,
`pyproject.toml` and the example `spin_block.py` into
`PREFIX/share/komega/python`.

Requirements: Python 3.8 or newer and NumPy 1.17 or newer (tested with
Python 3.12 / 3.13 and NumPy 1.26 / 2.x); Linux or macOS. `komega.green` needs
a `libkomega` newer than release 3.0.0 (the one with `komega_bicg_solver_*`).

| File | Purpose |
|---|---|
| `komega.py` | `ctypes` wrapper of `libkomega`, calling the same C interface (`komega.h`) that C programs such as HΦ use |
| `pyproject.toml` | makes `komega.py` installable with pip (one pure Python module; not published on PyPI) |
| `test_komega.py` | `unittest` tests of the four solvers against `numpy.linalg.solve` |
| `test_green.py` | `unittest` tests of `komega.green` / `komega.BiCGObject`: results, argument checks, exceptions in the products, non-finite values, non-convergence, missing or old library, release of the objects |
| `test_install.sh` | installs the module with pip in a new virtual environment and runs the self test, `example/python/green_chain.py` and `test_green.py` there |
| `shiftk_tool.py` | writes small inputs for `ShiftK.out` and checks its `dynamicalG.dat` |
| `shiftk.py` | Python front end of the sample program: command and module over `libshiftk` (`app/src/shiftk.h`); installed with `komega.py` in `PREFIX/share/komega/python` |
| `test_shiftk.py` | `unittest` tests of `libshiftk` and `shiftk.py` against `ShiftK.out`, dense solves and `komega.py` |
| `spin_block.py` | example of `komega.solve_block(..., deflation=True)`: 8 dependent right-hand sides of a spin chain, checked against dense solves; installed in `PREFIX/share/komega/python`, run by `make check` |

`make check` runs `test_komega.py`, `test_green.py`, `spin_block.py`, `shiftk_tool.py check` on the
`app/sample/chain_*` and `app/sample/from_file` samples, `test_shiftk.py` and the examples
`example/python/green_chain.py` (compared with the output of `example/c/green_chain.c`) and
`example/python/residue_rank.py` when Python 3 with NumPy is available (otherwise
the step is skipped; set `KOMEGA_REQUIRE_PYTHON=1` to make a skip an error).
With `KOMEGA_TEST_VENV=1` it also runs `test_install.sh` (which downloads NumPy and setuptools).

## Green's functions: `komega.green` (experimental)

```python
import numpy as np
import komega

n = 100
H = np.diag(-np.ones(n - 1), 1) + np.diag(-np.ones(n - 1), -1) + 0j
H[-1, -1] = -0.5j                           # not Hermitian
rhs = np.zeros(n); rhs[n // 2] = 1.0
z = np.linspace(-2.5, 2.5, 11) + 0.1j

res = komega.green(H, rhs, z, left=rhs)     # res.x[a, k] = <l_a|(z_k - H)^-1|rhs>
print(res.x[0], res.iterations, res.residual.max())
```

* `H`: a matrix (anything with `H @ v`) or a function `v -> H v`; for a
  function give `Hdag=` (a matrix or a function for `H^dagger v`) or
  `hermitian=True`.
* `left`: array `(ndim, nl)` whose columns are the vectors `l_a` (or one
  vector); without it the first `nl` components of the solutions (default: all).
* Result: `res.x` is a new `complex128` array of shape `(nl, nz)` -- first
  index projection, second index shift -- in Fortran order; `res.residual[k]`
  is the 2-norm of the residual vector of shift `k`. The arguments are copied
  and not changed; a matrix `H` is used through `H @ v` without a copy.
* A calculation which stops without convergence (`itermax`, default 1000,
  reached; breakdown of the method; NaN or Inf) raises
  `komega.NotConverged` (its `result` holds the unconverged result);
  `strict=False` returns that result instead. Shapes that do not fit and NaN or
  Inf in the input raise `ValueError`; an exception of `H` is passed on. A NaN
  or Inf returned by a product stops the calculation with code 5 and the result
  of the iterations before. In all cases the object of the library is released
  and the next call works.
* `komega.green` can be called while another calculation is in progress (also
  inside `H`), and from several threads. `komega.BiCGObject` does the same
  iteration step by step (`step`, `x`, `residual()`, `close()`).
* Serial only: no MPI communicator is passed; a library built with MPI works
  in a process in which MPI is not initialized.

`example/python/green_chain.py` is the complete example.

### Installing the module

Nothing has to be installed to use it from the source tree (`python/`) or from
`PREFIX/share/komega/python` (`export PYTHONPATH=PREFIX/share/komega/python`):
the libraries of `src/.libs` or `PREFIX/lib` are found from there.
For a virtual environment:

```sh
python3 -m venv venv
cp -r PREFIX/share/komega/python komega_py       # or python/ of the source tree; pip builds inside it
venv/bin/python -m pip install numpy ./komega_py
export PKG_CONFIG_PATH=PREFIX/lib/pkgconfig${PKG_CONFIG_PATH:+:${PKG_CONFIG_PATH}}
                                                 # or KOMEGA_LIB=PREFIX/lib/libkomega.so (.dylib on macOS)
venv/bin/python -m komega                        # which library is found + a small test
```

pip installs the single file `komega.py`; there is no compiled extension, and the
libraries are still those built by `configure` / `make`. pip writes its build
files into the directory it is given, hence the copy. It downloads setuptools
(and NumPy if missing); offline, use `PYTHONPATH` as above, or
`pip install --no-build-isolation --no-deps ./komega_py` in an environment
which has NumPy and setuptools.

`python/test_install.sh` does all of this in a temporary directory and runs the
self test, the example and `test_green.py` there (with
`KOMEGA_C_OUTPUT=file` the example is also compared with the output of
`example/c/green_chain` saved in that file). The installed module is not
next to the libraries, so tell it where they are:

```sh
KOMEGA_LIB=$PWD/src/.libs/libkomega.so sh python/test_install.sh          # built source tree
PKG_CONFIG_PATH=PREFIX/lib/pkgconfig sh python/test_install.sh PREFIX/share/komega/python   # installation (absolute PREFIX)
```

## Trying the library

Build the library as a shared library first (`./configure; make`).

```python
import numpy as np
import komega                      # run in this directory, or add it to PYTHONPATH

n = 8
H = np.diag(np.arange(1.0, n + 1)) + 0.1 * (np.eye(n, k=1) + np.eye(n, k=-1))
b = np.ones(n)
z = np.array([0.5 + 0.1j, 2.5 + 0.1j])

res = komega.solve("cocg", H, b, z)          # x[:, k] = (z_k - H)^-1 b
print(res.converged, res.iterations, res.x[:, 0])
```

`solve(method, H, b, z, ...)` runs the reverse-communication loop:

| `method` | `H` | `z` |
|---|---|---|
| `"cg_r"` | real symmetric | real |
| `"cg_c"` | complex Hermitian | real |
| `"cocg"` | real or complex symmetric | complex |
| `"bicg"` | general complex | complex |

* `nl=k` keeps only the first `k` components of each solution; `left=L` returns
  `L^† x_k` instead (with `L = b` this is the Green's function of `ShiftK.out`).
* `threshold=`: as in the library. `itermax=`: the maximum number of
  iterations of this call; it must be positive (the library's `itermax = 0`,
  no limit and no restart data, is available through the low-level
  `Solver.init` / `Solver.restart` only). With `restart=` it counts the *additional*
  iterations, whereas the library routine `*_restart` (and `Solver.restart`)
  takes the total including the saved ones.
* `res.restart` holds what `*_getcoef` / `*_getvec` return. Pass it back as
  `solve(..., restart=res.restart)` to continue an unconverged run, or to
  `komega.recalc(method, res.restart, z_new, nl)` to get the solution at other
  shifts without any further `H` products. Recalculation may be unconverged
  if the saved history is insufficient; inspect `res.converged` and
  `res.residual` (absolute residual estimates).
* `komega.Solver(method)` exposes the raw `init` / `restart` / `update` /
  `getcoef` / `getvec` / `getresidual` / `finalize` calls.

For `"bicg"` with a non-Hermitian `H`, the shadow vector must be multiplied by
`H^†` (`v14 = H^† v4`); `solve` does this (pass `Hdag=` when `H` is a callable).

### Eigenvalues inside a circle (Sakurai-Sugiura method)

`komega.ss_points` / `komega.ss_eig` call the routines of `libkomega_ss`:

```python
center, radius = 1.0, 0.1
z = komega.ss_points(32, center, radius)           # quadrature points = shifts
res = komega.solve("bicg", H, b, z, left=b, threshold=1e-13)
out = komega.ss_eig(res.x[0], center, radius, 12)  # g_j = <b|(z_j - H)^-1|b>
print(out.eig, out.weight, out.rank)               # weight = |<phi|b>|^2
```

`nmom` (12 above) must exceed the number of eigenvalues in and near the circle;
if `out.rank == nl * nmom`, increase it. For degenerate eigenvalues pass
`g[a, b, j]` of shape `(nl, nl, nq)` built from `nl` right-hand sides (see
`TestSakuraiSugiura` in `test_komega.py`).

Keep the number of eigenvalues inside the circle small: the accuracy can fall
quickly with their number per channel, without an error and with
`out.rank < nl * nmom`, and in the experiments listed in the manual (remarks
of `komega_ss_eig`) other `nmom` / `nq` / `tol` did not recover it. Use small
circles or more channels with independent vectors (`komega.solve_block`
solves the right-hand sides together), and compare with the eigenvalues from
a second circle of another center and radius (an indication, not a bound).

With `nl > 1` a degenerate eigenvalue comes back as several poles whose
weights are meaningful only as a sum. `komega.ss_diagnose` sums them and gives
the singular values and the rank of the sum:

```python
dg = komega.ss_diagnose(out.eig, out.weight, dist=1e-6, tol=1e-6)
print(dg.eig, dg.rank, dg.spread, dg.gap)          # one entry per cluster
print(dg.sv)                                       # (nl, ncl): one column per cluster
```

`dist` (poles closer than this are one cluster) and `tol` (relative cut-off of
the singular values) are separate and should be reported with the result. The
rank is the number of states of the cluster which the vectors see: a lower
bound of the degeneracy, and 2 or more also for different eigenvalues closer
than `dist`. `example/python/residue_rank.py` is a complete example checked
against `numpy.linalg.eigh` (manual: tutorial "How many states does a probe
see?").

### Density of states and Green's function (kernel polynomial method)

`komega.kpm_moments` / `komega.kpm_dos` / `komega.kpm_green` call the
`komega_kpm_*` routines of `libkomega` (Hermitian `H` only):

```python
emin, emax = -2.0, 2.0                              # must enclose the spectrum
mu = komega.kpm_moments(H, b, 200, emin, emax)      # <b|T_n(H~)|b>, n < 200
rho = komega.kpm_dos(mu, emin, emax, e, kernel="jackson").real   # <b|delta(e-H)|b>
g = komega.kpm_green(mu, emin, emax, [0.5 + 0.3j])  # <b|(z-H)^-1|b>
mu2 = komega.kpm_moments(H, b, 200, emin, emax, left=L)   # <l_a|T_n|b>, shape (nl, 200)
```

Without `left` the bra is `b` itself and an even number of moments costs half
as many products. `kpm_moments` raises `ValueError` when the Chebyshev
vectors diverge because an eigenvalue of `H` is outside `[emin, emax]`; this
is a heuristic, not a verification of the bounds, which are the caller's
responsibility. The moments can be saved and passed to
`kpm_dos` / `kpm_green` later, with any energies and kernel
(`"jackson"`, `"lorentz"` with `kparam=lambda`, `"none"`).
`emin`, `emax` and `margin` (default 0.01 in all the three functions) must
then be those given to `kpm_moments`. `kpm_dos` / `kpm_green` raise
`ValueError` for invalid arguments, for NaN or Inf in the input and when a
result overflows; `kpm_green` also when `z` contains one of the two ends of
the scaled interval, where the formula is singular.

### Time evolution (Krylov-subspace method)

`komega.expm` calls the routines of `libkomega_expm`:

```python
res = komega.expm(H, psi0, -1j * dt, tol=1e-10, mmax=30)   # exp(-i dt H) psi0
print(res.finished, res.psi, res.nprod, res.nstep, res.error)
```

`H` must be Hermitian (a matrix or a function `v -> H v`); the coefficient is
any complex number (`-tau` for the imaginary time). Check `res.finished`:
with `res.status` 1 (`itermax` products used) or 3 - 6 (see
`komega.EXPM_STATUS_MESSAGE`), `res.psi` is the vector at the part `res.done`
of the interval (with 3 - 6 unless its norm overflows). After status 1,
`komega.expm(H, res.psi, (1 - res.done) * coef, ...)` continues; if
`res.done` is 0, `itermax` is too small for one sub-step. Invalid arguments
raise `ValueError`.

### Several right-hand sides at once (shifted block BiCG)

`komega.solve_block` calls the solver of `libkomega_block`:

```python
z = komega.ss_points(48, center, radius)
out = komega.solve_block(H, B, z, threshold=1e-13)  # B: (ndim, nrhs)
print(out.status, out.iterations, out.residual)     # residual: relative to |B|
ss = komega.ss_eig(out.x, center, radius, 8)        # out.x: (nl, nrhs, nz)
```

`out.x[a, b, k] = u_a^† (z_k - H)^{-1} B[:, b]` with `u = left` (default `B`).
It can be given to `ss_eig` only when `nl == nrhs`, as with the default `left`.
`out.residual` is `None` when the initialization failed and an array of NaN
when the iteration ended with `out.status[1] >= 2`; `out.status[2]` is a
shift index counted from 1 (0 if none).
With `nrhs` right-hand sides an eigenvalue of multiplicity up to `nrhs` is
returned that many times by `ss_eig`. `out.status[1]` is 0 when converged;
6 means that the block became linearly dependent (see `BLOCK_STATUS_MESSAGE`
and the manual).

With `deflation=True` columns of `B` which are linearly dependent or zero are
allowed, and a block which loses rank during the iteration does not end it
(`komega_bbicg_init_defl`):

```python
out = komega.solve_block(H, B, z, threshold=1e-10, deflation=True, deftol=0.0)
print(out.rank, out.width, out.deflated, out.restarts)  # rank of B, last width, ...
print(out.dropped, out.residual_col, out.products)      # per column; columns multiplied by H
```

The result is then a `BlockDeflResult` (the fields of `BlockResult` and the
ones above; see the docstring). `out.x` holds the solutions of all the original
columns. A column is dropped when what is left of it after the
orthogonalization against the columns before it is at most `deftol` times its
norm (at least the rounding level); during the iterations a column of a block
is left out when it is dependent at the rounding level, or small and without
effect on the residuals at the level of `threshold` (`out.width` can be 0 at
the end). What is left out is part of the reported residuals, and status 6
then means that it is above `threshold`;
`out.residual` and `out.residual_col` are given after status 0, 1 and 6 (NaN
after the other codes of the iteration; `None`, like `out.dropped`, when the
initialization itself failed). `H` is called with blocks of 1 to `nrhs` columns (the
width at that iteration). `python/spin_block.py` is an example (8 dependent
right-hand sides of a spin chain).

### Finding the shared libraries

* `KOMEGA_LIB`: path of `libkomega.so` (default: `../src/.libs/` of the build
  tree, `PREFIX/lib` or `PREFIX/lib64` for an installed `komega.py`, then the
  `libdir` of `pkg-config komega` -- for a module installed by pip; set
  `PKG_CONFIG_PATH` -- and then the system loader).
* `KOMEGA_BLAS`: path of the BLAS shared library. `libkomega` does not record
  its BLAS dependency, so BLAS is loaded first (default: `openblas` or `blas`
  as found by the system; add its directory to `LD_LIBRARY_PATH` if needed).

* `KOMEGA_SS_LIB`: path of `libkomega_ss.so` (default: next to `libkomega`),
  used only by `ss_points` / `ss_eig` / `ss_diagnose` and loaded at their first call.

* `KOMEGA_LAPACK`: path of the LAPACK shared library, needed by `libkomega_ss`,
  `libkomega_expm`, `libkomega_block` and `libshiftk` (not by `libkomega`).
  It is loaded with the first of them; LAPACK is looked up by itself when the libraries
  loaded so far do not contain it (OpenBLAS does).

* `KOMEGA_EXPM_LIB`: path of `libkomega_expm.so` (default: next to
  `libkomega`), used only by `expm`; it needs LAPACK as well (`KOMEGA_LAPACK`).

* `KOMEGA_BLOCK_LIB`: path of `libkomega_block.so` (default: next to
  `libkomega`); needs LAPACK like `libkomega_ss` and is loaded at the first
  call of `solve_block`.

The wrapper passes no MPI communicator, i.e. it uses the library serially.

## Running the tests

```sh
python3 python/test_komega.py -v
python3 python/test_green.py -v
```

## The sample program from Python (`shiftk.py`)

The computational part of `ShiftK.out` is the library `libshiftk`;
`shiftk.py` loads it and reads the same input file:

```sh
cd app/sample/chain_complex
python3 ../../../python/shiftk.py namelist.def                    # same files as ShiftK.out
python3 ../../../python/shiftk.py namelist.def --method kpm --nmom 400
python3 ../../../python/shiftk.py namelist.def --method ss --center -0.1 --radius 0.45
```

* default: the calculation of `ShiftK.out` (`calctype` `normal` / `restart` /
  `recalc`), done by the library; the output files are the same.
  `app/sample/restart` is a three-step example (`step1.def`, `step2.def`,
  `step3.def`). `maxloops` of a restart is the total number of iterations,
  those of the saved run included (unlike `itermax` of `komega.solve` with
  `restart=`, which counts further iterations).
* `--method kpm`: Green's function on the frequency grid of the input file by
  the kernel polynomial method (`komega.kpm_moments` / `kpm_green` with the
  Hamiltonian of the library) -> `output/dynamicalG_kpm.dat`,
  `output/kpm_moments.dat`.
* `--method ss`: eigenvalues in a circle by the Sakurai-Sugiura method
  (shifted COCG/BiCG at the quadrature points, then `komega.ss_eig`) ->
  `output/ss_eig.dat`. If the linear equations did not converge within
  `maxloops`, the file is still written (its header says `NOT converged`)
  and the exit status is 3.

As a module (`import shiftk`): `session`, `set_ham_file` / `set_ham_chain`,
`set_rhs_file` / `set_rhs_ground` / `set_rhs`, `green`, `ham_prod`,
`energy_range` (bounds, residual and whether LOBPCG converged), `kpm`, `ss`,
...; errors of the library raise
`shiftk.ShiftKError` with the code of `shiftk.h`. The options, the output
formats and the functions are described in the manual
("Library and Python front end" and the ShiftK tutorials).

`SHIFTK_LIB` selects `libshiftk.so`; `libkomega` is then taken from the
matching place unless `KOMEGA_LIB` is set. Both are found without any
variable in the build tree, and in `PREFIX/lib` or `PREFIX/lib64` from the place of an
installed `shiftk.py` (`PREFIX/share/komega/python`). BLAS and LAPACK are
not searched there: they come from the loader path (system directories,
`LD_LIBRARY_PATH`) or from `KOMEGA_BLAS` / `KOMEGA_LAPACK`. Serial
only: the library uses MPI only if the calling program has initialized it,
which `shiftk.py` never does (an MPI build works as one process; for
parallel runs use `ShiftK.out`, or an MPI program which calls `libshiftk`
after `MPI_Init`). One calculation at a time per process.

```sh
python3 python/test_shiftk.py -v       # SHIFTK_EXE=... selects ShiftK.out
```

## Small samples for ShiftK.out

```sh
# write a 12-dimensional sample (real -> COCG, complex -> BiCG)
python3 python/shiftk_tool.py generate mysample --ndim 12 --kind complex --seed 2

# run ShiftK.out on it (in a temporary copy) and compare with a dense solve
python3 python/shiftk_tool.py check mysample --shiftk app/src/ShiftK.out

# or check an output/dynamicalG.dat that already exists
python3 python/shiftk_tool.py check mysample
```

`check` compares `G(z) = <b|(z - H)^{-1}|b>` on the frequency grid given in
`namelist.def`; it needs `inham` and `invec`, so it does not apply to the
`denovo` sample. `app/sample/chain_real` and `app/sample/chain_complex` were
written by `generate` with `--seed 1` and `--kind complex --seed 2`.
