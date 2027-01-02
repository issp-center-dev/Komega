<a name= "english">
[日本語]( README_ja.md#japanese ) / English 

<img src="doc/figs/komega.png" width="300">

[![CI](https://github.com/issp-center-dev/Komega/actions/workflows/ci.yml/badge.svg)](https://github.com/issp-center-dev/Komega/actions/workflows/ci.yml)
[![License: LGPL](https://img.shields.io/badge/License-LGPL-blue.svg)](COPYING.LESSER)
[![Documentation](https://img.shields.io/badge/docs-online-blue.svg)](https://issp-center-dev.github.io/Komega/)

# What ? 

This package provides the solver library based on Shifted-Krylov subspace method and the software to calculate dynamical Green function by inputting the Hamiltonian and the vector of the excited state.

The library never sees the matrix: the caller supplies the matrix-vector products.
Since version 3.0.0 it contains, besides the shifted solvers, four more methods built on the same products:

| What it computes | Method | Library | Needs | MPI |
|---|---|---|---|---|
| Green's function `<i\|(z-H)^{-1}\|j>` at many `z` at once | shifted CG / COCG / BiCG | `libkomega` | BLAS | yes |
| Eigenvalues inside a circle of the complex plane, and their weights | Sakurai-Sugiura method (post-processing of the solutions of the shifted solvers) | `libkomega_ss` | LAPACK | not needed (it works on the projected solutions only) |
| Density of states and Green's function over the whole spectrum, with a fixed number of products | kernel polynomial method | `libkomega` | BLAS | yes |
| `exp(cH)v` (real- and imaginary-time evolution) with an error estimate | Krylov-subspace method | `libkomega_expm` | LAPACK | yes |
| Green's functions of several right-hand sides in one Krylov process | shifted block BiCG | `libkomega_block` | LAPACK | yes |

Each of them has a section in the reference, a step-by-step tutorial with an example program
(`example/c/`, and `example/fortran/` for the shifted solver), and can be tried from Python (`python/README.md`).
The sample program `ShiftK.out` uses the shifted solvers (COCG and BiCG); its computational part is the
library `libshiftk`, and its Python front end `python/shiftk.py` can also apply the kernel polynomial and
the Sakurai-Sugiura methods to the same input (see "Test of the software" below).
The changes since version 2.0.0, and what a program written for 2.0.0 has to know, are listed in [NEWS.md](NEWS.md).

# Download

 * Latest release

   https://github.com/issp-center-dev/Komega/releases/download/v3.0.0/komega-3.0.0.tar.gz
 * Release note

   https://github.com/issp-center-dev/Komega/releases/tag/v3.0.0
 * Other version
 
   https://github.com/issp-center-dev/Komega/releases
   
# How to cite

Please cite both the software, with the version you used, and the article that describes the method and the library.

 * Software (version 3.0.0; no DOI has been issued for the software yet):

   Kω, version 3.0.0 (2026), https://github.com/issp-center-dev/Komega/releases/tag/v3.0.0

 * Article:

   T. Hoshi, M. Kawamura, K. Yoshimi, Y. Motoyama, T. Misawa, Y. Yamaji, S. Todo, N. Kawashima, and T. Sogabe,
   "Kω — Open-source library for the shifted Krylov subspace method of the form (zI−H)x=b",
   Comput. Phys. Commun. **258**, 107536 (2021). https://doi.org/10.1016/j.cpc.2020.107536

The DOI of the article, and the DOI of the older program files on Mendeley Data (version 2.0.0-r1b), do not refer to version 3.0.0.
The same data are in [CITATION.cff](CITATION.cff); "Cite this repository" on GitHub gives BibTeX for the software only, the article is cited separately.
A program that bundles Kω (HΦ, for example) fixes the version: cite the version that program contains
(other versions: https://github.com/issp-center-dev/Komega/releases).

# Prerequisite

 * fortran compiler
 * BLAS library  
 * LAPACK library (used by `libkomega_ss`, `libkomega_expm`, `libkomega_block`, the tests and the sample program; `libkomega` itself needs BLAS only)
 * MPI library (Optional)

# Documents

The manual covers the library and the sample program (tutorials, reference, algorithms).

 * [Manual](https://issp-center-dev.github.io/Komega/) (all versions; the first links there lead to the newest release, or to the development version before the first release with this manual)
 * Released version (`stable`, from 3.0.0 on)
   * Japanese ([HTML](https://issp-center-dev.github.io/Komega/stable/ja/index.html)/[PDF](https://issp-center-dev.github.io/Komega/stable/ja/komega.pdf))
   * English ([HTML](https://issp-center-dev.github.io/Komega/stable/en/index.html)/[PDF](https://issp-center-dev.github.io/Komega/stable/en/komega.pdf))
 * Development version (`latest`, the `master` branch)
   * Japanese ([HTML](https://issp-center-dev.github.io/Komega/latest/ja/index.html)/[PDF](https://issp-center-dev.github.io/Komega/latest/ja/komega.pdf))
   * English ([HTML](https://issp-center-dev.github.io/Komega/latest/en/index.html)/[PDF](https://issp-center-dev.github.io/Komega/latest/en/komega.pdf))

How the manual is built and published: [doc/README.md](doc/README.md).

# Directory Tree

 * `app/`: The directory for the software
   * `src/`: The source directory for the software
   * `sample/`: The sample directory
     * `Shiftk.nb`: The mathmatica note book to test the software (for developers)
     * `denovo/`: Sample files not to input either Hamiltonian and the right-hand side initial vector
     * `from_file/`: Sample files to input both Hamiltonian and the right-hand side initial vector
     * `chain_real/`, `chain_complex/`: Small `from_file`-type samples (12 sites) used by `make check`; see `python/README.md`
     * `restart/`: A three-step example of an interrupted run, its restart and a recalculation at other frequencies
 * `example/c/`, `example/fortran/`: Example programs using the library (see the tutorials in the manual)
 * `example/cmake/`: A CMake project that builds these examples against an installed Kω
 * `skills/komega-integration/`: A skill for the coding agent Claude Code which guides the integration of the library into an existing application (see its `README.md`)
 * `python/`: Python helpers to try the library and to test it, and `shiftk.py`, the Python front end of the sample program (see `python/README.md`)
 * `NEWS.md`: Changes of each release
 * `CITATION.cff`: How to cite the software (Citation File Format)
 * `doc/`: The manual (see `doc/README.md`)
   * `en/`, `ja/`: The manual in English and in Japanese (library and sample program)
   * `Makefile`, `conf_common.py`: Build of the manual (`make docs` at the top level)
 * `configure`: Configuration script to build
 * `src/`: The source directory for the libraries
 * `test/`: The test directory for the libraries

# Install

The simplest procedure is as follows:

 * Type `$ ./configure --prefix=install_dir; make; make install`
   where `install_dir` should be replaced with the full path of the directory where
   the library will be stored.
 * The following objects are generated in the directory specified by `install_dir`.
   * In `install_dir/lib/`: Static and shared libraries (also `libshiftk`, the library of the sample program),
    the CMake package (`cmake/Komega/`) and the pkg-config files (`pkgconfig/komega*.pc`).
   * In `install_dir/include/`: Header files for C/C++ (`komega.h`, `komega_wrap.h`, `komega_expm_wrap.h`, and `shiftk.h` of `libshiftk`) and Fortran module files.
   * `install_dir/bin/ShiftK.out`: Sample program
   * In `install_dir/share/komega/python/`: `shiftk.py`, the Python front end of the sample program, and `komega.py`, which it uses
   * In `install_dir/share/komega/sample/`: Sample inputs for the sample program (`denovo/`, `from_file/`, `chain_real/`, `chain_complex/`, `restart/`)
   * In `install_dir/share/komega/example/`: The example programs using the library (`c/`, `fortran/`, `cmake/`)
   * In `install_dir/share/komega/skills/`: The skill `komega-integration` (plain files; nothing is written to the home directory or to any setting of Claude Code. To use it, copy it into the `.claude/skills/` directory of an application)

For more details, please see the manual.

# Test of the software

 * Change the directory to `app/sample/denovo/` or `app/sample/from_file/`.
   With an installed package, copy the directory of the same name under
   `install_dir/share/komega/sample/` to a writable place and use the copy.
 * Type the command `$ install_dir/bin/ShiftK.out namelist.def`
   (add `install_dir/lib` to the environment variable `LD_LIBRARY_PATH` beforehand).
 * When the software works well, the files such as `dynamicalG.dat` will be generated.
 * The details of the file format of `namelist.def` is written in the manual.
 * The computational part of the sample program is the library `libshiftk` (C header `shiftk.h`).
   In that sample directory, `python3 ../../../python/shiftk.py namelist.def`
   (installed: `python3 install_dir/share/komega/python/shiftk.py namelist.def`)
   runs the same calculation from Python (serial; Python 3 and NumPy), and its `--method kpm` / `--method ss`
   options compute with the kernel polynomial and Sakurai-Sugiura methods;
   `example/c/shiftk_green.c` calls the library from C.
   See "Library and Python front end" in the manual.
   With MPI use `ShiftK.out`, or call the library from a program which has called `MPI_Init`.

# Usage of libraries

## How to call each routines in the program

### For fortran/C/C++

See the manual.

## How to link the libraries

```
$ gfortran myprog.f90 -L install_dir/lib -lkomega -lblas -I install_dir/include
$ gcc myprog.c -L install_dir/lib -lkomega -lblas -I install_dir/include
```
etc.
When the static library is used from C/C++, link with the Fortran compiler
(e.g. `gcc -c myprog.c -I install_dir/include; gfortran myprog.o -L install_dir/lib -lkomega -lblas -fopenmp`),
which adds the Fortran and OpenMP run-time libraries.

The other methods are in libraries of their own, which are given before `-lkomega`
and need LAPACK as well:
```
$ gfortran myprog.f90 -L install_dir/lib -lkomega_ss -lkomega -llapack -lblas -I install_dir/include     # Sakurai-Sugiura
$ gfortran myprog.f90 -L install_dir/lib -lkomega_expm -lkomega -llapack -lblas -I install_dir/include   # time evolution
$ gfortran myprog.f90 -L install_dir/lib -lkomega_block -lkomega -llapack -lblas -I install_dir/include  # block BiCG
```
(the kernel polynomial method is in `libkomega`).

CMake and pkg-config can write these lines: the installation has a CMake package
(`find_package(Komega 3.0 CONFIG REQUIRED)`, targets `Komega::komega`, `Komega::block`, `Komega::ss`, `Komega::expm`)
and pkg-config files (`pkg-config --cflags --libs komega`; also `komega-block`, `komega-ss`, `komega-expm`).
See the section "Using the installed libraries from another project" of the manual (chapter "Install").

Add the `install_dir/lib` directry to the environment
variable `LD_LIBRARY_PATH` to execute the file with dynamic link.

# Test for libraries(Optional)

 * Move to the `test/` directory.
 * Type the command `$ ./solve_cc.x < complex_freq.in`.
 * The program is normally finished when Residual vector becomes sufficiently small. 
 * You can check other programs (`solve_rc.x`, `solve_cr.x`, `solve_rr.x`) in a similar way.
   For `solve_cr.x` and `solve_rr.x`, please use `real_freq.in` as an input file.
 * The parameters in `complex_freq.in`(you can modify the file name freely) are as follows
   * `ndim`: The dimeinsion of the psuedo Hamiltonian
   * `nl`: This parameter is used to test the projection.
     The vectors are calculated from the target vector up to `nl(<=ndim)`th vector.
   * `nz`: The number of the frequences to calculate.
   * `itermax`: The maximum number of iterations.
   * `threshold`: The threshold to judge the convergence.
   * `rnd_seed`: The seed of random number to generate pseudo Hamiltonian.
   * Write the value of each frequencies line by line after this namelist.
