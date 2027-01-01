#!/usr/bin/env python3
"""Python front end of the sample program of Komega (library libshiftk).

The computational part of ``ShiftK.out`` (Hamiltonian-vector product, ground
state by LOBPCG, dynamical Green's function by the shifted COCG/BiCG method)
is the Fortran library ``libshiftk``. This file loads it with ctypes through
its C interface (``app/src/shiftk.h``) and is both

* a command, which reads the same input file as ``ShiftK.out`` and writes the
  same files::

      python3 shiftk.py namelist.def

  and, with ``--method``, computes with methods ``ShiftK.out`` does not have,
  using the Hamiltonian of the library and the functions of ``komega.py``::

      python3 shiftk.py namelist.def --method kpm --nmom 400 --kernel jackson
      python3 shiftk.py namelist.def --method ss --center -1.0 --radius 0.5

* a module::

      import numpy as np
      import shiftk       # in python/ of the source tree, or with the installed
                          # <prefix>/share/komega/python in PYTHONPATH

      with shiftk.session(logfile="shiftk.log"):
          shiftk.set_ham_chain(nsite=8, Jx=1.0, Jy=1.0, Jz=1.0, Dz=0.0)
          shiftk.set_rhs_ground()             # LOBPCG, as ShiftK.out does
          z = np.linspace(-4.0, 4.0, 81) + 0.1j
          res = shiftk.green(z)               # <rhs|(z - H)^-1|rhs>
          print(res.converged, res.iterations, res.g[:3])

Locating the shared libraries
-----------------------------
``SHIFTK_LIB`` : path of libshiftk.so / .dylib. Default: ``<repo>/app/src/.libs``
                 (build tree), then ``<prefix>/lib`` or ``lib64`` when this
                 file is in ``<prefix>/share/komega/python`` (installed
                 tree), then the system loader.
libkomega and BLAS are loaded first through ``komega.py`` (``KOMEGA_LIB``,
``KOMEGA_BLAS``, ``KOMEGA_LAPACK``, see there). When ``KOMEGA_LIB`` is not
set, libkomega is taken from the place that corresponds to libshiftk (the
same directory, or ``src/.libs`` of the same build tree), so that
``SHIFTK_LIB`` alone is enough.

Only serial calculations: the library uses MPI only when the calling program
has initialized it, and this module never does. A library built with MPI
works (as one process) if its MPI shared library can be loaded. For parallel
calculations use ``ShiftK.out``, or an MPI program which calls libshiftk
after ``MPI_Init`` (``shiftk.h``).

The state is kept in the library: one calculation (`init` ... `finalize`) at
a time in a process.
"""
import argparse
import contextlib
import ctypes
import ctypes.util
import glob
import os
import sys
import warnings
from collections import namedtuple

import numpy as np

import komega

__all__ = ["load", "ShiftKError", "ERROR_MESSAGE", "MODES", "run", "init",
           "finalize", "session", "setup", "solve", "set_ham_file",
           "set_ham_chain", "set_cg", "set_rhs_file", "set_rhs_ground",
           "set_rhs", "green", "ham_prod", "energy_range", "info", "get_rhs",
           "get_z", "GreenResult", "Info", "kpm", "ss", "KPMResult", "EnergyRange",
           "main"]

#: error codes of the library (shiftk.h)
ERROR_MESSAGE = {
    1: "the input file (namelists) can not be opened or read",
    2: "the Hamiltonian file can not be opened or read",
    3: "the vector file can not be opened or read, or has a wrong dimension",
    4: "the restart files in output/ can not be opened or read",
    5: "invalid argument or parameter",
    6: "wrong order of the calls",
    7: "not available with this number of processes",
    8: "an output file can not be opened or written",
    9: "the memory can not be allocated",
}

#: ``mode`` of `green` (calctype of the namelist DYN)
MODES = {"normal": 0, "restart": 1, "recalc": 2}

GreenResult = namedtuple("GreenResult", "g status iterations converged")
Info = namedtuple("Info", "ndim bicg nomega maxloops threshold")
KPMResult = namedtuple("KPMResult", "z g mu emin emax")
EnergyRange = namedtuple("EnergyRange", "emin emax residual converged")

_MAXPATH = 255
_lib = None


class ShiftKError(RuntimeError):
    """An error code returned by libshiftk (``code``, see `ERROR_MESSAGE`)."""

    def __init__(self, where, code):
        self.code = code
        RuntimeError.__init__(self, "%s: %s (code %d)" % (
            where, ERROR_MESSAGE.get(code, "unknown error"), code))


def _find(name, subdir):
    """libNAME in <repo>/SUBDIR/.libs, in <prefix>/lib{,64} or by the loader."""
    here = os.path.dirname(os.path.abspath(__file__))
    dirs = [os.path.join(here, "..", *(subdir + [".libs"]))]
    dirs += [os.path.join(here, "..", "..", "..", d) for d in ("lib", "lib64")]
    for d in dirs:
        for pat in ("lib%s.so", "lib%s.dylib", "lib%s.so.*"):
            hits = sorted(glob.glob(os.path.join(d, pat % name)))
            if hits:
                return os.path.normpath(hits[0])
    return ctypes.util.find_library(name)


def _komega_for(path):
    """libkomega that belongs to the libshiftk at ``path`` (or None)."""
    d, name = os.path.split(os.path.abspath(path))
    kname = name.replace("libshiftk", "libkomega", 1)
    for cand in (os.path.join(d, kname),
                 os.path.join(d, "..", "..", "..", "src", ".libs", kname)):
        if os.path.exists(cand):
            return os.path.normpath(cand)
    return None


def load(path=None):
    """Load libkomega (through `komega.load`) and libshiftk; return its handle."""
    global _lib
    path = path or os.environ.get("SHIFTK_LIB") or _find("shiftk", ["app", "src"])
    if not path:
        raise OSError("libshiftk not found; set SHIFTK_LIB")
    if komega._lib is None:
        kpath = os.environ.get("KOMEGA_LIB") or _komega_for(path)
        komega.load(kpath)
    # libshiftk needs LAPACK (LOBPCG): as komega.load_ss does, load the one
    # of KOMEGA_LAPACK first, or look it up if libshiftk does not load
    lapack = os.environ.get("KOMEGA_LAPACK")
    if lapack:
        ctypes.CDLL(lapack, mode=ctypes.RTLD_GLOBAL)
    try:
        lib = ctypes.CDLL(path, mode=ctypes.RTLD_GLOBAL)
    except OSError:
        found = None if lapack else ctypes.util.find_library("lapack")
        if not found:
            raise
        ctypes.CDLL(found, mode=ctypes.RTLD_GLOBAL)
        lib = ctypes.CDLL(path, mode=ctypes.RTLD_GLOBAL)
    for name in ("shiftk_run", "shiftk_init", "shiftk_finalize", "shiftk_setup",
                 "shiftk_solve", "shiftk_set_ham_file", "shiftk_set_ham_chain",
                 "shiftk_set_cg", "shiftk_set_rhs_file", "shiftk_set_rhs_ground",
                 "shiftk_set_rhs", "shiftk_green", "shiftk_ham_prod",
                 "shiftk_energy_range", "shiftk_get_info", "shiftk_get_rhs",
                 "shiftk_get_z"):
        getattr(lib, name).restype = ctypes.c_int
    _lib = lib
    return lib


def _get():
    return _lib or load()


def _call(name, *args):
    """Call a library function; raise `ShiftKError` if it returns non-zero."""
    lib = _get()
    sys.stdout.flush()          # keep the order of our output and Fortran's
    code = getattr(lib, name)(*args)
    if code != 0:
        raise ShiftKError(name, code)


def _path(name):
    p = os.fsencode(name)
    if len(p) > _MAXPATH:
        raise ValueError("file name longer than %d bytes" % _MAXPATH)
    return ctypes.c_char_p(p)


def _i(v):
    return ctypes.byref(ctypes.c_int(int(v)))


def _d(v):
    return ctypes.byref(ctypes.c_double(float(v)))


def _p(a):
    return a.ctypes.data_as(ctypes.c_void_p)


def _cint(name, v, lowest):
    if isinstance(v, (bool, np.bool_)) or int(v) != v \
            or not lowest <= int(v) <= 2**31 - 1:
        raise ValueError("%s must be an integer >= %d that fits a C int"
                         % (name, lowest))
    return int(v)


# ------------------------------------------------------------- library calls
def run(namelist):
    """The whole calculation of ``ShiftK.out namelist`` (same output files)."""
    _call("shiftk_run", _path(namelist))


def init(logfile=""):
    """Start a calculation. The messages of the library go to ``logfile``,
    or to the standard output if it is empty."""
    _call("shiftk_init", _path(logfile))


def finalize():
    """End the calculation and release the memory of the library."""
    _call("shiftk_finalize")


@contextlib.contextmanager
def session(logfile=""):
    """``with shiftk.session(): ...`` = `init`, the block, `finalize`."""
    init(logfile)
    try:
        yield
    finally:
        finalize()


def setup(namelist):
    """Read an input file of ShiftK.out: Hamiltonian, right-hand side vector
    and parameters. Call it just after `init`."""
    _call("shiftk_setup", _path(namelist))


def solve():
    """After `setup`: compute at the frequencies of the input file and write
    ``output/dynamicalG.dat``, ``residual.dat`` and the restart files."""
    _call("shiftk_solve")


def set_ham_file(filename):
    """Hamiltonian from a file in the format of ShiftK.out (``InHam``)."""
    _call("shiftk_set_ham_file", _path(filename))


def set_ham_chain(nsite=4, Jx=1.0, Jy=1.0, Jz=1.0, Dz=0.0):
    """Spin chain of the namelist ``ham`` (matrix-free); ndim = 2**nsite."""
    _call("shiftk_set_ham_chain", _i(_cint("nsite", nsite, 1)), _d(Jx), _d(Jy),
          _d(Jz), _d(Dz))


def set_cg(maxloops=0, convfactor=8):
    """Namelist ``cg``: at most ``maxloops`` iterations (0: the dimension;
    ``maxloops >= 0``); the threshold is ``10**(-convfactor)``,
    ``0 <= convfactor <= 300``. May be called again; `energy_range` is then
    computed again with the new values."""
    _call("shiftk_set_cg", _i(_cint("maxloops", maxloops, 0)),
          _i(_cint("convfactor", convfactor, 0)))


def set_rhs_file(filename):
    """Right-hand side vector from a file in the format of ShiftK.out."""
    _call("shiftk_set_rhs_file", _path(filename))


def set_rhs_ground():
    """Right-hand side vector as ShiftK.out makes it without ``InVec``:
    the ground state (LOBPCG) with S_z of the first site applied."""
    _call("shiftk_set_rhs_ground")


def set_rhs(vec):
    """Right-hand side vector from an array of the dimension of H."""
    v = np.ascontiguousarray(vec, dtype=np.complex128).reshape(-1)
    if v.size != info().ndim:
        raise ValueError("the vector has %d components; the dimension is %d"
                         % (v.size, info().ndim))
    _call("shiftk_set_rhs", _p(v))


def green(z, mode="normal", outrestart=False):
    """``G(z) = <rhs|(z - H)^-1|rhs>`` with the shifted COCG/BiCG method.

    z          : complex frequencies (any shape; the result has the same).
    mode       : "normal", "restart" (continue the iteration saved in
                 ``output/``) or "recalc" (no iteration: from the saved
                 coefficients, also for other frequencies).
    outrestart : write ``output/TriDiagComp.dat`` and ``output/ResVec.dat0``
                 for a later "restart" / "recalc" (and ``output/RHSVec.dat0``
                 for the vector of `set_rhs_ground`, which starts from random
                 numbers: "restart" reads it back and continues with it).

    Returns `GreenResult` (g, status, iterations, converged). ``status`` is
    that of the library Komega. A run that did not converge is not an
    error: check ``converged`` (False also when ``maxloops`` was reached;
    None for "recalc", which does not iterate: the accuracy is that of the
    saved iterations). ``maxloops`` counts the iterations of the saved run
    too: a "restart" of a run that had converged, or had done ``maxloops``
    iterations or more, does none and leaves the restart files as they are.
    """
    if mode not in MODES:
        raise ValueError("mode must be one of %s" % sorted(MODES))
    zin = np.asarray(z)
    z1 = np.ascontiguousarray(zin, dtype=np.complex128).reshape(-1)
    nz = _cint("the number of frequencies", z1.size, 1)
    g = np.zeros(nz, dtype=np.complex128)
    status = (ctypes.c_int * 3)(0, 0, 0)
    _call("shiftk_green", _i(nz), _p(z1), _i(MODES[mode]),
          _i(1 if outrestart else 0), _p(g), status)
    st = tuple(status)
    conv = None if mode == "recalc" else (st[0] < 0 and st[1] == 0)
    return GreenResult(g.reshape(zin.shape), st, abs(st[0]), conv)


def ham_prod(vec):
    """``H @ vec`` with the Hamiltonian of the library."""
    v = np.ascontiguousarray(vec, dtype=np.complex128).reshape(-1)
    if v.size != info().ndim:
        raise ValueError("the vector has %d components; the dimension is %d"
                         % (v.size, info().ndim))
    out = np.zeros(v.size, dtype=np.complex128)
    _call("shiftk_ham_prod", _p(v), _p(out))
    return out


def energy_range():
    """`EnergyRange` (emin, emax, residual, converged): estimates of the
    extreme eigenvalues of H by LOBPCG. Converged values are kept; they are
    computed again after `set_cg`, and at every call while not converged.

    They are Rayleigh quotients, i.e. inside the true range. ``residual`` is
    the larger norm ``|H x - e x|`` of the two vectors and ``converged``
    tells whether it is below the threshold of `set_cg`: the LOBPCG
    iteration is limited by ``maxloops`` too, and values that are not
    converged must not be used as the bounds of the spectrum.
    """
    emin, emax, res = (ctypes.c_double(0.0) for _ in range(3))
    conv = ctypes.c_int(0)
    _call("shiftk_energy_range", ctypes.byref(emin), ctypes.byref(emax),
          ctypes.byref(res), ctypes.byref(conv))
    return EnergyRange(emin.value, emax.value, res.value, bool(conv.value))


def info():
    """`Info` (ndim, bicg, nomega, maxloops, threshold) of the calculation."""
    ndim, bicg, nomega, maxloops = (ctypes.c_int(0) for _ in range(4))
    threshold = ctypes.c_double(0.0)
    _call("shiftk_get_info", ctypes.byref(ndim), ctypes.byref(bicg),
          ctypes.byref(nomega), ctypes.byref(maxloops), ctypes.byref(threshold))
    return Info(ndim.value, bool(bicg.value), nomega.value, maxloops.value,
                threshold.value)


def get_rhs():
    """Copy of the right-hand side vector."""
    v = np.zeros(info().ndim, dtype=np.complex128)
    _call("shiftk_get_rhs", _p(v))
    return v


def get_z():
    """Frequencies of the input file (after `setup`, before `solve`;
    `green`, `kpm` and `ss` do not change them)."""
    z = np.zeros(max(info().nomega, 1), dtype=np.complex128)
    _call("shiftk_get_z", _p(z))
    return z


# ------------------------------------------- methods ShiftK.out does not have
def kpm(z, nmom=200, kernel="none", kparam=4.0, margin=0.01, emin=None,
        emax=None, check=True):
    """Green's function at ``z`` with the kernel polynomial method.

    The Chebyshev moments ``<rhs|T_n(H~)|rhs>`` are computed by
    `komega.kpm_moments` with the Hamiltonian of the library (which must be
    Hermitian) and summed by `komega.kpm_green`; see there for ``nmom``,
    ``kernel``, ``kparam`` and ``margin``.

    ``emin`` / ``emax`` must enclose the spectrum: the method works on the
    interval ``[c - a, c + a]`` with ``c = (emax + emin) / 2`` and
    ``a = (emax - emin) (1 + margin) / 2``, and an eigenvalue outside of it
    spoils the result. They are checked with `energy_range` (LOBPCG):

    * A bound that is not given is the LOBPCG estimate moved outwards by its
      residual norm. This needs converged estimates: otherwise (``maxloops``
      also limits LOBPCG) a `RuntimeError` tells to give ``emin`` and
      ``emax`` or to raise ``maxloops`` (`set_cg`, then `kpm` again).
    * Given bounds are compared with the estimates, which are inside the
      spectrum whether converged or not: an estimate outside the interval
      proves that an eigenvalue is outside, and is a `ValueError`. If the
      estimates are not converged the opposite can not be told, and a
      `RuntimeWarning` says so. ``check=False`` skips this (and the LOBPCG
      run) when both bounds are given.

    `komega.kpm_moments` raises `ValueError` when the Chebyshev vectors
    grow (an eigenvalue outside with a visible weight in the vector), and a
    result that is not finite is a `FloatingPointError`: nothing is
    returned in these cases.

    Returns `KPMResult` (z, g, mu, emin, emax).
    """
    given = emin is not None and emax is not None
    if check or not given:
        er = energy_range()
        if not given:
            if not er.converged:
                raise RuntimeError(
                    "kpm: the bounds of the spectrum by LOBPCG are not "
                    "converged (residual %.3e; maxloops also limits LOBPCG): "
                    "give emin and emax (--emin, --emax), or raise maxloops"
                    % er.residual)
            emin = er.emin - er.residual if emin is None else emin
            emax = er.emax + er.residual if emax is None else emax
        emin, emax, margin = float(emin), float(emax), float(margin)
        if not (np.isfinite([emin, emax, margin]).all() and emin < emax
                and margin >= 0.0):
            raise ValueError("kpm: emin < emax and margin >= 0 are required")
        cen, half = 0.5 * (emax + emin), 0.5 * (emax - emin) * (1.0 + margin)
        tol = 1e-12 * max(abs(emin), abs(emax), 2.0 * half)
        if er.emin < cen - half - tol or er.emax > cen + half + tol:
            raise ValueError(
                "kpm: the spectrum is not inside the interval [%.9g, %.9g] "
                "of emin = %.9g, emax = %.9g, margin = %g: LOBPCG finds "
                "eigenvalues down to %.9g and up to %.9g"
                % (cen - half, cen + half, emin, emax, margin, er.emin, er.emax))
        if not er.converged:
            warnings.warn(
                "kpm: the LOBPCG estimates of the extreme eigenvalues are not "
                "converged (residual %.3e): the given emin and emax could "
                "not be verified" % er.residual, RuntimeWarning, stacklevel=2)
    z = np.asarray(z, dtype=np.complex128)
    mu = komega.kpm_moments(ham_prod, get_rhs(), nmom, emin, emax, margin=margin)
    g = komega.kpm_green(mu, emin, emax, z.reshape(-1), kernel=kernel,
                         kparam=kparam, margin=margin)
    if not (np.isfinite(mu).all() and np.isfinite(g).all()):
        raise FloatingPointError("kpm: the result is not finite")
    return KPMResult(z, g.reshape(z.shape), mu, emin, emax)


def ss(center, radius, nq=32, nmom=8, tol=1e-12):
    """Eigenvalues of H inside a circle with the Sakurai-Sugiura method.

    The Green's function is computed by `green` at the ``nq`` quadrature
    points of `komega.ss_points`; `komega.ss_eig` extracts the eigenvalues
    and the weights ``|<phi|rhs>|^2`` (only eigenvectors that overlap with
    the right-hand side vector are found; see `komega.ss_eig` for the limits
    of the accuracy).

    Returns (`komega.SSResult`, `GreenResult`): the second one tells whether
    the linear equations converged; if not, the eigenvalues are unreliable.
    """
    zq = komega.ss_points(nq, center, radius)
    res = green(zq)
    return komega.ss_eig(res.g, center, radius, nmom, tol=tol), res


# ------------------------------------------------------------------- command
def _write_green(path, z, g, header):
    with open(path, "w") as f:
        f.write(header)
        for zk, gk in zip(z, g):
            f.write("%17.9e %17.9e %17.9e %17.9e\n" % (zk.real, zk.imag, gk.real, gk.imag))


def _main_kpm(args):
    with session():
        setup(args.namelist)
        z = get_z()
        res = kpm(z, nmom=args.nmom, kernel=args.kernel, kparam=args.kparam,
                  margin=args.margin, emin=args.emin, emax=args.emax)
    os.makedirs("output", exist_ok=True)
    _write_green(os.path.join("output", "dynamicalG_kpm.dat"), z, res.g,
                 "# KPM: nmom = %d, kernel = %s, emin = %.9e, emax = %.9e\n"
                 "# Re(z) Im(z) Re(G) Im(G)\n"
                 % (args.nmom, args.kernel, res.emin, res.emax))
    with open(os.path.join("output", "kpm_moments.dat"), "w") as f:
        f.write("# emin = %.16e, emax = %.16e, margin = %.16e\n# n Re(mu_n) Im(mu_n)\n"
                % (res.emin, res.emax, args.margin))
        for n, m in enumerate(res.mu):
            f.write("%8d %24.16e %24.16e\n" % (n, m.real, m.imag))
    print("\n  KPM : %d moments in [%.6f, %.6f], kernel %s"
          % (args.nmom, res.emin, res.emax, args.kernel))
    print("  output/dynamicalG_kpm.dat, output/kpm_moments.dat are written.")
    return 0


def _main_ss(args):
    with session():
        setup(args.namelist)
        if args.center is None or args.radius is None:
            z = get_z()
            lo, hi = z.real.min(), z.real.max()
            center = 0.5 * (lo + hi) if args.center is None else args.center
            radius = max(0.5 * (hi - lo), 1e-8) if args.radius is None else args.radius
        else:
            center, radius = args.center, args.radius
        eig, lin = ss(center, radius, nq=args.nq, nmom=args.nmom, tol=args.tol)
    os.makedirs("output", exist_ok=True)
    with open(os.path.join("output", "ss_eig.dat"), "w") as f:
        f.write("# Sakurai-Sugiura: center = %.9e, radius = %.9e, nq = %d, nmom = %d\n"
                "# rank = %d, linear equations %s in %d iterations\n"
                "# Re(E) Im(E) Re(weight) Im(weight)\n"
                % (center, radius, args.nq, args.nmom, eig.rank,
                   "converged" if lin.converged else "NOT converged", lin.iterations))
        for e, w in zip(eig.eig, eig.weight):
            f.write("%24.16e %24.16e %24.16e %24.16e\n" % (e.real, e.imag, w.real, w.imag))
    print("\n  Sakurai-Sugiura : %d eigenvalue(s) in |z - (%.6f)| < %.6f (rank %d)"
          % (eig.eig.size, center, radius, eig.rank))
    for e, w in zip(eig.eig, eig.weight):
        print("    %18.10f %12.3e   weight %14.6e" % (e.real, e.imag, w.real))
    print("  output/ss_eig.dat is written.")
    if not lin.converged:
        print("  WARNING: the linear equations did not converge "
              "(increase maxloops); the eigenvalues are unreliable.")
        return 3
    if eig.rank >= args.nmom:
        print("  WARNING: the rank reached nmom; increase --nmom or shrink the circle.")
    return 0


def main(argv=None):
    ap = argparse.ArgumentParser(
        description="Sample program of Komega driven from Python: reads the "
        "input file of ShiftK.out and computes with libshiftk.")
    ap.add_argument("namelist", help="input file of ShiftK.out (namelists)")
    ap.add_argument("--method", choices=("shifted", "kpm", "ss"), default="shifted",
                    help="shifted: shifted COCG/BiCG, the calculation and the "
                    "output files of ShiftK.out (default); kpm: Green's "
                    "function by the kernel polynomial method; ss: eigenvalues "
                    "in a circle by the Sakurai-Sugiura method")
    g = ap.add_argument_group("kpm and ss")
    g.add_argument("--nmom", type=int, default=None,
                   help="number of Chebyshev moments (kpm, default 200) or of "
                   "moments of the contour integral (ss, default 8)")
    g = ap.add_argument_group("kpm")
    g.add_argument("--kernel", choices=sorted(komega.KPM_KERNELS), default="none")
    g.add_argument("--kparam", type=float, default=4.0, help="parameter of the Lorentz kernel")
    g.add_argument("--margin", type=float, default=0.01)
    g.add_argument("--emin", type=float, default=None,
                   help="lower bound of the spectrum (default: LOBPCG, which "
                   "must converge within maxloops unless --emin and --emax "
                   "are both given)")
    g.add_argument("--emax", type=float, default=None,
                   help="upper bound of the spectrum (default: LOBPCG, which "
                   "must converge within maxloops unless --emin and --emax "
                   "are both given)")
    g = ap.add_argument_group("ss")
    g.add_argument("--center", type=float, default=None,
                   help="center of the circle on the real axis (default: "
                   "middle of the frequency range of the input file)")
    g.add_argument("--radius", type=float, default=None,
                   help="radius of the circle (default: half of that range)")
    g.add_argument("--nq", type=int, default=32, help="number of quadrature points")
    g.add_argument("--tol", type=float, default=1e-12,
                   help="cut-off of the singular values")
    args = ap.parse_args(argv)
    if args.nmom is None:
        args.nmom = 200 if args.method == "kpm" else 8
    try:
        if args.method == "kpm":
            return _main_kpm(args)
        if args.method == "ss":
            return _main_ss(args)
        run(args.namelist)
        print("\n #####  Done  #####\n")
        return 0
    except (RuntimeError, ValueError, OSError, ArithmeticError) as e:
        # ShiftKError and what komega.py raises (ValueError, RuntimeError)
        sys.stdout.flush()
        print("shiftk.py: %s" % e, file=sys.stderr)
        if _lib is None and isinstance(e, OSError):
            print("shiftk.py: a library could not be loaded. If BLAS or LAPACK "
                  "is not in a standard place, set KOMEGA_BLAS (KOMEGA_LAPACK) "
                  "to its file; SHIFTK_LIB selects libshiftk.", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
