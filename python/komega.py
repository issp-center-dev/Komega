"""ctypes interface of the Komega library (libkomega).

The library is called through its C interface (the BIND(C) symbols declared in
``src/komega.h``), i.e. exactly the way a C program such as HPhi calls it.

Public interface (EXPERIMENTAL, like the solver objects of the library it
uses: names and arguments may change before the next release)::

    import numpy as np
    import komega

    res = komega.green(H, rhs, z, left=L)   # res.x[a, k] = <l_a|(z_k - H)^-1|rhs>

`green` takes a matrix or a function ``v -> H v``, works on an object of the
library (`BiCGObject`), so that several solves can be in progress at once, and
raises `NotConverged` instead of returning an unconverged result. See its
documentation for the axis order, the types and what is copied.

The other functions are thin wrappers for tests and for trying the library
(`solve` / `recalc` over ``komega_<method>_init``, ..., of which only one
solve can be active in a process, and the wrappers of the other libraries)::

    res = komega.solve("bicg", H, b, z)          # x[i, k] = ((z_k - H)^-1 b)_i
    print(res.x, res.converged, res.iterations)

``python3 komega.py`` (or ``python3 -m komega``) prints which libraries are
found and runs a small solve against ``numpy.linalg.solve``.

Locating the shared libraries
-----------------------------
``KOMEGA_LIB``  : path of libkomega.so / .dylib (default: looked up in
                  ``<repo>/src/.libs``, in ``<prefix>/lib`` or ``lib64`` when
                  this file is installed in ``<prefix>/share/komega/python``,
                  in the ``libdir`` reported by ``pkg-config komega``, and
                  then with the system loader).
``KOMEGA_BLAS`` : path of the BLAS shared library.  libkomega does not record
                  its BLAS dependency, so BLAS has to be loaded first with
                  global symbol visibility (default: openblas / blas found by
                  ``ctypes.util.find_library``).

``KOMEGA_SS_LIB`` : path of libkomega_ss (default: next to libkomega), only
                  for `ss_points` / `ss_eig` / `ss_diagnose` (Sakurai-Sugiura
                  method); loaded at the first call of these functions.

``KOMEGA_LAPACK`` : path of the LAPACK shared library, needed by libkomega_ss,
                  libkomega_expm and libkomega_block (not by libkomega). It is
                  loaded with the first of them; without it LAPACK is looked
                  up only if the libraries loaded so far do not provide it
                  (OpenBLAS contains it).

``KOMEGA_EXPM_LIB`` : path of libkomega_expm (default: next to libkomega),
                  for `expm` (Krylov-subspace time evolution). It needs LAPACK
                  as well (``KOMEGA_LAPACK``).

``KOMEGA_BLOCK_LIB`` : path of libkomega_block (default: next to libkomega),
                  for `solve_block` (shifted block BiCG method). It needs
                  LAPACK as well (``KOMEGA_LAPACK``).

Only a serial library (or an MPI build used without a communicator, in a
process where MPI is not initialized) is supported: the communicator argument
is always passed as a NULL pointer.
"""
import ctypes
import ctypes.util
import glob
import os
import subprocess
import sys
from collections import namedtuple

import numpy as np

#: version of the Komega release this file belongs to (see `library_info`)
__version__ = "3.0.0"

__all__ = ["green", "GreenResult", "BiCGObject", "KomegaError", "NotConverged",
           "GREEN_STATUS_MESSAGE", "has_solver_objects", "library_info",
           "METHODS", "load", "Solver", "solve", "recalc", "Result",
           "STATUS_MESSAGE", "load_ss", "ss_points", "ss_eig", "SSResult",
           "ss_diagnose", "SSDiagnosis",
           "kpm_moments", "kpm_dos", "kpm_green", "KPM_KERNELS",
           "load_expm", "expm", "ExpmResult", "EXPM_STATUS_MESSAGE",
           "load_block", "solve_block", "BlockResult", "BLOCK_STATUS_MESSAGE",
           "BlockDeflResult"]

_Spec = namedtuple("_Spec", "vec z coef shadow")
#: vector type, shift type, alpha/beta type, uses a shadow residual
METHODS = {
    "cg_r": _Spec(np.float64, np.float64, np.float64, False),
    "cg_c": _Spec(np.complex128, np.float64, np.float64, False),
    "cocg": _Spec(np.complex128, np.complex128, np.complex128, False),
    "bicg": _Spec(np.complex128, np.complex128, np.complex128, True),
}

STATUS_MESSAGE = {
    0: "converged",
    1: "not converged within itermax",
    2: "alpha becomes infinity",
    3: "pi_seed becomes zero",
    4: "residual and shadow residual are orthogonal",
}

Result = namedtuple("Result", "x status iterations converged residual restart")

_lib = None
_lib_path = None
_ss = None


def _find_komega():
    here = os.path.dirname(os.path.abspath(__file__))
    # build tree, then the installed tree (this file in PREFIX/share/komega/python)
    for d in (os.path.join(here, "..", "src", ".libs"),
              os.path.join(here, "..", "..", "..", "lib"),
              os.path.join(here, "..", "..", "..", "lib64")):
        for pat in ("libkomega.so", "libkomega.dylib", "libkomega.so.*"):
            hits = sorted(glob.glob(os.path.join(d, pat)))
            if hits:
                return hits[0]
    # a copy of this file outside the tree (e.g. in a virtual environment):
    # the library directory of the installed Komega, if pkg-config knows it
    try:
        d = subprocess.run(["pkg-config", "--variable=libdir", "komega"],
                           stdout=subprocess.PIPE, stderr=subprocess.DEVNULL,
                           universal_newlines=True, timeout=20).stdout.strip()
    except (OSError, subprocess.SubprocessError):
        d = ""
    if d:
        for pat in ("libkomega.so", "libkomega.dylib", "libkomega.so.*"):
            hits = sorted(glob.glob(os.path.join(d, pat)))
            if hits:
                return hits[0]
    return ctypes.util.find_library("komega")


def load(path=None, blas=None):
    """Load libkomega (and BLAS before it) and return the ctypes handle."""
    global _lib, _lib_path
    blas = blas or os.environ.get("KOMEGA_BLAS")
    if blas is None:
        for name in ("openblas", "blas"):
            blas = ctypes.util.find_library(name)
            if blas:
                break
    if blas:
        ctypes.CDLL(blas, mode=ctypes.RTLD_GLOBAL)
    path = path or os.environ.get("KOMEGA_LIB") or _find_komega()
    if not path:
        raise OSError("libkomega not found; set KOMEGA_LIB (its full path) "
                      "or PKG_CONFIG_PATH (the directory of komega.pc)")
    _lib = ctypes.CDLL(path, mode=ctypes.RTLD_GLOBAL)
    _lib_path = path
    return _lib


def load_ss(path=None, lapack=None):
    """Load libkomega_ss (Sakurai-Sugiura routines) and return its handle.

    BLAS is loaded through `load`. LAPACK is loaded first when given
    (``lapack`` or ``KOMEGA_LAPACK``); otherwise it is looked up only if the
    libraries loaded so far do not provide it.
    """
    global _ss
    if _lib is None:
        load()
    lapack = lapack or os.environ.get("KOMEGA_LAPACK")
    if lapack:
        ctypes.CDLL(lapack, mode=ctypes.RTLD_GLOBAL)
    path = path or os.environ.get("KOMEGA_SS_LIB")
    if not path and _lib_path:
        d, name = os.path.split(_lib_path)
        cand = os.path.join(d, name.replace("libkomega", "libkomega_ss", 1))
        if os.path.exists(cand):
            path = cand
    path = path or ctypes.util.find_library("komega_ss")
    if not path:
        raise OSError("libkomega_ss not found; set KOMEGA_SS_LIB")
    try:
        _ss = ctypes.CDLL(path, mode=ctypes.RTLD_GLOBAL)
    except OSError:
        found = None if lapack else ctypes.util.find_library("lapack")
        if not found:
            raise
        ctypes.CDLL(found, mode=ctypes.RTLD_GLOBAL)
        _ss = ctypes.CDLL(path, mode=ctypes.RTLD_GLOBAL)
    return _ss


_INT_MAX = 2 ** (8 * ctypes.sizeof(ctypes.c_int) - 1) - 1


def _p(a):
    return a.ctypes.data_as(ctypes.c_void_p)


def _i(v):
    return ctypes.byref(ctypes.c_int(int(v)))


class Solver:
    """Thin object wrapper of one solver family (``komega_<method>_*``).

    The library keeps its state in module variables which are shared by all
    four methods, so only one ``Solver`` (of any method) can be between
    ``init``/``restart`` and ``finalize`` at a time.  A second one raises
    `RuntimeError` instead of aborting inside the library.
    """

    _current = None     # the Solver between init/restart and finalize

    def __init__(self, method, lib=None):
        if method not in METHODS:
            raise ValueError("unknown method %r" % (method,))
        self.method = method
        self.spec = METHODS[method]
        self.lib = lib or _lib or load()
        self.iter = 0
        self.active = False

    def _f(self, name):
        f = getattr(self.lib, "komega_%s_%s" % (self.method, name))
        f.restype = None
        return f

    def _setup(self, ndim, nl, z, itermax, threshold):
        if Solver._current is not None:
            raise RuntimeError(
                "a %s solver is still active (finalize it first); the library "
                "can run only one solver at a time" % Solver._current.method)
        self.ndim, self.nl, self.itermax = int(ndim), int(nl), int(itermax)
        z = np.atleast_1d(np.asarray(z))
        # The library does not check its arguments: no shift, for example,
        # makes *_init read z(1) out of bounds.
        if z.ndim != 1 or z.size < 1:
            raise ValueError("z must be a non-empty one-dimensional array")
        if self.ndim < 0 or self.nl < 1 or self.itermax < 0:
            raise ValueError("need ndim >= 0, nl >= 1 and itermax >= 0")
        for v in (self.ndim, self.nl, self.itermax, z.size):
            if v > _INT_MAX:
                raise ValueError("%d does not fit in a C int" % v)
        if np.iscomplexobj(z) and not np.iscomplexobj(np.zeros(0, self.spec.z)):
            if np.any(z.imag != 0):
                raise ValueError("%s needs real shifts" % self.method)
            z = z.real
        self.z = np.ascontiguousarray(z, dtype=self.spec.z)
        self.nz = self.z.size
        self.threshold = ctypes.c_double(threshold)
        self.x = np.zeros((self.nl, self.nz), dtype=self.spec.vec, order="F")
        self._status = np.zeros(3, dtype=np.intc)

    def init(self, ndim, nl, z, itermax, threshold):
        self._setup(ndim, nl, z, itermax, threshold)
        self._f("init")(_i(ndim), _i(nl), _i(self.nz), _p(self.x), _p(self.z),
                        _i(itermax), ctypes.byref(self.threshold), None)
        self.iter = 0
        self.active = True
        Solver._current = self

    def restart(self, ndim, nl, z, itermax, threshold, saved):
        """Restart from ``saved`` (the ``restart`` field of a `Result`).

        ``saved["v2"]`` (and ``"v4"``) are overwritten by the library.
        Returns the status triple.  ``itermax`` is the total number of
        iterations; 0 only recomputes ``x``, and a positive value below
        ``saved["iter"]`` counts as "itermax reached".  `ValueError` is raised
        when ``saved`` does not fit ``ndim``, ``nl`` or the method; the library
        itself cannot check this and would read or write out of bounds.
        """
        s = self.spec
        iter_old = int(saved["iter"])
        if iter_old < 1:
            raise ValueError("restart data without iterations")
        alpha, beta, r_l_save = (np.asarray(saved[k])
                                 for k in ("alpha", "beta", "r_l_save"))
        if alpha.shape != (iter_old,) or beta.shape != (iter_old,):
            raise ValueError("alpha/beta do not have %d entries" % iter_old)
        if r_l_save.shape != (int(nl), iter_old):
            raise ValueError("restart data are for nl = %s, not nl = %d"
                             % (r_l_save.shape[:1], nl))
        cplx = np.iscomplexobj(np.zeros(0, s.vec))
        if (np.iscomplexobj(r_l_save) and not cplx) or \
                (np.iscomplexobj(alpha) and not np.iscomplexobj(np.zeros(0, s.coef))):
            raise ValueError("restart data are not from a %s run" % self.method)
        for key in ("v2", "v12") + (("v4", "v14") if s.shadow else ()):
            v = saved.get(key)
            if not isinstance(v, np.ndarray) or v.dtype != np.dtype(s.vec) \
                    or v.shape != (int(ndim),) or not v.flags.c_contiguous \
                    or not v.flags.writeable:
                raise ValueError("restart vector %r must be a writable %s array "
                                 "of length %d" % (key, np.dtype(s.vec), ndim))
        self._setup(ndim, nl, z, itermax, threshold)
        alpha = np.ascontiguousarray(alpha, dtype=s.coef)
        beta = np.ascontiguousarray(beta, dtype=s.coef)
        r_l_save = np.asfortranarray(r_l_save, dtype=s.vec)
        z_seed = np.array([saved["z_seed"]], dtype=s.z)
        args = [_i(ndim), _i(nl), _i(self.nz), _p(self.x), _p(self.z),
                _i(itermax), ctypes.byref(self.threshold), _p(self._status),
                _i(iter_old), _p(saved["v2"]), _p(saved["v12"])]
        if s.shadow:
            args += [_p(saved["v4"]), _p(saved["v14"])]
        args += [_p(alpha), _p(beta), _p(z_seed), _p(r_l_save), None]
        self._f("restart")(*args)
        self.iter = iter_old
        self.active = True
        Solver._current = self
        return tuple(int(v) for v in self._status)

    def update(self, v12, v2, r_l, v14=None, v4=None):
        """One iteration; ``v12 = H v2`` (and ``v14 = H^dagger v4``) on entry."""
        if self.spec.shadow:
            self._f("update")(_p(v12), _p(v2), _p(v14), _p(v4), _p(self.x),
                              _p(r_l), _p(self._status))
        else:
            self._f("update")(_p(v12), _p(v2), _p(self.x), _p(r_l),
                              _p(self._status))
        self.iter = abs(int(self._status[0]))
        return tuple(int(v) for v in self._status)

    def getresidual(self):
        res = np.zeros(self.nz, dtype=np.float64)
        self._f("getresidual")(_p(res))
        return res

    def getcoef(self):
        """Return (alpha, beta, z_seed, r_l_save); needs ``itermax > 0``."""
        if self.itermax <= 0:
            raise RuntimeError("getcoef needs itermax > 0")
        s, n = self.spec, max(self.iter, 1)
        alpha = np.zeros(n, dtype=s.coef)
        beta = np.zeros(n, dtype=s.coef)
        z_seed = np.zeros(1, dtype=s.z)
        r_l_save = np.zeros((self.nl, n), dtype=s.vec, order="F")
        self._f("getcoef")(_p(alpha), _p(beta), _p(z_seed), _p(r_l_save))
        k = self.iter
        return alpha[:k], beta[:k], z_seed[0], r_l_save[:, :k]

    def getvec(self):
        r_old = np.zeros(self.ndim, dtype=self.spec.vec)
        if self.spec.shadow:
            r_tilde_old = np.zeros(self.ndim, dtype=self.spec.vec)
            self._f("getvec")(_p(r_old), _p(r_tilde_old))
            return r_old, r_tilde_old
        self._f("getvec")(_p(r_old))
        return r_old, None

    def finalize(self):
        if self.active:
            self._f("finalize")()
            self.active = False
            Solver._current = None


def _matvec(H):
    return H if callable(H) else (lambda v: H @ v)


def _run(sol, H, Hdag, left, v2, v4, status):
    """Reverse-communication loop; returns the last status."""
    s = sol.spec
    mv = _matvec(H)
    mvh = _matvec(Hdag) if s.shadow else None
    v12 = np.zeros(sol.ndim, dtype=s.vec)
    v14 = np.zeros(sol.ndim, dtype=s.vec) if s.shadow else None
    r_l = np.zeros(sol.nl, dtype=s.vec)
    while status is None or status[0] >= 0:
        # projection of the residual onto the nl "left" vectors
        r_l[:] = v2[:sol.nl] if left is None else left.conj().T @ v2
        v12[:] = mv(v2)
        if s.shadow:
            v14[:] = mvh(v4)
        status = sol.update(v12, v2, r_l, v14, v4)
    return status


def _finish(sol, status, v2, v4, save):
    restart = None
    # after a breakdown or NaN/Inf (codes 2-5) the saved data are not usable
    if save and sol.itermax > 0 and sol.iter > 0 and status[1] in (0, 1):
        alpha, beta, z_seed, r_l_save = sol.getcoef()
        r_old, r_tilde_old = sol.getvec()
        restart = dict(iter=sol.iter, alpha=alpha.copy(), beta=beta.copy(),
                       z_seed=z_seed, r_l_save=r_l_save.copy(),
                       v2=v2.copy(), v12=r_old,
                       v4=None if v4 is None else v4.copy(), v14=r_tilde_old)
    res = Result(sol.x.copy(), status, sol.iter,
                 status[0] < 0 and status[1] == 0, sol.getresidual(), restart)
    sol.finalize()
    return res


def solve(method, H, b, z, nl=None, left=None, itermax=1000, threshold=1e-12,
          Hdag=None, restart=None, save=True, lib=None):
    """Solve ``(z_k I - H) x_k = b`` for all shifts ``z_k`` at once.

    H      : matrix (anything supporting ``H @ v``) or a callable ``v -> H v``.
    left   : optional (ndim, nl) array L; the result is ``L^dagger x_k``.
             Default: the first ``nl`` components of ``x_k`` (nl = ndim).
    Hdag   : ``H^dagger`` for "bicg" when H is a callable (default: computed
             from the matrix).
    restart: the ``restart`` field of an earlier, unconverged `Result`;
             ``itermax`` then counts the *additional* iterations.

    Returns `Result`; ``x`` has shape (nl, nz).
    """
    sol = Solver(method, lib)
    s = sol.spec
    b = np.asarray(b)
    ndim = b.size
    if left is not None:
        left = np.asarray(left).reshape(ndim, -1)
        nl = left.shape[1]
    if nl is None:
        # a restarted run keeps the projection size of the saved run
        nl = ndim if restart is None else np.asarray(restart["r_l_save"]).shape[0]
    if itermax <= 0:
        raise ValueError("itermax must be positive")
    if s.shadow and Hdag is None:
        if callable(H):
            raise ValueError("bicg with a callable H needs Hdag")
        Hdag = H.conj().T
    if restart is None:
        v2 = np.array(b, dtype=s.vec)
        v4 = v2.copy() if s.shadow else None  # rho = <b,b>, nonzero for b != 0
        sol.init(ndim, nl, z, itermax, threshold)
        status = None
    else:
        saved = {k: (v.copy() if isinstance(v, np.ndarray) else v)
                 for k, v in restart.items()}
        v2, v4 = saved["v2"], saved["v4"]
        status = sol.restart(ndim, nl, z, saved["iter"] + itermax, threshold,
                             saved)
    try:
        status = _run(sol, H, Hdag, left, v2, v4, status)
        return _finish(sol, status, v2, v4, save)
    finally:
        sol.finalize()


def recalc(method, restart, z, nl, threshold=1e-12, lib=None):
    """Recompute x at (possibly new) shifts ``z`` from saved coefficients.

    No matrix-vector product is done (``itermax = 0`` restart).  The same
    projection (``nl`` / ``left``) as in the original run is implied.
    New shifts need not converge using the saved iteration history. The
    residual estimates are absolute norms, not independently evaluated residuals.
    """
    sol = Solver(method, lib)
    saved = {k: (v.copy() if isinstance(v, np.ndarray) else v)
             for k, v in restart.items()}
    try:
        status = sol.restart(saved["v2"].size, nl, z, 0, threshold, saved)
        residual = sol.getresidual()
        # A positive iteration count with code 0 means that more iterations
        # are needed, even though recalc itself cannot perform them.
        converged = (status[0] < 0 and status[1] == 0
                     and np.all(np.isfinite(sol.x))
                     and np.all(np.isfinite(residual))
                     and np.all(residual < threshold))
        return Result(sol.x.copy(), status, sol.iter, bool(converged),
                      residual, None)
    finally:
        sol.finalize()


# ---------------------------------------------------------------------------
# Sakurai-Sugiura method (libkomega_ss)
# ---------------------------------------------------------------------------
SSResult = namedtuple("SSResult", "eig weight rank")

SS_STATUS_MESSAGE = {
    1: "invalid argument",
    2: "LAPACK failed or a result overflowed",
    3: "NaN or Inf in the input",
}


def _ss_int(name, v):
    if isinstance(v, bool) or int(v) != v or not 0 < int(v) <= _INT_MAX:
        raise ValueError("%s must be a positive integer that fits a C int" % name)
    return int(v)


def ss_points(nq, center, radius, lib=None):
    """Quadrature points ``center + radius exp(2 pi i (j + 1/2) / nq)``.

    Use them as the shifts ``z`` of `solve` ("bicg" or "cocg"); the projected
    solutions are the input of `ss_eig`.
    """
    lib = lib or _ss or load_ss()
    nq = _ss_int("nq", nq)
    z = np.zeros(nq, dtype=np.complex128)
    lib.komega_ss_points(_i(nq), ctypes.byref((ctypes.c_double * 2)(
        complex(center).real, complex(center).imag)),
        ctypes.byref(ctypes.c_double(radius)), _p(z))
    return z


def ss_eig(g, center, radius, nmom, tol=1e-12, lib=None):
    """Eigenvalues inside the circle and their weights (Sakurai-Sugiura).

    g      : ``g[a, b, j] = u_a^dagger (z_j - H)^-1 v_b`` at the points of
             `ss_points`, shape (nl, nl, nq); a 1-d array of length nq is
             taken as nl = 1. For the right-hand side ``v_b``,
             ``g[:, b, :]`` is ``solve(..., b=v_b, left=U).x``.
    nmom   : number of block moments (2 nmom <= nq); nl*nmom must exceed the
             number of eigenvalues in and around the circle.
    tol    : relative cut-off of the singular values of the Hankel matrix
             (of g with its rows and columns scaled by powers of two so that
             the non-zero elements are of the order one). Singular values at
             the rounding-error level, <= nl*nmom * (2*nmom+2) * eps *
             (largest element of the scaled g), are dropped whatever tol is:
             tol = 0 means that level. If all the moments are below it (e.g.
             g is a constant), the rank is 0 and there is no eigenvalue.

    Returns `SSResult` (eig, weight, rank): ``eig`` (neig,) sorted by the
    real part, ``weight`` (nl, nl, neig) -- or (neig,) for a 1-d ``g`` -- the
    residues of g (``<u_a|phi><phi|v_b>`` for a Hermitian H; the copies of a
    degenerate eigenvalue share its residue), and the numerical rank of the
    Hankel matrix (if it equals nl*nmom, increase nmom).

    The accuracy can fall quickly with the number of eigenvalues inside the
    circle per channel, without any error and with a rank below nl*nmom; in
    the experiments listed in the manual (remarks of komega_ss_eig) other
    nq, nmom and tol did not recover it. Use small circles or more channels
    with independent vectors (`solve_block` solves the right-hand sides
    together), and compare with the eigenvalues from a second circle of
    another center and radius (an indication, not a bound).
    """
    lib = lib or _ss or load_ss()
    g = np.asarray(g)
    scalar = g.ndim == 1
    if scalar:
        g = g.reshape(1, 1, -1)
    if g.ndim != 3 or g.shape[0] != g.shape[1]:
        raise ValueError("g must have the shape (nl, nl, nq) or (nq,)")
    nl, nq = _ss_int("nl", g.shape[0]), _ss_int("nq", g.shape[2])
    nmom = _ss_int("nmom", nmom)
    if nl * nmom > _INT_MAX or nl * nl * max(nq, nl * nmom) > _INT_MAX:
        raise ValueError("problem too large for C int")
    g = np.asfortranarray(g, dtype=np.complex128)
    n = nl * nmom
    eig = np.zeros(n, dtype=np.complex128)
    weight = np.zeros((nl, nl, n), dtype=np.complex128, order="F")
    neig = ctypes.c_int(0)
    status = (ctypes.c_int * 2)(0, 0)
    lib.komega_ss_eig(_i(nq), _i(nl), ctypes.byref((ctypes.c_double * 2)(
        complex(center).real, complex(center).imag)),
        ctypes.byref(ctypes.c_double(radius)), _p(g), _i(nmom),
        ctypes.byref(ctypes.c_double(tol)), ctypes.byref(neig), _p(eig),
        _p(weight), status)
    if status[0] != 0:
        err = ValueError if status[0] in (1, 3) else RuntimeError
        raise err("komega_ss_eig: " + SS_STATUS_MESSAGE.get(
            status[0], "status %d" % status[0]))
    w = weight[:, :, :neig.value].copy()
    return SSResult(eig[:neig.value].copy(), w[0, 0] if scalar else w,
                    int(status[1]))


SSDiagnosis = namedtuple("SSDiagnosis",
                         "eig weight member sv rank spread gap nchain")


def ss_diagnose(eig, weight, dist, tol=1e-6, lib=None):
    """Clusters of the poles of `ss_eig`, their summed residues and ranks.

    The copies of a degenerate eigenvalue returned by `ss_eig` share its
    residue; this routine sums the residues of the poles which lie together
    and gives the singular values and the numerical rank of each sum.

    eig, weight : ``eig`` (neig,) and ``weight`` (nl, nl, neig) of `ss_eig`
             (``weight`` of shape (neig,) is taken as nl = 1).
    dist   : two poles belong to the same cluster if their distance is not
             larger than ``dist``, or if a chain of such pairs joins them
             (in the units of H; dist >= 0).
    tol    : the rank of a cluster is the number of singular values of its
             summed residue above ``max(tol, nl * eps)`` times the largest
             one (0 <= tol < 1). ``dist`` and ``tol`` are separate: one
             decides what is summed, the other the rank of the sum.

    Returns `SSDiagnosis`:

    eig    : (ncl,) positions of the clusters: the pole of each cluster with
             the largest residue (Frobenius norm; the first among equal ones).
    weight : (nl, nl, ncl) summed residues (``U^dagger P_c V`` for a
             Hermitian H, ``P_c`` projecting onto the eigenspaces of the
             cluster); (ncl,) when ``weight`` was 1-d.
    member : (neig,) index of the cluster of each pole, counted from 0.
    sv     : (nl, ncl) singular values of the summed residues, largest
             first. They depend on the lengths of the vectors u_a and v_b.
    rank   : (ncl,) numerical ranks: the number of states of the cluster
             which the vectors see together. A lower bound of the
             degeneracy, never more than nl; a state to which the vectors
             are orthogonal is not counted.
    spread : (ncl,) largest distance between two poles of a cluster.
    gap    : (ncl,) smallest distance from a pole of the cluster to a pole
             of another one (``inf`` if there is no other cluster). ``dist``
             is a safe choice only if spread << dist << gap everywhere: two
             different eigenvalues closer than ``dist`` are summed as one.
    nchain : number of clusters whose spread exceeds ``dist`` (formed
             through a chain of poles).

    Needs a libkomega_ss later than that of release 3.0.0.
    """
    lib = lib or _ss or load_ss()
    try:
        func = lib.komega_ss_diagnose
    except AttributeError:
        raise RuntimeError("this libkomega_ss has no komega_ss_diagnose "
                           "(it was added after release 3.0.0)")
    eig = np.asarray(eig)
    weight = np.asarray(weight)
    scalar = weight.ndim == 1
    if scalar:
        weight = weight.reshape(1, 1, -1)
    if eig.ndim != 1 or weight.ndim != 3 or weight.shape[0] != weight.shape[1] \
       or weight.shape[2] != eig.size:
        raise ValueError("eig must have the shape (neig,) and weight "
                         "(nl, nl, neig) or (neig,)")
    nl, neig = _ss_int("nl", weight.shape[0]), int(eig.size)
    if neig > _INT_MAX or nl * nl * max(neig, 1) > _INT_MAX:
        raise ValueError("problem too large for C int")
    eig = np.ascontiguousarray(eig, dtype=np.complex128)
    weight = np.asfortranarray(weight, dtype=np.complex128)
    m = max(neig, 1)
    ceig = np.zeros(m, dtype=np.complex128)
    cweight = np.zeros((nl, nl, m), dtype=np.complex128, order="F")
    member = np.zeros(m, dtype=np.intc)
    sv = np.zeros((nl, m), dtype=np.float64, order="F")
    rank = np.zeros(m, dtype=np.intc)
    spread = np.zeros(m, dtype=np.float64)
    gap = np.zeros(m, dtype=np.float64)
    ncl = ctypes.c_int(0)
    status = (ctypes.c_int * 2)(0, 0)
    func(_i(nl), _i(neig), _p(eig), _p(weight),
         ctypes.byref(ctypes.c_double(dist)), ctypes.byref(ctypes.c_double(tol)),
         ctypes.byref(ncl), _p(ceig), _p(cweight), _p(member), _p(sv), _p(rank),
         _p(spread), _p(gap), status)
    if status[0] != 0:
        err = ValueError if status[0] in (1, 3) else RuntimeError
        raise err("komega_ss_diagnose: " + SS_STATUS_MESSAGE.get(
            status[0], "status %d" % status[0]))
    n = ncl.value
    g = gap[:n].copy()
    g[g >= np.finfo(np.float64).max] = np.inf
    w = cweight[:, :, :n].copy()
    return SSDiagnosis(ceig[:n].copy(), w[0, 0] if scalar else w,
                       member[:neig].astype(np.int64) - 1, sv[:, :n].copy(),
                       rank[:n].astype(np.int64), spread[:n].copy(), g,
                       int(status[1]))


# ---------------------------------------------------------------------------
# Kernel polynomial method (in libkomega)
# ---------------------------------------------------------------------------
#: names of the kernels of `kpm_dos` / `kpm_green`
KPM_KERNELS = {"none": 0, "jackson": 1, "lorentz": 2}

KPM_STATUS_MESSAGE = {
    1: "invalid argument",
    2: "an eigenvalue of H is outside [emin, emax] (or H is not Hermitian)",
    3: "NaN or Inf appeared (in the input, in a moment or in the result)",
    4: "wrong order of the calls (another set of moments is being computed)",
}


def _kpm_error(where, code):
    err = RuntimeError if code == 4 else ValueError
    return err("%s: %s" % (where, KPM_STATUS_MESSAGE.get(code, "status %d" % code)))


def kpm_moments(H, b, nmom, emin, emax, margin=0.01, left=None, lib=None):
    """Chebyshev moments ``mu[a, n] = <l_a| T_n(H~) |b>`` of a Hermitian H.

    ``H~ = (H - c) / a`` with ``a = (emax - emin) (1 + margin) / 2`` and
    ``c = (emax + emin) / 2``; all the eigenvalues of H must be in
    [emin, emax].

    H    : matrix (anything supporting ``H @ v``) or a callable ``v -> H v``.
    left : (ndim, nl) array of the vectors l_a. Default: l = b; the moments
           are then returned as a 1-d array (nmom,), and for an even nmom
           they are computed with nmom / 2 products instead of nmom - 1
           (two moments from each vector).

    Returns ``mu`` of shape (nl, nmom), or (nmom,) without ``left``. Raises
    ValueError when the norm of the Chebyshev vectors exceeds that of b (an
    eigenvalue is outside the interval), for invalid arguments and for NaN
    or Inf. The norm test only catches a divergence: an eigenvalue outside
    with a small weight in b can spoil the higher moments undetected, so
    the bounds are the caller's responsibility. ``b`` is not modified.
    """
    lib = lib or _lib or load()
    matvec = H if callable(H) else (lambda v: H @ v)
    b = np.asarray(b)
    ndim = b.size
    nmom = _ss_int("nmom", nmom)
    if ndim > _INT_MAX:
        raise ValueError("problem too large for C int")
    if left is None:
        nl, double = 1, nmom % 2 == 0
        lmat = None if double else b.reshape(ndim, 1).astype(np.complex128)
    else:
        lmat = np.asarray(left).reshape(ndim, -1).astype(np.complex128)
        nl, double = lmat.shape[1], False
    if nl < 1 or nl * nmom > _INT_MAX:
        raise ValueError("nl must be positive and nl * nmom must fit a C int")
    mu = np.zeros((nl, nmom), dtype=np.complex128, order="F")
    # komega_kpm_init divides v2 by a power of two; the moments are those of b
    v2 = np.array(b, dtype=np.complex128).reshape(ndim)
    v12 = np.zeros(ndim, dtype=np.complex128)
    v_l = np.zeros(nl, dtype=np.complex128)
    status = (ctypes.c_int * 3)(0, 0, 0)
    lib.komega_kpm_init(_i(ndim), _i(nl), _i(nmom),
                        ctypes.byref(ctypes.c_double(emin)),
                        ctypes.byref(ctypes.c_double(emax)),
                        ctypes.byref(ctypes.c_double(margin)),
                        _i(1 if double else 0), _p(v2), status, None)
    if status[0] < 0:
        raise _kpm_error("komega_kpm_init", status[1])
    try:
        for it in range(nmom):
            if not double:
                v_l[:] = lmat.conj().T @ v2
            if double or it < nmom - 1:       # the last product is not used
                v12[:] = np.asarray(matvec(v2)).reshape(ndim)
            lib.komega_kpm_update(_p(v12), _p(v2), _p(v_l), _p(mu), status)
            if status[0] < 0:
                break
    finally:
        lib.komega_kpm_finalize()
    if status[1] != 0:
        raise _kpm_error("komega_kpm_update", status[1])
    return mu[0].copy() if left is None else mu


def _kpm_reconstruct(fname, mu, emin, emax, x, xtype, kernel, kparam, margin, lib):
    lib = lib or _lib or load()
    mu = np.asarray(mu)
    scalar = mu.ndim == 1
    mu2 = np.asfortranarray(mu.reshape(1, -1) if scalar else mu, dtype=np.complex128)
    if mu2.ndim != 2 or mu2.shape[0] < 1 or mu2.shape[1] < 1:
        raise ValueError("mu must have the shape (nl, nmom) or (nmom,)")
    nl, nmom = mu2.shape
    if isinstance(kernel, str):
        if kernel.lower() not in KPM_KERNELS:
            raise ValueError("unknown kernel %r" % kernel)
        kernel = KPM_KERNELS[kernel.lower()]
    elif (isinstance(kernel, (bool, np.bool_))
          or not isinstance(kernel, (int, np.integer))
          or int(kernel) not in KPM_KERNELS.values()):
        # checked here: ctypes would wrap 2**32 to 0, i.e. to "no kernel"
        raise ValueError("kernel must be one of %s or 0, 1, 2 (got %r)"
                         % (sorted(KPM_KERNELS), kernel))
    kernel = int(kernel)
    x = np.ascontiguousarray(np.atleast_1d(x), dtype=xtype)
    nx = x.size
    if nl * max(nmom, nx, 1) > _INT_MAX:
        raise ValueError("problem too large for C int")
    out = np.zeros((nl, nx), dtype=np.complex128, order="F")
    status = ctypes.c_int(0)
    getattr(lib, fname)(_i(nl), _i(nmom), _p(mu2),
                        ctypes.byref(ctypes.c_double(emin)),
                        ctypes.byref(ctypes.c_double(emax)),
                        ctypes.byref(ctypes.c_double(margin)), _i(kernel),
                        ctypes.byref(ctypes.c_double(kparam)), _i(nx),
                        _p(x.reshape(nx)), _p(out), ctypes.byref(status))
    if status.value in (1, 3):
        raise _kpm_error(fname, status.value)
    return (out[0] if scalar else out), status.value


def kpm_dos(mu, emin, emax, e, kernel="jackson", kparam=4.0, margin=0.01, lib=None):
    """Spectral function ``<l_a| delta(e - H) |b>`` from the moments.

    The energy scale is ``a = (emax - emin) (1 + margin) / 2``; the scaled
    interval is ``(c - a, c + a)`` with ``c = (emax + emin) / 2``.

    mu     : result of `kpm_moments` ((nl, nmom) or (nmom,)).
    emin, emax, margin : must be those given to `kpm_moments` (the default
             of ``margin`` is the same, 0.01).
    e      : real energies. The result is 0 outside the scaled interval.
    kernel : name or number: "jackson" = 1 (non-negative, nearly Gaussian
             peaks of the standard deviation ``pi a / nmom`` at the center
             of the interval), "lorentz" = 2 (nearly Lorentzian peaks of the
             half width at half maximum ``kparam a / nmom`` at the center;
             ``kparam`` = lambda > 0) or "none" = 0 (truncated series,
             oscillating). Both widths shrink towards the ends of the
             interval, as ``sqrt(1 - x**2)`` with ``x = (e - c) / a``.
    kparam : lambda of the Lorentz kernel; ignored by the other kernels.

    Returns a complex array (nl, ne), or (ne,) for a 1-d ``mu``; it is real
    for l = b. Raises ValueError for invalid arguments (an unknown kernel,
    emin >= emax, margin < 0, a non-positive or non-finite ``kparam`` with
    the Lorentz kernel, a ``mu`` of another shape), for NaN or Inf in
    ``mu`` or ``e``, and when a result overflows.
    """
    return _kpm_reconstruct("komega_kpm_dos", mu, emin, emax, e, np.float64,
                            kernel, kparam, margin, lib)[0]


def kpm_green(mu, emin, emax, z, kernel="none", kparam=4.0, margin=0.01, lib=None):
    """Green's function ``<l_a| (z - H)^-1 |b>`` from the moments.

    mu : result of `kpm_moments` ((nl, nmom) or (nmom,)).
    emin, emax, margin : must be those given to `kpm_moments` (the default
        of ``margin`` is the same, 0.01); see `kpm_dos` for the scaled
        interval.
    z : complex. Away from [emin, emax] the series converges without a
        kernel. For a real z inside the scaled interval the retarded value
        (z + i0) is returned, and a kernel is needed as for `kpm_dos`.
        For a complex z the branch follows the sign of Im z, however small.
    kernel, kparam : as for `kpm_dos`; the default is no kernel.

    Returns a complex array (nl, nz), or (nz,) for a 1-d ``mu``. Raises
    ValueError in the cases of `kpm_dos` (with ``z`` for ``e``), and if z
    contains one of the two ends of the scaled interval, where the formula
    is singular.
    """
    out, status = _kpm_reconstruct("komega_kpm_green", mu, emin, emax, z,
                                   np.complex128, kernel, kparam, margin, lib)
    if status == 2:
        raise ValueError("komega_kpm_green: z contains an end of the scaled "
                         "interval, where the formula is singular")
    return out


# ---------------------------------------------------------------------------
# Krylov-subspace time evolution (libkomega_expm)
# ---------------------------------------------------------------------------
ExpmResult = namedtuple("ExpmResult",
                        "psi status finished done error nprod nstep")

EXPM_STATUS_MESSAGE = {
    0: "finished",
    1: "itermax products used; a part of the interval was done",
    2: "invalid argument",
    3: "no step within the tolerance in mmax dimensions",
    4: "the matrix is not Hermitian",
    5: "NaN or Inf appeared, or the result overflows",
    6: "LAPACK failed",
}

_expm = None


def load_expm(path=None, lapack=None):
    """Load libkomega_expm (time evolution) and return its handle.

    libkomega and BLAS are loaded through `load`; LAPACK as in `load_ss`.
    """
    global _expm
    if _lib is None:
        load()
    lapack = lapack or os.environ.get("KOMEGA_LAPACK")
    if lapack:
        ctypes.CDLL(lapack, mode=ctypes.RTLD_GLOBAL)
    path = path or os.environ.get("KOMEGA_EXPM_LIB")
    if not path and _lib_path:
        d, name = os.path.split(_lib_path)
        cand = os.path.join(d, name.replace("libkomega", "libkomega_expm", 1))
        if os.path.exists(cand):
            path = cand
    path = path or ctypes.util.find_library("komega_expm")
    if not path:
        raise OSError("libkomega_expm not found; set KOMEGA_EXPM_LIB")
    try:
        _expm = ctypes.CDLL(path, mode=ctypes.RTLD_GLOBAL)
    except OSError:
        found = None if lapack else ctypes.util.find_library("lapack")
        if not found:
            raise
        ctypes.CDLL(found, mode=ctypes.RTLD_GLOBAL)
        _expm = ctypes.CDLL(path, mode=ctypes.RTLD_GLOBAL)
    return _expm


def expm(H, psi, coef, tol=1e-10, mmax=30, itermax=10000, lib=None):
    """``exp(coef * H) psi`` for a Hermitian H by the Krylov-subspace method.

    H       : matrix (anything with ``H @ v``) or a function ``v -> H v``.
    psi     : vector (not modified).
    coef    : ``-1j * dt`` for the real-time evolution, ``-tau`` for the
              imaginary time; any complex number.
    tol     : tolerance for the estimated error relative to the norm of the
              result (rounding errors are not estimated).
    mmax    : largest dimension of the Krylov subspace (>= 2).
    itermax : largest number of products ``H v``.

    Returns `ExpmResult`: ``psi`` (the result; with ``status`` 1 and 3 - 6
    the vector at the part ``done`` of the interval, with 3 - 6 unless its
    norm overflows), ``status`` (see `EXPM_STATUS_MESSAGE`), ``finished``
    (status == 0), ``done`` (part of the interval covered), ``error`` (sum
    of the error estimates of the sub-steps), ``nprod`` (products used) and
    ``nstep`` (sub-steps). After status 1 (``itermax`` products used),
    ``expm(H, res.psi, (1 - res.done) * coef, ...)`` continues; if
    ``res.done`` is 0, ``itermax`` is too small for one sub-step.
    Invalid arguments raise ValueError.
    """
    lib = lib or _expm or load_expm()
    matvec = H if callable(H) else (lambda v: H @ v)
    psi0 = np.ascontiguousarray(psi, dtype=np.complex128)
    if psi0.ndim != 1:
        raise ValueError("psi must be a vector")
    ndim = psi0.size
    for name, v in (("mmax", mmax), ("itermax", itermax)):
        if isinstance(v, bool) or int(v) != v or not 0 < int(v) <= _INT_MAX:
            raise ValueError("%s must be a positive integer that fits a C int" % name)
    mmax, itermax = int(mmax), int(itermax)
    if mmax < 2 or mmax > (_INT_MAX - 16) // 2 or ndim > _INT_MAX:
        raise ValueError("mmax must be >= 2, and the sizes must fit a C int")
    n1 = max(ndim, 1)
    out = np.zeros(n1, dtype=np.complex128)
    out[:ndim] = psi0
    v = np.zeros(n1, dtype=np.complex128)
    hv = np.zeros(n1, dtype=np.complex128)
    basis = np.zeros(n1 * mmax, dtype=np.complex128)
    rwork = np.zeros(2 * mmax + 16, dtype=np.float64)
    iwork = (ctypes.c_int * 16)()
    status = (ctypes.c_int * 3)(0, 0, 0)
    est = (ctypes.c_double * 2)(0.0, 0.0)
    c = (ctypes.c_double * 2)(complex(coef).real, complex(coef).imag)
    lib.komega_expm_init(_i(ndim), _i(mmax), _i(itermax), ctypes.byref(c),
                         ctypes.byref(ctypes.c_double(tol)), _p(out), _p(v),
                         _p(basis), _p(rwork), iwork, status, est, None)
    while status[0] > 0:
        hv[:ndim] = np.asarray(matvec(v[:ndim].copy()), dtype=np.complex128)
        lib.komega_expm_update(_p(hv), _p(v), _p(out), _p(basis), _p(rwork),
                               iwork, status, est)
    if status[1] == 2:
        raise ValueError("komega_expm: invalid argument")
    return ExpmResult(out[:ndim].copy(), int(status[1]), status[1] == 0,
                      float(est[0]), float(est[1]), -int(status[0]),
                      int(status[2]))



# ---------------------------------------------------------------------------
# Shifted block BiCG method (libkomega_block)
# ---------------------------------------------------------------------------
BlockResult = namedtuple("BlockResult",
                         "x status iterations converged residual")
BlockDeflResult = namedtuple(
    "BlockDeflResult",
    "x status iterations converged residual residual_col width rank "
    "deflated restarts shadow_replaced last_change dropped products")

_block = None

BLOCK_STATUS_MESSAGE = {
    0: "converged",
    1: "not converged within itermax",
    2: "the Galerkin solution does not exist at this step for a shift",
    4: "W^dagger V is singular",
    5: "NaN or Inf",
    6: "a block is linearly dependent (with deflation: what was left out "
       "is above the threshold)",
    7: "invalid argument, no memory, or the solver is not initialized or busy",
}


def load_block(path=None, lapack=None):
    """Load libkomega_block (shifted block BiCG) and return its handle.

    The libraries are looked up as in `load_ss`.
    """
    global _block
    if _lib is None:
        load()
    lapack = lapack or os.environ.get("KOMEGA_LAPACK")
    if lapack:
        ctypes.CDLL(lapack, mode=ctypes.RTLD_GLOBAL)
    path = path or os.environ.get("KOMEGA_BLOCK_LIB")
    if not path and _lib_path:
        d, name = os.path.split(_lib_path)
        cand = os.path.join(d, name.replace("libkomega", "libkomega_block", 1))
        if os.path.exists(cand):
            path = cand
    path = path or ctypes.util.find_library("komega_block")
    if not path:
        raise OSError("libkomega_block not found; set KOMEGA_BLOCK_LIB")
    try:
        _block = ctypes.CDLL(path, mode=ctypes.RTLD_GLOBAL)
    except OSError:
        found = None if lapack else ctypes.util.find_library("lapack")
        if not found:
            raise
        ctypes.CDLL(found, mode=ctypes.RTLD_GLOBAL)
        _block = ctypes.CDLL(path, mode=ctypes.RTLD_GLOBAL)
    return _block


def _block_int(name, v, lowest):
    """v as an int in lowest..INT_MAX; ValueError otherwise (no wrap-around
    of a ctypes int, no bool, no fraction, no string, no NaN)."""
    try:
        ok = (not isinstance(v, (bool, np.bool_, str, bytes))
              and int(v) == v and lowest <= int(v) <= _INT_MAX)
    except (TypeError, ValueError, OverflowError):
        ok = False
    if not ok:
        raise ValueError("%s must be an integer in %d..%d (C int)"
                         % (name, lowest, _INT_MAX))
    return int(v)


def _block_real(name, v):
    """v as a float; ValueError for what is not a real number. The value
    itself (finite, not negative) is checked by the library: status 7."""
    try:
        ok = (not isinstance(v, (bool, np.bool_, str, bytes))
              and not np.iscomplexobj(v) and np.ndim(v) == 0)
        val = float(v) if ok else 0.0
    except (TypeError, ValueError, OverflowError):
        ok = False
    if not ok:
        raise ValueError("%s must be a real number" % name)
    return val


def solve_block(H, B, z, left=None, shadow=None, itermax=1000,
                threshold=1e-12, Hdag=None, lib=None, deflation=False,
                deftol=0.0):
    """Solve ``(z_k - H) X_k = B`` for a block ``B`` (ndim, nrhs) at all shifts.

    H, Hdag : matrices or callables acting on a block (ndim, nrhs);
              ``Hdag`` defaults to the conjugate transpose of a matrix ``H``.
    left    : (ndim, nl) projection vectors ``u_a``; default: ``B`` itself.
    shadow  : shadow block (ndim, nrhs); default: ``B``.
    threshold : the iteration stops when the Frobenius norm of the residual
              block, divided by that of ``B``, is not larger than it at
              all shifts.

    Returns `BlockResult`: ``x[a, b, k] = u_a^dagger (z_k - H)^-1 B[:, b]``
    (the input ``g`` of `ss_eig` when the shifts are those of `ss_points`),
    ``status`` (3 integers, see `BLOCK_STATUS_MESSAGE` for ``status[1]``),
    the number of iterations, ``converged`` and the relative residual norms.
    ``x`` has the layout of ``g`` only when ``nl == nrhs`` (as with
    ``left=None``). ``residual`` is None when the initialization failed
    (``iterations`` is then 0) and an array of NaN when the iteration ended
    with ``status[1] >= 2``; ``status[2]`` is a shift index counted from 1
    (0 if none).

    ``itermax`` must be an integer in 0..INT_MAX (0: no limit) and
    ``threshold`` a real number, ValueError otherwise; so are sizes which do
    not fit a C int.

    deflation : with True, columns of ``B`` which are linearly dependent (or
              zero) are allowed, and a block which loses rank during the
              iteration does not end it (``komega_bbicg_init_defl``). ``H``
              and ``Hdag`` are then called with blocks of fewer columns
              (ndim, m), m being the current width. The result is a
              `BlockDeflResult`: the fields of `BlockResult` (``residual``
              is given also with ``status[1] == 6``; ``residual``,
              ``residual_col`` and ``dropped`` are None when the
              initialization failed), and

              - ``residual_col[b, k]``: residual norm of the column b at the
                shift k, divided by the norm of that column;
              - ``width``, ``rank``: width of the last blocks, and after the
                compression of ``B``;
              - ``deflated``, ``restarts``: columns left out during the
                iterations, restarts from the new right block;
              - ``shadow_replaced``: the shadow block had another rank than
                ``B``, or was nearly orthogonal to a direction of it, and
                was replaced;
              - ``last_change``: iteration of the last change (0: none);
              - ``dropped[b]``: norm of what was dropped from the column b,
                divided by the norm of that column;
              - ``products``: number of columns multiplied by ``H`` (the
                same number by ``Hdag``).
    deftol  : a column of ``B`` is dropped when what is left of it after the
              orthogonalization against the columns kept before it is not
              larger than ``deftol`` times its norm (0 <= deftol < 1; the
              rounding level is used if it is smaller). Only with
              ``deflation=True``.
    """
    lib = lib or _block or load_block()
    itermax = _block_int("itermax", itermax, 0)
    threshold = _block_real("threshold", threshold)
    deftol = _block_real("deftol", deftol)
    if not deflation and deftol != 0.0:
        raise ValueError("deftol is used only with deflation=True")
    B = np.asarray(B)
    if B.ndim != 2:
        raise ValueError("B must have the shape (ndim, nrhs)")
    ndim, nrhs = B.shape
    left = B if left is None else np.asarray(left)
    if left.ndim != 2 or left.shape[0] != ndim:
        raise ValueError("left must have the shape (ndim, nl)")
    nl = left.shape[1]
    z = np.ascontiguousarray(np.atleast_1d(z), dtype=np.complex128)
    if z.ndim != 1:
        raise ValueError("z must be a list of shifts")
    nz = z.size
    for name, v in (("ndim", ndim), ("nrhs", nrhs), ("nl", nl), ("nz", nz)):
        _block_int(name, v, 1)
    if nl * nrhs * nz > _INT_MAX or nrhs * nrhs * nz > _INT_MAX:
        raise ValueError("problem too large for C int")
    if callable(H):
        mv = H
        if Hdag is None:
            raise ValueError("Hdag is needed when H is a callable")
        mvd = Hdag if callable(Hdag) else (lambda v, a=np.asarray(Hdag): a @ v)
    else:
        Hm = np.asarray(H)
        mv = lambda v: Hm @ v
        if Hdag is None:
            Hd = Hm.conj().T
            mvd = lambda v: Hd @ v
        else:
            mvd = Hdag if callable(Hdag) else (lambda v, a=np.asarray(Hdag): a @ v)
    Lh = np.asarray(left).conj().T
    v2 = np.asfortranarray(B, dtype=np.complex128).copy(order="F")
    v4 = np.asfortranarray(B if shadow is None else shadow,
                           dtype=np.complex128).copy(order="F")
    if v4.shape != v2.shape:
        raise ValueError("shadow must have the shape of B")
    v12 = np.zeros_like(v2, order="F")
    v14 = np.zeros_like(v2, order="F")
    x = np.zeros((nl, nrhs, nz), dtype=np.complex128, order="F")
    r_l = np.zeros((nl, nrhs), dtype=np.complex128, order="F")
    status = (ctypes.c_int * 3)()
    res = np.zeros(nz)
    if deflation:
        return _solve_block_defl(lib, mv, mvd, Lh, v2, v4, v12, v14, x, r_l,
                                 z, itermax, threshold, deftol)
    lib.komega_bbicg_init(_i(ndim), _i(nrhs), _i(nl), _i(nz), _p(x), _p(z),
                          _i(itermax), ctypes.byref(ctypes.c_double(threshold)),
                          _p(v2), _p(v4), status, None)
    if status[1] != 0:
        return BlockResult(x, tuple(status), 0, False, None)
    try:
        while True:
            v12[...] = mv(v2)
            v14[...] = mvd(v4)
            r_l[...] = Lh @ v2
            lib.komega_bbicg_update(_p(v12), _p(v2), _p(v14), _p(v4), _p(x),
                                    _p(r_l), status)
            if status[0] < 0:
                break
        if status[1] < 2:
            lib.komega_bbicg_getresidual(_p(res))
        else:
            res[:] = np.nan
        return BlockResult(x.copy(), tuple(status), abs(status[0]),
                           status[1] == 0, res)
    finally:
        lib.komega_bbicg_finalize()


def _solve_block_defl(lib, mv, mvd, Lh, v2, v4, v12, v14, x, r_l, z, itermax,
                      threshold, deftol):
    """The loop of `solve_block` with deflation: only the first m columns of
    the blocks are multiplied, m being the width before each update."""
    ndim, nrhs = v2.shape
    nl, nz = x.shape[0], x.shape[2]
    status = (ctypes.c_int * 3)()
    info = (ctypes.c_int * 6)()
    drop = np.zeros(nrhs)
    res = np.zeros(nz)
    rescol = np.zeros((nrhs, nz), order="F")
    lib.komega_bbicg_init_defl(
        _i(ndim), _i(nrhs), _i(nl), _i(nz), _p(x), _p(z), _i(itermax),
        ctypes.byref(ctypes.c_double(threshold)),
        ctypes.byref(ctypes.c_double(deftol)), _p(v2), _p(v4), status, None)
    if status[1] != 0:
        return BlockDeflResult(x, tuple(status), 0, False, None, None, 0, 0,
                               0, 0, False, 0, None, 0)
    products = 0
    try:
        while True:
            lib.komega_bbicg_getdefl(info, _p(drop))
            m = info[0]
            if m > 0:
                v12[:, :m] = mv(v2[:, :m])
                v14[:, :m] = mvd(v4[:, :m])
                r_l[:, :m] = Lh @ v2[:, :m]
            products += m
            lib.komega_bbicg_update(_p(v12), _p(v2), _p(v14), _p(v4), _p(x),
                                    _p(r_l), status)
            if status[0] < 0:
                break
        lib.komega_bbicg_getdefl(info, _p(drop))
        if status[1] in (0, 1, 6):
            lib.komega_bbicg_getresidual(_p(res))
            lib.komega_bbicg_getresidual_col(_p(rescol))
        else:
            res[:] = np.nan
            rescol[:] = np.nan
        return BlockDeflResult(x.copy(), tuple(status), abs(status[0]),
                               status[1] == 0, res, rescol, info[0], info[1],
                               info[2], info[3], bool(info[4]), info[5],
                               drop, products)
    finally:
        lib.komega_bbicg_finalize()


# ---------------------------------------------------------------------------
# Green's functions on a solver object of the library (EXPERIMENTAL)
# ---------------------------------------------------------------------------
GREEN_STATUS_MESSAGE = {
    0: "converged",
    1: "not converged within itermax",
    2: "alpha becomes infinity",
    3: "pi of an unconverged shift becomes zero",
    4: "residual and shadow residual are orthogonal",
    5: "NaN or Inf appeared",
}

#: x[a, k] (shape (nl, nz), complex128, Fortran order); converged; code (key of
#: GREEN_STATUS_MESSAGE); message; iterations; residual[k] (2-norm of the
#: residual vector of shift k; None when no residual exists); status (the
#: triple of the last iteration, or None without iterations)
GreenResult = namedtuple(
    "GreenResult", "x converged code message iterations residual status")


class KomegaError(RuntimeError):
    """An error reported by the library, or a library that can not be used."""


class NotConverged(KomegaError):
    """`green` stopped without convergence; ``result`` is the `GreenResult`."""

    def __init__(self, result):
        KomegaError.__init__(
            self, "komega.green: %s after %d iterations (strict=False returns "
            "the unconverged result)" % (result.message, result.iterations))
        self.result = result


_OBJECT_SYMBOLS = ("komega_bicg_solver_create", "komega_bicg_solver_step",
                   "komega_bicg_solver_getresidual", "komega_bicg_solver_getstate",
                   "komega_bicg_solver_destroy")


def has_solver_objects(lib=None):
    """Does the loaded libkomega have the solver objects `green` needs?

    They were added after release 3.0.0; the library has no version number
    that could be asked for, so the routines themselves are looked up.
    """
    lib = lib or _lib or load()
    return all(hasattr(lib, name) for name in _OBJECT_SYMBOLS)


def library_info():
    """A dict: version of this module, path of the libkomega in use, whether
    it has the solver objects, and the versions of Python and NumPy."""
    lib = _lib or load()
    return {"module": __version__,
            "libkomega": _lib_path,
            "solver_objects": has_solver_objects(lib),
            "python": sys.version.split()[0],
            "numpy": np.__version__}


def _objects(lib):
    """Set the prototypes of the object routines (once for each library)."""
    if getattr(lib, "_komega_objects_ready", False):
        return lib
    if not has_solver_objects(lib):
        raise KomegaError(
            "the library %s has no solver objects (komega_bicg_solver_*): it "
            "is release 3.0.0 or older, and komega.green needs a newer one "
            "(set KOMEGA_LIB)" % (getattr(lib, "_name", None) or _lib_path))
    vp, ci = ctypes.c_void_p, ctypes.c_int
    lib.komega_bicg_solver_create.restype = ci
    lib.komega_bicg_solver_create.argtypes = [
        ctypes.POINTER(vp), ctypes.c_int64, ci, ci, vp, vp, ci,
        ctypes.c_double, vp]
    lib.komega_bicg_solver_step.restype = None
    lib.komega_bicg_solver_step.argtypes = [vp] * 8
    lib.komega_bicg_solver_getresidual.restype = ci
    lib.komega_bicg_solver_getresidual.argtypes = [vp, vp]
    lib.komega_bicg_solver_getstate.restype = ci
    lib.komega_bicg_solver_getstate.argtypes = [vp, vp, vp]
    lib.komega_bicg_solver_destroy.restype = None
    lib.komega_bicg_solver_destroy.argtypes = [ctypes.POINTER(vp)]
    lib._komega_objects_ready = True
    return lib


class BiCGObject:
    """One shifted BiCG solve on an object of the library (EXPERIMENTAL).

    Unlike `Solver`, any number of these can exist at the same time, also
    inside a product of another solve. Use it as a context manager, or call
    `close`; an object that is only dropped is released when Python collects
    it. Not for use by two threads at once; serial only (no communicator).

    ::

        with komega.BiCGObject(ndim, nl, z) as s:
            v2 = rhs.astype(complex); v4 = v2.copy()
            while True:
                r_l = L.conj().T @ v2
                status = s.step(H @ v2, v2, Hdag @ v4, v4, r_l)
                if status[0] < 0:
                    break
            x = s.x.copy()

    ``x`` (shape (nl, nz), complex128, Fortran order) belongs to the object
    and is updated by every `step`. ``itermax = 0`` (default) keeps no
    history of the iterations and sets no limit.
    """

    def __init__(self, ndim, nl, z, itermax=0, threshold=1e-12, lib=None):
        self._handle = ctypes.c_void_p(None)
        self.lib = _objects(lib or _lib or load())
        ndim, nl, itermax = (operator_index(v, n) for v, n in
                             ((ndim, "ndim"), (nl, "nl"), (itermax, "itermax")))
        z = np.array(z, dtype=np.complex128, ndmin=1)   # a copy
        if z.ndim != 1 or z.size < 1:
            raise ValueError("z must be a non-empty one-dimensional array")
        if not np.all(np.isfinite(z)):
            raise ValueError("z contains NaN or Inf")
        if ndim < 1 or nl < 1 or nl > ndim or itermax < 0:
            raise ValueError("need ndim >= 1, 1 <= nl <= ndim and itermax >= 0")
        threshold = float(threshold)
        if not (np.isfinite(threshold) and threshold > 0.0):
            raise ValueError("threshold must be positive and finite")
        if ndim > _INT_MAX or nl * z.size > _INT_MAX or nl * itermax > _INT_MAX:
            raise ValueError("ndim, nl * nz and nl * itermax must fit in a C int")
        self.ndim, self.nl, self.nz, self.itermax = ndim, nl, z.size, itermax
        self.z = z
        self.x = np.zeros((nl, z.size), dtype=np.complex128, order="F")
        self._status = np.zeros(3, dtype=np.intc)
        self.status = None
        info = self.lib.komega_bicg_solver_create(
            ctypes.byref(self._handle), ndim, nl, z.size, _p(self.x), _p(z),
            itermax, threshold, None)
        if info != 0:
            self._handle = ctypes.c_void_p(None)
            if info == -2:
                raise MemoryError("komega_bicg_solver_create: allocation failed")
            raise KomegaError(
                "komega_bicg_solver_create refused the arguments (%d); a "
                "library built with MPI can not be used from a process in "
                "which MPI is initialized" % info)

    @property
    def closed(self):
        return not self._handle

    def _vec(self, v, n, name):
        if not isinstance(v, np.ndarray) or v.dtype != np.complex128 \
                or v.shape != (n,) or not v.flags.c_contiguous:
            raise ValueError("%s must be a contiguous complex128 array of "
                             "length %d" % (name, n))
        return v

    def step(self, v12, v2, v14, v4, r_l):
        """One iteration: ``v12 = H v2`` and ``v14 = H^dagger v4`` on entry.

        ``v2`` and ``v4`` (writable) hold the next vectors to multiply on
        return, ``v12`` and ``v14`` are overwritten as well; ``r_l`` (length
        nl) is the projection of ``v2`` as it was on entry. Returns the status
        triple; after a stop (``status[0] < 0``) further calls change nothing.
        """
        if self.closed:
            raise KomegaError("the solver object is closed")
        for v, name in ((v12, "v12"), (v2, "v2"), (v14, "v14"), (v4, "v4")):
            if not self._vec(v, self.ndim, name).flags.writeable:
                raise ValueError("%s must be writable" % name)
        self._vec(r_l, self.nl, "r_l")
        self.lib.komega_bicg_solver_step(
            self._handle, _p(v12), _p(v2), _p(v14), _p(v4), _p(self.x),
            _p(r_l), _p(self._status))
        self.status = tuple(int(v) for v in self._status)
        return self.status

    def residual(self):
        """2-norms of the residual vectors of the shifts, or None if the
        library has none (no iteration yet, or one that failed at once)."""
        if self.closed:
            raise KomegaError("the solver object is closed")
        res = np.zeros(self.nz, dtype=np.float64)
        info = self.lib.komega_bicg_solver_getresidual(self._handle, _p(res))
        if info != 0 or not np.all(res < np.finfo(np.float64).max):
            return None
        return res

    @property
    def iterations(self):
        """Number of iterations done (0 for a closed object)."""
        if self.closed:
            return 0
        it = ctypes.c_int(0)
        st = (ctypes.c_int * 3)()
        self.lib.komega_bicg_solver_getstate(self._handle, ctypes.byref(it), st)
        return int(it.value)

    def close(self):
        """Release the object in the library; harmless when repeated."""
        if getattr(self, "_handle", None):
            self.lib.komega_bicg_solver_destroy(ctypes.byref(self._handle))
            self._handle = ctypes.c_void_p(None)

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()
        return False

    def __del__(self):
        try:
            self.close()
        except Exception:       # interpreter shutdown
            pass


def operator_index(v, name):
    """``v`` as a Python int; `TypeError` for anything that is not an integer."""
    try:
        return int(v.__index__())
    except AttributeError:
        raise TypeError("%s must be an integer" % name) from None


def _operator(H, ndim, name):
    """``v -> H v`` with the result checked, for a matrix or a function."""
    if callable(H):
        f = H
    else:
        shape = getattr(H, "shape", None)
        if shape is None or tuple(shape) != (ndim, ndim):
            raise ValueError("%s must be a function or have the shape (%d, %d)"
                             % (name, ndim, ndim))
        f = lambda v: H @ v

    def apply(v, out):
        hv = np.asarray(f(v))
        if hv.shape != (ndim,):
            raise ValueError("%s returned an array of shape %s instead of (%d,)"
                             % (name, hv.shape, ndim))
        out[:] = hv
    return apply


def green(H, rhs, z, left=None, nl=None, Hdag=None, hermitian=False,
          itermax=1000, threshold=1e-12, strict=True, lib=None):
    """``x[a, k] = <l_a| (z_k - H)^-1 |rhs>`` for all the shifts ``z_k`` at once.

    EXPERIMENTAL: names and arguments may change before the next release.
    Shifted BiCG method on an object of the library: serial, and reentrant
    (it can be called while other solves are in progress, also from inside
    ``H``).

    H         : matrix of shape (ndim, ndim) -- anything with ``H @ v``, for
                example a numpy array or a scipy sparse matrix -- or a
                function ``v -> H v``. ``v`` is a complex128 array of length
                ndim owned by `green`: it must not be changed or kept; the
                result is copied.
    rhs       : right-hand side, length ndim (copied, converted to complex128).
    z         : the shifts, real or complex, one-dimensional (copied).
    left      : array (ndim, nl), or (ndim,) for nl = 1; its columns are the
                vectors ``l_a``. Default: ``nl`` unit vectors, i.e. the first
                ``nl`` components of the solutions (``nl = ndim``: the whole
                solutions).
    Hdag      : ``H^dagger`` as a matrix or a function. Needed when ``H`` is
                a function, unless ``hermitian=True`` (then ``H`` is used for
                both products). For a matrix the default is ``H.conj().T``.
    itermax   : maximum number of iterations (>= 1); each one costs one
                product with ``H`` and one with ``H^dagger``.
    threshold : the iteration stops when the 2-norm of the residual vector of
                every shift is below it (absolute, not relative to ``rhs``).
    strict    : True (default): anything but convergence raises
                `NotConverged`, which carries the result; False: the result
                is returned and ``converged`` / ``code`` have to be looked at.

    Returns `GreenResult`. ``x`` is a new complex128 array of shape
    ``(nl, nz)`` in Fortran order -- first index: projection, second: shift --
    that belongs to the caller; ``residual[k]`` is the 2-norm of the residual
    vector of shift ``k``.

    Raises `ValueError` / `TypeError` for arguments that do not fit (shapes,
    NaN or Inf in ``rhs``, ``z`` or ``left``), `KomegaError` when the library
    can not be used, and whatever ``H`` or ``Hdag`` raise. In every case the
    object in the library is released and the library can be used again.
    A NaN or Inf returned by ``H`` or ``Hdag`` ends the calculation with
    code 5 before that iteration is done: ``x``, ``iterations``, ``residual``
    and ``status`` are those of the iterations before (``residual`` and
    ``status`` are None without one). Code 5 from the library itself (an
    overflow inside an iteration) can leave NaN or Inf in ``x``.
    """
    rhs = np.asarray(rhs)
    if rhs.ndim != 1 or rhs.size < 1:
        raise ValueError("rhs must be a non-empty one-dimensional array")
    ndim = rhs.size
    v2 = np.array(rhs, dtype=np.complex128)          # a copy
    if not np.all(np.isfinite(v2)):
        raise ValueError("rhs contains NaN or Inf")
    itermax = operator_index(itermax, "itermax")
    if itermax < 1:
        raise ValueError("itermax must be positive")
    Lh = None
    if left is not None:
        left = np.asarray(left)
        if left.ndim == 1:
            left = left.reshape(-1, 1)
        if left.ndim != 2 or left.shape[0] != ndim or left.shape[1] < 1:
            raise ValueError("left must have the shape (%d, nl)" % ndim)
        if nl is not None and operator_index(nl, "nl") != left.shape[1]:
            raise ValueError("nl does not agree with left")
        if not np.all(np.isfinite(left)):
            raise ValueError("left contains NaN or Inf")
        nl = left.shape[1]
        Lh = np.ascontiguousarray(left.conj().T, dtype=np.complex128)  # a copy
    elif nl is None:
        nl = ndim
    mv = _operator(H, ndim, "H")
    if hermitian:
        if Hdag is not None:
            raise ValueError("give Hdag or hermitian=True, not both")
        mvh = mv
    elif Hdag is not None:
        mvh = _operator(Hdag, ndim, "Hdag")
    elif callable(H):
        raise ValueError("a function H needs Hdag (or hermitian=True)")
    else:
        mvh = _operator(H.conj().T, ndim, "Hdag")

    with BiCGObject(ndim, nl, z, 0, threshold, lib) as s:
        if not np.any(v2):
            # the solution of a zero right-hand side is zero
            return GreenResult(s.x.copy(order="F"), True, 0,
                               GREEN_STATUS_MESSAGE[0], 0, np.zeros(s.nz), None)
        v4 = v2.copy()
        v12 = np.zeros(ndim, dtype=np.complex128)
        v14 = np.zeros(ndim, dtype=np.complex128)
        r_l = np.zeros(nl, dtype=np.complex128)
        status = None
        # the object has no limit of its own (itermax = 0 keeps no history):
        # leaving the loop without a stop of the library is "itermax reached"
        code = 1
        for _ in range(itermax):
            r_l[:] = v2[:nl] if Lh is None else Lh @ v2
            mv(v2, v12)
            mvh(v4, v14)
            # The library looks at the reduced scalars only, and at the
            # shadow residual only when it stops: a NaN or Inf in a product
            # is caught here, before it reaches x.
            if not (np.all(np.isfinite(v12)) and np.all(np.isfinite(v14))):
                code = 5
                break
            status = s.step(v12, v2, v14, v4, r_l)
            if status[0] < 0:
                code = status[1]
                break
        res = GreenResult(s.x.copy(order="F"), code == 0, code,
                          GREEN_STATUS_MESSAGE.get(code, "code %d" % code),
                          s.iterations, s.residual(), status)
    if strict and not res.converged:
        raise NotConverged(res)
    return res


def _selftest():
    """Print what is found and compare one small solve with numpy."""
    info = library_info()
    for key in ("module", "libkomega", "solver_objects", "python", "numpy"):
        print("%-15s %s" % (key, info[key]))
    n = 12
    H = np.diag(np.arange(1.0, n + 1)) + 0.3 * np.eye(n, k=1) - 0.2j * np.eye(n, k=-1)
    rhs = np.ones(n)
    z = np.array([0.4 + 0.3j, 5.5 - 0.2j, -1.0])
    ref = np.stack([np.linalg.solve(zk * np.eye(n) - H, rhs) for zk in z], axis=1)
    if info["solver_objects"]:
        err = np.abs(green(H, rhs, z).x - ref).max()
        name = "green"
    else:
        err = np.abs(solve("bicg", H, rhs, z).x - ref).max()
        name = "solve (this library has no solver objects: no komega.green)"
    print("%-15s max |x - numpy.linalg.solve| = %.1e" % (name, err))
    if not err < 1e-9:
        print("FAILED")
        return 1
    print("OK")
    return 0


if __name__ == "__main__":
    sys.exit(_selftest())
