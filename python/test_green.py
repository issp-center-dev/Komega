"""Tests of komega.green and komega.BiCGObject (solver objects of libkomega)
against dense direct solves.

Run from anywhere (needs numpy and a built shared libkomega)::

    python3 python/test_green.py -v

See komega.py for the KOMEGA_LIB / KOMEGA_BLAS environment variables.
All matrices are generated from fixed seeds, so the runs are reproducible.
"""
import ctypes
import ctypes.util
import os
import resource
import subprocess
import sys
import unittest

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import komega  # noqa: E402

NDIM = 30
TOL = 1e-9
Z = np.array([-0.5 + 0.3j, 0.8 + 0.2j, 1.2 + 0.5j, 2.5 + 0.1j, 1.0 - 0.4j, -2.0])


def system(seed=3, n=NDIM, hermitian=False):
    """(H, rhs): eigenvalues of the Hermitian part in [0.5, 2]."""
    rng = np.random.default_rng(seed)
    q = np.linalg.qr(rng.standard_normal((n, n))
                     + 1j * rng.standard_normal((n, n)))[0]
    h = (q * np.linspace(0.5, 2.0, n)) @ q.conj().T
    if not hermitian:
        h = h + 0.05 * (rng.standard_normal((n, n))
                        + 1j * rng.standard_normal((n, n)))
    return h, rng.standard_normal(n) + 1j * rng.standard_normal(n)


def reference(H, rhs, z, left=None):
    """Dense result, shape (nl, nz)."""
    n = rhs.size
    x = np.stack([np.linalg.solve(zk * np.eye(n) - H, rhs) for zk in z], axis=1)
    return x if left is None else left.conj().T @ x


class Counter:
    """Counts the objects created and destroyed in the library."""

    def __enter__(self):
        self.lib = komega._objects(komega._lib or komega.load())
        self.create = self.lib.komega_bicg_solver_create
        self.destroy = self.lib.komega_bicg_solver_destroy
        self.created = self.destroyed = 0

        def create(*args):
            info = self.create(*args)
            self.created += info == 0
            return info

        def destroy(handle):
            self.destroyed += 1
            return self.destroy(handle)

        self.lib.komega_bicg_solver_create = create
        self.lib.komega_bicg_solver_destroy = destroy
        return self

    def __exit__(self, *exc):
        self.lib.komega_bicg_solver_create = self.create
        self.lib.komega_bicg_solver_destroy = self.destroy
        return False


class GreenCase(unittest.TestCase):
    pass


class TestGreen(GreenCase):

    def test_whole_solutions(self):
        H, rhs = system()
        res = komega.green(H, rhs, Z)
        self.assertTrue(res.converged)
        self.assertEqual((res.code, res.message), (0, "converged"))
        self.assertEqual(res.x.shape, (NDIM, Z.size))
        self.assertLess(np.abs(res.x - reference(H, rhs, Z)).max(), TOL)
        self.assertEqual(res.residual.shape, (Z.size,))
        self.assertLess(res.residual.max(), 1e-12)
        self.assertEqual(res.status[1], 0)
        self.assertEqual(res.iterations, abs(res.status[0]))

    def test_several_projections_and_frequencies(self):
        H, rhs = system(seed=5)
        rng = np.random.default_rng(11)
        for nl in (1, 2, 5):
            left = rng.standard_normal((NDIM, nl)) + 1j * rng.standard_normal((NDIM, nl))
            res = komega.green(H, rhs, Z, left=left)
            self.assertEqual(res.x.shape, (nl, Z.size))
            self.assertLess(np.abs(res.x - reference(H, rhs, Z, left)).max(), TOL,
                            "nl = %d" % nl)
        # a one-dimensional left is one projection; rhs itself: <rhs|G|rhs>
        res = komega.green(H, rhs, Z, left=rhs)
        self.assertEqual(res.x.shape, (1, Z.size))
        self.assertLess(np.abs(res.x - reference(H, rhs, Z, rhs[:, None])).max(), TOL)

    def test_first_components(self):
        H, rhs = system(seed=6)
        res = komega.green(H, rhs, Z, nl=4)
        self.assertLess(np.abs(res.x - reference(H, rhs, Z)[:4]).max(), TOL)

    def test_functions(self):
        H, rhs = system(seed=7)
        calls = [0, 0]

        def mv(v):
            calls[0] += 1
            return H @ v

        def mvh(v):
            calls[1] += 1
            return H.conj().T @ v

        res = komega.green(mv, rhs, Z, Hdag=mvh, nl=3)
        self.assertLess(np.abs(res.x - reference(H, rhs, Z)[:3]).max(), TOL)
        # one product of each kind in every iteration, and no other
        self.assertEqual(calls, [res.iterations, res.iterations])
        # a function and a matrix can be mixed
        res2 = komega.green(mv, rhs, Z, Hdag=H.conj().T, nl=3)
        self.assertTrue(np.array_equal(res.x, res2.x))

    def test_hermitian_function(self):
        H, rhs = system(seed=8, hermitian=True)
        res = komega.green(lambda v: H @ v, rhs, Z, hermitian=True, nl=2)
        self.assertLess(np.abs(res.x - reference(H, rhs, Z)[:2]).max(), TOL)

    def test_real_input_and_lists(self):
        rng = np.random.default_rng(2)
        H = np.diag(np.linspace(1.0, 3.0, 8)) + 0.1 * rng.standard_normal((8, 8))
        rhs = [1.0, 2, 0, 0, 0, 0, 0, 1]
        z = [0.5, -1.0, 2.2 + 0.3j]
        res = komega.green(H, rhs, z)
        self.assertEqual(res.x.dtype, np.complex128)
        self.assertLess(np.abs(res.x - reference(H, np.array(rhs, float),
                                                 np.array(z))).max(), TOL)

    def test_type_layout_and_copies(self):
        H, rhs = system(seed=9)
        left = np.eye(NDIM)[:, [3, 0]].astype(complex)
        z = Z.copy()
        keep = [a.copy() for a in (H, rhs, z, left)]
        res = komega.green(H, rhs, z, left=left)
        for a, b in zip((H, rhs, z, left), keep):
            self.assertTrue(np.array_equal(a, b), "an input was changed")
        x = res.x
        self.assertEqual(x.dtype, np.complex128)
        self.assertTrue(x.flags.f_contiguous and x.flags.owndata and x.flags.writeable)
        # first index: projection, second: shift
        ref = reference(H, rhs, Z)
        self.assertLess(abs(x[0, 2] - ref[3, 2]), TOL)
        self.assertLess(abs(x[1, 4] - ref[0, 4]), TOL)
        # the result does not alias the arguments of a later call
        before = x.copy()
        komega.green(H, 2 * rhs, z, left=left)
        self.assertTrue(np.array_equal(x, before))

    def test_zero_right_hand_side(self):
        H, _ = system()
        calls = []

        def mv(v):
            calls.append(1)
            return H @ v

        for h, kw in ((H, {}), (mv, dict(hermitian=True))):
            res = komega.green(h, np.zeros(NDIM), Z, nl=2, **kw)
            self.assertTrue(res.converged)
            self.assertEqual(res.iterations, 0)
            self.assertIsNone(res.status)
            self.assertFalse(np.any(res.x))
            self.assertFalse(np.any(res.residual))
            self.assertEqual(res.x.shape, (2, Z.size))
        self.assertEqual(calls, [])         # no product at all

    def test_matrix_like_object(self):
        """Anything with shape, ``@`` and ``conj().T`` is a matrix."""
        H, rhs = system(seed=12)

        class Op:
            def __init__(self, a):
                self.a, self.shape = a, a.shape

            def __matmul__(self, v):
                return self.a @ v

            def conj(self):
                return Op(self.a.conj())

            @property
            def T(self):
                return Op(self.a.T)

        res = komega.green(Op(H), rhs, Z, nl=3)
        self.assertLess(np.abs(res.x - reference(H, rhs, Z)[:3]).max(), TOL)

    def test_threshold_is_respected(self):
        H, rhs = system(seed=4)
        loose = komega.green(H, rhs, Z, threshold=1e-3)
        tight = komega.green(H, rhs, Z, threshold=1e-13)
        self.assertLess(loose.iterations, tight.iterations)
        self.assertLess(loose.residual.max(), 1e-3)
        self.assertLess(tight.residual.max(), 1e-13)


class TestArguments(GreenCase):

    def setUp(self):
        self.H, self.rhs = system()

    def bad(self, *args, **kw):
        exc = kw.pop("exc", ValueError)
        with Counter() as c:
            with self.assertRaises(exc):
                komega.green(*args, **kw)
        self.assertEqual(c.created, c.destroyed)
        # the library is usable afterwards
        self.assertTrue(komega.green(self.H, self.rhs, Z, nl=1).converged)

    def test_shapes(self):
        H, rhs = self.H, self.rhs
        self.bad(H, rhs.reshape(5, 6), Z)
        self.bad(H, np.zeros(0), Z)
        self.bad(H[:, :-1], rhs, Z)
        self.bad(H[:-1, :-1], rhs, Z)
        self.bad(H, rhs, np.zeros((2, 2)))
        self.bad(H, rhs, np.zeros(0))
        self.bad(H, rhs, Z, left=np.ones((NDIM - 1, 2)))
        self.bad(H, rhs, Z, left=np.ones((NDIM, 2, 2)))
        self.bad(H, rhs, Z, left=np.ones((NDIM, 0)))
        self.bad(H, rhs, Z, left=np.ones((NDIM, 2)), nl=3)
        self.bad(H, rhs, Z, nl=0)
        self.bad(H, rhs, Z, nl=NDIM + 1)
        self.bad(H, rhs, Z, Hdag=H[:-1, :-1])
        self.bad("not a matrix", rhs, Z)

    def test_other_arguments(self):
        H, rhs = self.H, self.rhs
        self.bad(H, rhs, Z, itermax=0)
        self.bad(H, rhs, Z, itermax=2.5, exc=TypeError)
        self.bad(H, rhs, Z, nl=1.0, exc=TypeError)
        self.bad(H, rhs, Z, threshold=0.0)
        self.bad(H, rhs, Z, threshold=float("nan"))
        self.bad(lambda v: H @ v, rhs, Z)               # no Hdag
        self.bad(H, rhs, Z, Hdag=H.conj().T, hermitian=True)

    def test_function_returning_a_wrong_shape(self):
        H, rhs = self.H, self.rhs
        self.bad(lambda v: (H @ v)[:-1], rhs, Z, hermitian=True)
        self.bad(lambda v: 0.0, rhs, Z, hermitian=True)    # would broadcast
        self.bad(lambda v: (H @ v)[:, None], rhs, Z, hermitian=True)
        self.bad(H, rhs, Z, Hdag=lambda v: np.zeros(NDIM + 1))

    def test_non_finite_input(self):
        H, rhs = self.H, self.rhs
        for bad in (np.nan, np.inf):
            r = rhs.copy()
            r[3] = bad
            self.bad(H, r, Z)
            z = Z.copy()
            z[1] = bad
            self.bad(H, rhs, z)
            left = np.ones((NDIM, 2))
            left[2, 1] = bad
            self.bad(H, rhs, Z, left=left)


class TestFailures(GreenCase):

    def test_exception_in_a_function(self):
        H, rhs = system()

        class Boom(Exception):
            pass

        for which in (0, 1):            # H, then Hdag
            for when in (1, 4):         # first call, a later one
                n = [0]

                def f(v, which=which, when=when, n=n):
                    n[0] += 1
                    if n[0] == when:
                        raise Boom("call %d" % when)
                    return (H if which == 0 else H.conj().T) @ v

                args = (f, rhs, Z) if which == 0 else (H, rhs, Z)
                kw = dict(Hdag=H.conj().T) if which == 0 else dict(Hdag=f)
                with Counter() as c:
                    with self.assertRaises(Boom) as cm:
                        komega.green(*args, **kw)
                self.assertEqual(str(cm.exception), "call %d" % when)
                self.assertEqual((c.created, c.destroyed), (1, 1))
                # the library is usable afterwards, with the same result
                res = komega.green(H, rhs, Z)
                self.assertLess(np.abs(res.x - reference(H, rhs, Z)).max(), TOL)

    def test_not_converged(self):
        H, rhs = system()
        with Counter() as c:
            with self.assertRaises(komega.NotConverged) as cm:
                komega.green(H, rhs, Z, itermax=3)
        self.assertEqual((c.created, c.destroyed), (1, 1))
        res = cm.exception.result
        self.assertIsInstance(cm.exception, komega.KomegaError)
        self.assertFalse(res.converged)
        self.assertEqual((res.code, res.iterations), (1, 3))
        self.assertIn("itermax", res.message)
        self.assertIn("3 iterations", str(cm.exception))
        # strict=False returns the same unconverged result
        res2 = komega.green(H, rhs, Z, itermax=3, strict=False)
        self.assertFalse(res2.converged)
        self.assertEqual(res2.code, 1)
        self.assertTrue(np.array_equal(res.x, res2.x))
        self.assertGreater(res2.residual.max(), 1e-6)
        self.assertGreater(np.abs(res2.x - reference(H, rhs, Z)).max(), 1e-6)
        # exactly enough iterations: converged, not "itermax reached"
        full = komega.green(H, rhs, Z)
        again = komega.green(H, rhs, Z, itermax=full.iterations)
        self.assertTrue(again.converged)
        self.assertEqual(again.iterations, full.iterations)
        with self.assertRaises(komega.NotConverged):
            komega.green(H, rhs, Z, itermax=full.iterations - 1)

    def test_non_finite_product(self):
        """NaN / Inf from H or Hdag: code 5 and the result of the iterations
        before, also when it happens in the last iteration allowed."""
        H, rhs = system()
        Hd = H.conj().T
        for which in (0, 1):                    # H, Hdag
            for bad in (np.nan, np.inf, 1j * np.inf):
                for when, itermax in ((1, 1000), (3, 1000), (1, 1), (4, 4)):
                    n = [0]

                    def f(v, which=which, bad=bad, when=when, n=n):
                        n[0] += 1
                        hv = (Hd if which else H) @ v
                        if n[0] == when:
                            hv[2] = bad
                        return hv

                    args = (H, rhs, Z) if which else (f, rhs, Z)
                    kw = dict(Hdag=f if which else Hd, itermax=itermax)
                    msg = "which %d, bad %r, call %d, itermax %d" % (which, bad, when, itermax)
                    with Counter() as c:
                        res = komega.green(*args, strict=False, **kw)
                    self.assertEqual((c.created, c.destroyed), (1, 1), msg)
                    self.assertFalse(res.converged, msg)
                    self.assertEqual(res.code, 5, msg)
                    self.assertIn("NaN", res.message)
                    self.assertEqual(n[0], when, msg)         # stopped at once
                    self.assertEqual(res.iterations, when - 1, msg)
                    # x, residual and status of the iterations before
                    if when == 1:
                        self.assertFalse(np.any(res.x), msg)
                        self.assertIsNone(res.residual, msg)
                        self.assertIsNone(res.status, msg)
                    else:
                        before = komega.green(H, rhs, Z, itermax=when - 1, strict=False)
                        self.assertTrue(np.array_equal(res.x, before.x), msg)
                        self.assertTrue(np.array_equal(res.residual, before.residual), msg)
                        self.assertEqual(res.status, before.status, msg)
                    n[0] = 0
                    with self.assertRaises(komega.NotConverged) as cm:
                        komega.green(*args, **kw)
                    self.assertEqual(cm.exception.result.code, 5, msg)
        self.assertTrue(komega.green(H, rhs, Z).converged)

    def test_breakdown_is_reported(self):
        # A nilpotent H (one Jordan block of size 2) and rhs = e_0: the
        # second iteration of the method divides by zero (code 2).
        n = 6
        H = np.zeros((n, n), dtype=complex)
        H[1, 0] = 1.0
        rhs = np.zeros(n)
        rhs[0] = 1.0
        with Counter() as c:
            res = komega.green(H, rhs, [0.5, 1.0], strict=False, itermax=50)
            with self.assertRaises(komega.NotConverged) as cm:
                komega.green(H, rhs, [0.5, 1.0], itermax=50)
        self.assertEqual((c.created, c.destroyed), (2, 2))
        self.assertFalse(res.converged)
        self.assertEqual((res.code, res.iterations), (2, 2))
        self.assertEqual(res.status[:2], (-2, 2))
        # the residual norms which the library still has (one iteration was
        # completed), not None
        self.assertEqual(res.residual.shape, (2,))
        self.assertTrue(np.all(np.isfinite(res.residual)))
        self.assertEqual(res.message, komega.GREEN_STATUS_MESSAGE[2])
        self.assertIn("alpha", str(cm.exception))
        self.assertTrue(komega.green(np.eye(n), rhs, [0.5]).converged)


class TestLibrary(GreenCase):

    def test_library_without_objects(self):
        """A library older than the solver objects is refused with a message."""
        name = ctypes.util.find_library("m") or ctypes.util.find_library("c")
        if not name:
            self.skipTest("no stand-in library found")
        other = ctypes.CDLL(name)
        self.assertFalse(komega.has_solver_objects(other))
        H, rhs = system()
        with self.assertRaises(komega.KomegaError) as cm:
            komega.green(H, rhs, Z, lib=other)
        self.assertIn("3.0.0", str(cm.exception))
        self.assertIn("KOMEGA_LIB", str(cm.exception))
        with self.assertRaises(komega.KomegaError):
            komega.BiCGObject(4, 1, [1.0], lib=other)
        self.assertTrue(komega.green(H, rhs, Z).converged)

    def run_python(self, code, **env):
        e = dict(os.environ)
        e["PYTHONPATH"] = os.pathsep.join(
            [HERE] + ([e["PYTHONPATH"]] if e.get("PYTHONPATH") else []))
        e.update(env)
        return subprocess.run([sys.executable, "-c", code], env=e,
                              stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                              universal_newlines=True, timeout=120)

    def test_missing_library(self):
        code = ("import numpy as np, komega\n"
                "try:\n"
                "    komega.green(np.eye(2), [1, 0], [0.5])\n"
                "except OSError as e:\n"
                "    print('OSError', e)\n")
        r = self.run_python(code, KOMEGA_LIB="/nonexistent/libkomega.so")
        self.assertEqual(r.returncode, 0, r.stdout)
        self.assertIn("OSError", r.stdout)
        self.assertIn("/nonexistent/libkomega.so", r.stdout)

    def test_library_not_found_message(self):
        """No library anywhere: the message names both ways to give one."""
        real = komega._find_komega
        komega._find_komega = lambda: None
        old = os.environ.pop("KOMEGA_LIB", None)
        try:
            with self.assertRaises(OSError) as cm:
                komega.load()
        finally:
            komega._find_komega = real
            if old is not None:
                os.environ["KOMEGA_LIB"] = old
        self.assertIn("KOMEGA_LIB", str(cm.exception))
        self.assertIn("PKG_CONFIG_PATH", str(cm.exception))
        self.assertTrue(komega.green(np.eye(3), [1, 0, 0], [0.5]).converged)

    def test_self_test(self):
        r = self.run_python("import runpy; runpy.run_module('komega', "
                            "run_name='__main__')")
        self.assertEqual(r.returncode, 0, r.stdout)
        self.assertEqual(r.stdout.strip().splitlines()[-1], "OK")
        self.assertIn("solver_objects  True", r.stdout)
        self.assertIn("green", r.stdout)

    def test_library_info(self):
        info = komega.library_info()
        self.assertTrue(info["solver_objects"])
        # a path, or the name under which the system loader found the library
        self.assertEqual(info["libkomega"], komega._lib_path)
        self.assertIn("komega", os.path.basename(info["libkomega"]))
        if os.sep in info["libkomega"]:
            self.assertTrue(os.path.exists(info["libkomega"]))
        self.assertEqual(info["numpy"], np.__version__)


class TestObjects(GreenCase):

    def loop(self, s, H, v2, v4, left):
        v12 = H @ v2
        v14 = H.conj().T @ v4
        return s.step(v12, v2, v14, v4, np.ascontiguousarray(left.conj().T @ v2))

    def test_two_interleaved_solves(self):
        Ha, ra = system(seed=21)
        Hb, rb = system(seed=22, n=17)
        za, zb = Z, Z[:3] + 0.1
        La = np.eye(NDIM, 2, dtype=complex)
        Lb = np.eye(17, 3, dtype=complex)
        with komega.BiCGObject(NDIM, 2, za) as a, \
                komega.BiCGObject(17, 3, zb, threshold=1e-13) as b:
            va = [ra.copy(), ra.copy()]
            vb = [rb.copy(), rb.copy()]
            sa = sb = (1, 0, 0)
            for _ in range(200):
                if sa[0] >= 0:
                    sa = self.loop(a, Ha, va[0], va[1], La)
                if sb[0] >= 0:
                    sb = self.loop(b, Hb, vb[0], vb[1], Lb)
                if sa[0] < 0 and sb[0] < 0:
                    break
            self.assertEqual((sa[1], sb[1]), (0, 0))
            self.assertEqual(a.iterations, abs(sa[0]))
            self.assertLess(np.abs(a.x - reference(Ha, ra, za)[:2]).max(), TOL)
            self.assertLess(np.abs(b.x - reference(Hb, rb, zb)[:3]).max(), TOL)
            self.assertLess(a.residual().max(), 1e-12)
            # the same numbers as each solve alone
            self.assertTrue(np.array_equal(a.x, komega.green(Ha, ra, za, nl=2).x))
            self.assertTrue(np.array_equal(
                b.x, komega.green(Hb, rb, zb, nl=3, threshold=1e-13).x))
        self.assertTrue(a.closed and b.closed)

    def test_solve_inside_a_product(self):
        """green can be called from inside H of another green."""
        H, rhs = system(seed=31)
        Hi, ri = system(seed=32, n=9)
        inner = []

        def mv(v):
            inner.append(komega.green(Hi, ri, Z[:2]).x)
            return H @ v

        res = komega.green(mv, rhs, Z, Hdag=H.conj().T)
        self.assertLess(np.abs(res.x - reference(H, rhs, Z)).max(), TOL)
        self.assertEqual(len(inner), res.iterations)
        self.assertLess(np.abs(inner[-1] - reference(Hi, ri, Z[:2])).max(), TOL)
        self.assertTrue(np.array_equal(res.x, komega.green(H, rhs, Z).x))

    def test_beside_the_one_solve_of_the_library(self):
        """green while a komega.Solver (komega_bicg_init) is active."""
        H, rhs = system(seed=41)
        sol = komega.Solver("bicg")
        sol.init(NDIM, NDIM, Z, 100, 1e-12)
        try:
            v2, v4 = rhs.copy(), rhs.copy()
            status = (1, 0, 0)
            n = 0
            while status[0] >= 0:
                if n == 2:
                    g = komega.green(H, 2 * rhs, Z).x
                status = sol.update(H @ v2, v2, v2.copy(), H.conj().T @ v4, v4)
                n += 1
            self.assertLess(np.abs(sol.x - reference(H, rhs, Z)).max(), TOL)
            self.assertLess(np.abs(g - 2 * reference(H, rhs, Z)).max(), TOL)
        finally:
            sol.finalize()

    def test_threads_with_their_own_objects(self):
        import threading
        systems = [system(seed=50 + i, n=12 + 3 * i) for i in range(4)]
        out, errors = [None] * 4, []

        def work(i):
            try:
                for _ in range(20):
                    out[i] = komega.green(*systems[i], Z).x
            except Exception as e:          # noqa: BLE001
                errors.append(e)

        threads = [threading.Thread(target=work, args=(i,)) for i in range(4)]
        for th in threads:
            th.start()
        for th in threads:
            th.join()
        self.assertEqual(errors, [])
        for (H, rhs), x in zip(systems, out):
            self.assertLess(np.abs(x - reference(H, rhs, Z)).max(), TOL)

    def test_lifecycle(self):
        with Counter() as c:
            s = komega.BiCGObject(5, 2, [0.3, 0.4j])
            self.assertFalse(s.closed)
            self.assertEqual(s.iterations, 0)
            self.assertIsNone(s.residual())       # no residual yet
            self.assertEqual(s.x.shape, (2, 2))
            s.close()
            s.close()
            self.assertTrue(s.closed)
            self.assertEqual(s.iterations, 0)
            v = np.zeros(5, dtype=complex)
            with self.assertRaises(komega.KomegaError):
                s.step(v, v.copy(), v.copy(), v.copy(), np.zeros(2, dtype=complex))
            with self.assertRaises(komega.KomegaError):
                s.residual()
            t = komega.BiCGObject(5, 2, [0.3])
            del t                                  # released by the collector
        self.assertEqual((c.created, c.destroyed), (2, 2))

    def test_step_arguments(self):
        with komega.BiCGObject(5, 2, [0.3]) as s:
            v = [np.ones(5, dtype=complex) for _ in range(4)]
            r = np.ones(2, dtype=complex)
            for i, bad in ((0, np.ones(4, dtype=complex)), (1, np.ones(5)),
                           (2, np.ones(10, dtype=complex)[::2]), (3, [1.0] * 5)):
                args = list(v)
                args[i] = bad
                with self.assertRaises(ValueError):
                    s.step(*args, r)
            ro = np.ones(5, dtype=complex)
            ro.flags.writeable = False
            with self.assertRaises(ValueError):
                s.step(v[0], ro, v[2], v[3], r)
            with self.assertRaises(ValueError):
                s.step(*v, np.ones(3, dtype=complex))
            self.assertEqual(s.iterations, 0)

    def test_constructor_arguments(self):
        for args in ((0, 1, [1.0]), (4, 0, [1.0]), (4, 5, [1.0]), (4, 1, []),
                     (4, 1, [[1.0]]), (4, 1, [np.nan]), (4, 1, [1.0], -1),
                     (4, 1, [1.0], 0, 0.0), (4, 1, [1.0], 0, np.inf),
                     (2 ** 31, 1, [1.0]), (4, 2, [1.0], 2 ** 30)):
            with Counter() as c:
                with self.assertRaises(ValueError, msg=repr(args)):
                    komega.BiCGObject(*args)
            self.assertEqual((c.created, c.destroyed), (0, 0))
        with self.assertRaises(TypeError):
            komega.BiCGObject(4.0, 1, [1.0])


class TestResources(GreenCase):

    def test_repeated_solves_release_everything(self):
        n = 20000
        d = np.linspace(1.0, 2.0, n)
        rhs = np.ones(n)
        z = np.array([0.5 + 0.1j, 2.5 + 0.1j])

        def run(count):
            for _ in range(count):
                res = komega.green(lambda v: d * v, rhs, z, hermitian=True, nl=1)
                self.assertTrue(res.converged)

        with Counter() as c:
            run(20)                       # warm-up: the allocator settles
            before = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
            run(300)
            after = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        self.assertEqual((c.created, c.destroyed), (320, 320))
        # ru_maxrss: kilobytes on Linux, bytes on macOS. One leaked object
        # holds several vectors of 320 kB; 300 of them would be over 300 MB.
        unit = 1 if sys.platform == "darwin" else 1024
        self.assertLess((after - before) * unit, 50 * 2 ** 20)

    def test_failed_solves_release_everything(self):
        H, rhs = system()
        with Counter() as c:
            for i in range(50):
                try:
                    if i % 2:
                        komega.green(H, rhs, Z, itermax=2)
                    else:
                        komega.green(lambda v: 1 / 0, rhs, Z, hermitian=True)
                except (komega.NotConverged, ZeroDivisionError):
                    pass
        self.assertEqual((c.created, c.destroyed), (50, 50))


if __name__ == "__main__":
    unittest.main()
