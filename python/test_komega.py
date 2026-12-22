"""Tests of libkomega through its C interface, against dense direct solves.

Run from anywhere (needs numpy and a built shared libkomega)::

    python3 python/test_komega.py -v

See komega.py for the KOMEGA_LIB / KOMEGA_BLAS environment variables.
All matrices are generated from fixed seeds, so the runs are reproducible.
"""
import os
import sys
import unittest

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import komega  # noqa: E402

NDIM = 24
TOL = 1e-9
REAL_Z = np.array([-0.2, -0.7, -1.5, -3.0])           # below the spectrum
CMPLX_Z = np.array([-0.5 + 0.3j, 0.8 + 0.2j, 1.2 + 0.5j, 2.5 + 0.1j, 1.0 - 0.4j])


def _unitary(rng, n, cplx):
    a = rng.standard_normal((n, n))
    if cplx:
        a = a + 1j * rng.standard_normal((n, n))
    return np.linalg.qr(a)[0]


def make_system(method, seed=1, n=NDIM, general=False):
    """Return (H, b, z); the unperturbed H has eigenvalues in [0.5, 2]."""
    rng = np.random.default_rng(seed)
    lam = np.linspace(0.5, 2.0, n)
    if method == "cg_r":
        q = _unitary(rng, n, False)
        return (q * lam) @ q.T, rng.standard_normal(n), REAL_Z
    b = rng.standard_normal(n) + 1j * rng.standard_normal(n)
    if method == "cg_c":
        q = _unitary(rng, n, True)
        return (q * lam) @ q.conj().T, b, REAL_Z
    if method == "cocg":
        q = _unitary(rng, n, False)
        h = ((q * lam) @ q.T).astype(complex)
        if general:                      # complex symmetric, non-Hermitian
            s = rng.standard_normal((n, n))
            h = h + 0.05j * (s + s.T)
        return h, b, CMPLX_Z
    q = _unitary(rng, n, True)
    h = (q * lam) @ q.conj().T
    if general:                          # non-Hermitian
        h = h + 0.05 * (rng.standard_normal((n, n))
                        + 1j * rng.standard_normal((n, n)))
    return h, b, CMPLX_Z


def reference(H, b, z):
    """Dense solution, shape (ndim, nz)."""
    n = b.size
    return np.stack([np.linalg.solve(zk * np.eye(n) - H, b) for zk in z], axis=1)


CASES = [("cg_r", False), ("cg_c", False), ("cocg", False), ("cocg", True),
         ("bicg", False), ("bicg", True)]


class TestSolve(unittest.TestCase):

    def test_full_solution(self):
        for method, general in CASES:
            with self.subTest(method=method, general=general):
                H, b, z = make_system(method, general=general)
                res = komega.solve(method, H, b, z)
                self.assertTrue(res.converged, res.status)
                self.assertLessEqual(res.iterations, 3 * NDIM)
                np.testing.assert_allclose(res.x, reference(H, b, z),
                                           rtol=0, atol=TOL)
                self.assertTrue(np.all(res.residual < 1e-8))

    def test_projection_first_components(self):
        for method, general in CASES:
            with self.subTest(method=method, general=general):
                H, b, z = make_system(method, seed=2, general=general)
                res = komega.solve(method, H, b, z, nl=3)
                self.assertEqual(res.x.shape, (3, z.size))
                np.testing.assert_allclose(res.x, reference(H, b, z)[:3],
                                           rtol=0, atol=TOL)

    def test_projection_left_vectors(self):
        # x = L^dagger (z - H)^-1 b; with L = b this is the Green's function
        # <b|(z - H)^-1|b> computed by the ShiftK sample program.
        for method, general in CASES:
            with self.subTest(method=method, general=general):
                H, b, z = make_system(method, seed=3, general=general)
                rng = np.random.default_rng(30)
                left = np.stack([b, rng.standard_normal(b.size)], axis=1)
                res = komega.solve(method, H, b, z, left=left)
                np.testing.assert_allclose(
                    res.x, left.conj().T @ reference(H, b, z), rtol=0, atol=TOL)

    def test_callable_matvec(self):
        H, b, z = make_system("bicg", seed=4, general=True)
        res = komega.solve("bicg", lambda v: H @ v, b, z,
                           Hdag=lambda v: H.conj().T @ v)
        np.testing.assert_allclose(res.x, reference(H, b, z), rtol=0, atol=TOL)

    def test_single_shift(self):
        for method, general in CASES:
            with self.subTest(method=method, general=general):
                H, b, z = make_system(method, seed=5, general=general)
                res = komega.solve(method, H, b, z[:1])
                np.testing.assert_allclose(res.x, reference(H, b, z[:1]),
                                           rtol=0, atol=TOL)


class TestNonHermitianBiCG(unittest.TestCase):

    def assert_solution(self, H, b, z, result):
        self.assertTrue(result.converged, result.status)
        self.assertTrue(np.all(np.isfinite(result.x)))
        self.assertTrue(np.all(np.isfinite(result.residual)))
        np.testing.assert_allclose(result.x, reference(H, b, z),
                                   rtol=TOL, atol=TOL)
        residual = np.linalg.norm(b[:, None] - z[None, :] * result.x
                                  + H @ result.x, axis=0) / np.linalg.norm(b)
        self.assertLess(np.max(residual), TOL)

    def test_adjoint_and_multiple_shifts(self):
        H, b, _ = make_system("bicg", seed=4, general=True)
        z = np.array([-2 + 0.4j, 0.8 + 0.35j, 1.2 - 0.45j,
                      2.5 + 0.1j, -0.5 + 0.3j])
        self.assertGreater(np.linalg.norm(H - H.conj().T), 0.1)
        self.assertGreater(np.linalg.norm(H - H.T), 0.1)
        for shifts in (z, z[::-1], z[1:2]):
            with self.subTest(shifts=shifts):
                r = komega.solve("bicg", lambda v: H @ v, b, shifts,
                                 Hdag=lambda v: H.conj().T @ v)
                self.assert_solution(H, b, shifts, r)

    def test_wrong_adjoint(self):
        # Use a fixed budget on a general complex matrix. This is a test
        # of this fixture, not a claim that every wrong operator fails.
        H, b, _ = make_system("bicg", seed=4, general=True)
        z = np.array([0.8 + 0.35j])
        good = komega.solve("bicg", H, b, z, itermax=72)
        self.assert_solution(H, b, z, good)
        for wrong in (H, H.T, H.conj()):
            with self.subTest(operator=wrong):
                r = komega.solve("bicg", H, b, z, Hdag=wrong,
                                 itermax=72, save=False)
                residual = np.linalg.norm(b[:, None] - z * r.x + H @ r.x)
                self.assertFalse(np.isfinite(residual)
                                 and residual / np.linalg.norm(b) < TOL,
                                 (r.status, residual))

    def test_nonzero_initial_inner_product(self):
        # b.T @ b == 0, but b.conj().T @ b > 0: conjugating b to
        # initialize the shadow residual causes an initial breakdown.
        H = np.diag([1., 2.]).astype(complex)
        b = np.array([1., 1j])
        z = np.array([-1 + 0.4j])
        self.assertEqual(b.T @ b, 0)
        self.assert_solution(H, b, z, komega.solve("bicg", H, b, z))

    def test_replay_insufficient_history(self):
        for method, general in CASES:
            with self.subTest(method=method, general=general):
                H, b, z = make_system(method, seed=4, general=general)
                partial = komega.solve(method, H, b, z, itermax=2)
                self.assertFalse(partial.converged)
                replay = komega.recalc(method, partial.restart, z, nl=b.size)
                self.assertFalse(replay.converged, replay.status)
                true_residual = np.linalg.norm(
                    b[:, None] - z * replay.x + H @ replay.x, axis=0)
                self.assertGreater(np.max(true_residual) / np.linalg.norm(b), TOL)

    def test_restart_replay_full_vectors(self):
        H, b, z = make_system("bicg", seed=8, general=True)
        first = komega.solve("bicg", H, b, z, itermax=4)
        self.assertFalse(first.converged)
        saved = {k: v.copy() for k, v in first.restart.items()
                 if isinstance(v, np.ndarray)}
        continued = komega.solve("bicg", H, b, z, restart=first.restart)
        self.assert_solution(H, b, z, continued)
        for k, v in saved.items():
            np.testing.assert_array_equal(first.restart[k], v)
        # Choose new shifts away from the spectrum; no further matvecs.
        z_new = np.array([-2 + 0.5j, -1 - 0.6j, -0.5 + 0.4j])
        replay = komega.recalc("bicg", continued.restart, z_new, nl=b.size)
        self.assert_solution(H, b, z_new, replay)


class TestStatus(unittest.TestCase):

    def test_not_converged(self):
        for method, general in CASES:
            with self.subTest(method=method, general=general):
                H, b, z = make_system(method, general=general)
                res = komega.solve(method, H, b, z, itermax=3)
                self.assertFalse(res.converged)
                self.assertEqual(res.status[0], -3)
                self.assertEqual(res.status[1], 1)
                self.assertEqual(res.iterations, 3)
                self.assertTrue(1 <= res.status[2] <= z.size)


class TestRestart(unittest.TestCase):

    def test_restart_continues(self):
        for method, general in CASES:
            with self.subTest(method=method, general=general):
                H, b, z = make_system(method, seed=6, general=general)
                first = komega.solve(method, H, b, z, itermax=5)
                self.assertEqual(first.status[1], 1)
                res = komega.solve(method, H, b, z, restart=first.restart)
                self.assertTrue(res.converged, res.status)
                self.assertGreater(res.iterations, 5)
                np.testing.assert_allclose(res.x, reference(H, b, z),
                                           rtol=0, atol=TOL)

    def test_restart_twice(self):
        for method, general in CASES:
            with self.subTest(method=method, general=general):
                H, b, z = make_system(method, seed=7, general=general)
                r1 = komega.solve(method, H, b, z, itermax=4)
                r2 = komega.solve(method, H, b, z, itermax=4, restart=r1.restart)
                self.assertEqual(r2.iterations, 8)
                r3 = komega.solve(method, H, b, z, restart=r2.restart)
                self.assertTrue(r3.converged, r3.status)
                np.testing.assert_allclose(r3.x, reference(H, b, z),
                                           rtol=0, atol=TOL)

    def test_recalc_same_and_new_shifts(self):
        for method, general in CASES:
            with self.subTest(method=method, general=general):
                H, b, z = make_system(method, seed=8, general=general)
                res = komega.solve(method, H, b, z, nl=4)
                self.assertTrue(res.converged)
                same = komega.recalc(method, res.restart, z, nl=4)
                np.testing.assert_allclose(same.x, res.x, rtol=0, atol=TOL)
                z_new = (z - 0.35) if z.dtype.kind == "f" else (z + 0.15 + 0.2j)
                new = komega.recalc(method, res.restart, z_new, nl=4)
                np.testing.assert_allclose(new.x, reference(H, b, z_new)[:4],
                                           rtol=0, atol=1e-7)


class TestLifecycle(unittest.TestCase):

    def test_repeated_init_finalize(self):
        for method in komega.METHODS:
            for itermax in (0, 7):
                with self.subTest(method=method, itermax=itermax):
                    z = np.array([1.0, 2.0])
                    for _ in range(3):
                        sol = komega.Solver(method)
                        sol.init(6, 6, z, itermax, 1e-8)
                        self.assertTrue(np.all(sol.x == 0))
                        sol.finalize()

    def test_repeated_solve(self):
        for method, general in CASES:
            with self.subTest(method=method, general=general):
                H, b, z = make_system(method, seed=9, general=general)
                a = komega.solve(method, H, b, z)
                c = komega.solve(method, H, b, z)
                np.testing.assert_array_equal(a.x, c.x)

    def test_methods_do_not_interfere(self):
        # run a different solver in between two identical runs
        H, b, z = make_system("bicg", seed=10)
        a = komega.solve("bicg", H, b, z)
        Hr, br, zr = make_system("cg_r", seed=10)
        komega.solve("cg_r", Hr, br, zr)
        c = komega.solve("bicg", H, b, z)
        np.testing.assert_array_equal(a.x, c.x)

    def test_only_one_active_solver(self):
        # The four methods share module state; a second init would abort the
        # process inside the library, so the wrapper must refuse it.
        z = np.array([1.0, 2.0])
        for first in komega.METHODS:
            for second in komega.METHODS:
                with self.subTest(first=first, second=second):
                    a = komega.Solver(first)
                    a.init(6, 6, z, 5, 1e-8)
                    try:
                        with self.assertRaises(RuntimeError):
                            komega.Solver(second).init(6, 6, z, 5, 1e-8)
                    finally:
                        a.finalize()
                    b = komega.Solver(second)
                    b.init(6, 6, z, 5, 1e-8)
                    b.finalize()


class TestArgumentChecks(unittest.TestCase):

    def test_real_methods_reject_complex_shifts(self):
        for method in ("cg_r", "cg_c"):
            with self.subTest(method=method):
                H, b, z = make_system(method, seed=11)
                with self.assertRaises(ValueError):
                    komega.solve(method, H, b, z + 0.3j)
                # complex dtype with zero imaginary part is fine
                res = komega.solve(method, H, b, z.astype(complex))
                np.testing.assert_allclose(res.x, reference(H, b, z),
                                           rtol=0, atol=TOL)

    def test_bad_sizes(self):
        H, b, z = make_system("cocg", seed=19)
        with self.assertRaises(ValueError):       # no shift: z(1) out of bounds
            komega.solve("cocg", H, b, z[:0])
        sol = komega.Solver("cocg")
        for args in ((NDIM, 0, z, 5), (-1, 1, z, 5), (NDIM, 1, z, -1),
                     (2 ** 40, 1, z, 5)):
            with self.assertRaises(ValueError):
                sol.init(*args, 1e-12)
        sol.init(NDIM, 1, z, 5, 1e-12)            # still usable
        sol.finalize()

    def test_restart_keeps_nl(self):
        for method, general in CASES:
            with self.subTest(method=method, general=general):
                H, b, z = make_system(method, seed=12, general=general)
                first = komega.solve(method, H, b, z, nl=3, itermax=5)
                self.assertFalse(first.converged)
                res = komega.solve(method, H, b, z, restart=first.restart)
                self.assertTrue(res.converged, res.status)
                self.assertEqual(res.x.shape, (3, z.size))
                np.testing.assert_allclose(res.x, reference(H, b, z)[:3],
                                           rtol=0, atol=TOL)

    def test_restart_rejects_mismatched_data(self):
        H, b, z = make_system("bicg", seed=13, general=True)
        saved = komega.solve("bicg", H, b, z, nl=3, itermax=5).restart
        with self.assertRaises(ValueError):       # other nl
            komega.solve("bicg", H, b, z, nl=NDIM, restart=saved)
        with self.assertRaises(ValueError):
            komega.recalc("bicg", saved, z, NDIM)
        with self.assertRaises(ValueError):       # other dimension
            komega.solve("bicg", H[:-1, :-1], b[:-1], z, restart=saved)
        with self.assertRaises(ValueError):       # non-positive itermax
            komega.solve("bicg", H, b, z, restart=saved, itermax=0)
        Hr, br, zr = make_system("cg_r", seed=13)
        real = komega.solve("cg_r", Hr, br, zr, nl=3, itermax=5).restart
        with self.assertRaises(ValueError):       # real data into a complex solver
            komega.recalc("cocg", real, z, 3)
        with self.assertRaises(ValueError):       # complex data into a real solver
            komega.recalc("cg_r", saved, zr, 3)
        # nothing above may leave a solver active
        res = komega.solve("bicg", H, b, z, restart=saved)
        self.assertTrue(res.converged, res.status)


class TestNonFinite(unittest.TestCase):
    """NaN/Inf must stop the iteration with status code 5 (not loop on)."""

    POISON_AT = 3

    def poisoned(self, H):
        count = [0]

        def matvec(v):
            count[0] += 1
            out = H @ v
            if count[0] >= self.POISON_AT:
                out = out.copy()
                out[0] = np.nan
            return out
        return matvec

    def test_nan_from_matvec(self):
        for method, general in CASES:
            with self.subTest(method=method, general=general):
                H, b, z = make_system(method, seed=14, general=general)
                Hd = H.conj().T
                res = komega.solve(method, self.poisoned(H), b, z, itermax=50,
                                   Hdag=lambda v: Hd @ v)
                self.assertEqual(res.status[:2], (-self.POISON_AT, 5))
                self.assertFalse(res.converged)
                self.assertIsNone(res.restart)
                # x is that of the last good iteration, not polluted
                good = komega.solve(method, H, b, z, itermax=self.POISON_AT - 1)
                np.testing.assert_array_equal(res.x, good.x)

    def test_nan_in_projection(self):
        for method, general in CASES:
            with self.subTest(method=method, general=general):
                H, b, z = make_system(method, seed=15, general=general)
                left = np.zeros((NDIM, 2))
                left[0, 0] = 1.0
                left[1, 1] = np.nan
                res = komega.solve(method, H, b, z, left=left, itermax=50)
                self.assertEqual(res.status[:2], (-1, 5))
                self.assertTrue(np.all(res.x == 0))

    def test_nan_from_adjoint_in_last_iteration(self):
        # The shadow residual is not used again after the last iteration, so
        # NaN from H^dagger there must still be reported.
        H, b, z = make_system("bicg", seed=18, general=True)
        Hd = H.conj().T
        clean = komega.solve("bicg", H, b, z)
        self.assertTrue(clean.converged)
        count = [0]

        def adjoint(v):
            count[0] += 1
            out = Hd @ v
            if count[0] == clean.iterations:
                out[0] = np.nan
            return out
        res = komega.solve("bicg", lambda v: H @ v, b, z, Hdag=adjoint)
        self.assertEqual(res.status[:2], (-clean.iterations, 5))
        self.assertIsNone(res.restart)

    def test_overflow_of_projected_solution(self):
        # all scalars of the recurrence stay finite, x does not
        for method in komega.METHODS:
            with self.subTest(method=method):
                H = np.zeros((1, 1))
                b = np.ones(1)
                left = np.full((1, 1), 1e308)
                res = komega.solve(method, H, b, np.array([0.5]), left=left,
                                   itermax=5)
                self.assertEqual(res.status[1], 5)
                self.assertLess(res.status[0], 0)
                self.assertFalse(res.converged)

    def test_finite_but_huge_shadow_vector_is_not_an_error(self):
        # <v4|v4> overflows although v4 and the recurrence are finite: the
        # check of the shadow residual must not turn this into code 5.
        sol = komega.Solver("bicg")
        d = np.array([1.0, 2.0], dtype=complex)
        v2 = np.ones(2, dtype=complex)
        v4 = 1e160 * np.ones(2, dtype=complex)
        sol.init(2, 2, np.array([0j]), 1, 1e-12)
        try:
            status = sol.update(d * v2, v2, v2.copy(), d.conj() * v4, v4)
        finally:
            sol.finalize()
        self.assertEqual(status[:2], (-1, 1))
        self.assertTrue(np.all(np.isfinite(v4)))

    def test_nan_in_restart_vectors(self):
        for method, general in CASES:
            H, b, z = make_system(method, seed=20, general=general)
            saved = komega.solve(method, H, b, z, nl=3, itermax=5).restart
            for key in ("v2", "v12", "v4", "v14"):
                if saved[key] is None:
                    continue
                with self.subTest(method=method, general=general, vector=key):
                    bad = {k: (v.copy() if isinstance(v, np.ndarray) else v)
                           for k, v in saved.items()}
                    bad[key][1] = np.nan
                    res = komega.recalc(method, bad, z, 3)
                    self.assertEqual(res.status[1], 5)
                    self.assertLess(res.status[0], 0)

    def test_nan_in_restart_data(self):
        for method, general in CASES:
            with self.subTest(method=method, general=general):
                H, b, z = make_system(method, seed=16, general=general)
                saved = komega.solve(method, H, b, z, nl=3, itermax=5).restart
                saved["alpha"][2] = np.nan
                res = komega.recalc(method, saved, z, 3)
                self.assertEqual(res.status[1], 5)
                self.assertLess(res.status[0], 0)
                self.assertFalse(res.converged)


class TestShiftkToolCheck(unittest.TestCase):
    """shiftk_tool.check_dir must not pass on NaN in dynamicalG.dat."""

    def _sample(self, tmp, spoil=None):
        import argparse
        import contextlib
        import io
        import shiftk_tool as st
        d = os.path.join(tmp, "s")
        with contextlib.redirect_stdout(io.StringIO()):
            st.generate(argparse.Namespace(dir=d, ndim=6, kind="complex", seed=1, nomega=5,
                                           omegamin=-2.0, omegamax=2.0, eta=0.2))
        nml = st.read_namelist(os.path.join(d, "namelist.def"))
        H = st.read_hamiltonian(os.path.join(d, nml["inham"].strip("\"'")))
        b = st.read_vector(os.path.join(d, nml["invec"].strip("\"'")))
        z = st.frequencies(nml)
        g = st.reference(H, b, z)
        out = np.column_stack([z.real, z.imag, g.real, g.imag])
        if spoil is not None:
            out[:, spoil] = np.nan
        os.makedirs(os.path.join(d, "output"), exist_ok=True)
        np.savetxt(os.path.join(d, "output", "dynamicalG.dat"), out)
        with contextlib.redirect_stdout(io.StringIO()):
            return st.check_dir(d, 1e-4)

    def test_exact_output_passes(self):
        import tempfile
        with tempfile.TemporaryDirectory() as tmp:
            self.assertEqual(self._sample(tmp), 0)

    def test_nan_columns_fail(self):
        import tempfile
        for cols in ([0, 1], [0], [2], [3]):
            with self.subTest(columns=cols), tempfile.TemporaryDirectory() as tmp:
                self.assertEqual(self._sample(tmp, spoil=cols), 1)


class TestRestartBounds(unittest.TestCase):

    def test_itermax_below_saved_iterations(self):
        # 0 < itermax < iter_old used to write beyond the arrays allocated
        # for itermax iterations and to report "continue".
        for method, general in CASES:
            with self.subTest(method=method, general=general):
                H, b, z = make_system(method, seed=17, general=general)
                saved = komega.solve(method, H, b, z, nl=3, itermax=8).restart
                self.assertEqual(saved["iter"], 8)
                work = {k: (v.copy() if isinstance(v, np.ndarray) else v)
                        for k, v in saved.items()}
                sol = komega.Solver(method)
                try:
                    status = sol.restart(NDIM, 3, z, 2, 1e-12, work)
                    self.assertEqual(status[:2], (-8, 1))
                    alpha, beta, _, r_l = sol.getcoef()
                    x = sol.x.copy()
                finally:
                    sol.finalize()
                np.testing.assert_array_equal(alpha, saved["alpha"])
                np.testing.assert_array_equal(beta, saved["beta"])
                np.testing.assert_array_equal(r_l, saved["r_l_save"])
                # same x as a replay without storage
                np.testing.assert_array_equal(
                    x, komega.recalc(method, saved, z, 3).x)


class TestSakuraiSugiura(unittest.TestCase):
    """Eigenvalues inside a circle and their weights, against numpy.eigh."""

    @classmethod
    def setUpClass(cls):
        try:
            komega.load_ss()
        except OSError as exc:           # no libkomega_ss or no LAPACK
            raise unittest.SkipTest("libkomega_ss not loadable: %s" % exc)

    @staticmethod
    def _hermitian(n=NDIM, seed=5):
        rng = np.random.default_rng(seed)
        q = _unitary(rng, n, True)
        lam = np.linspace(0.5, 2.0, n)
        lam[9] = lam[8]                  # doubly degenerate
        return (q * lam) @ q.conj().T, lam, q, rng

    def test_points(self):
        z = komega.ss_points(6, 1.0 + 0.5j, 0.25)
        ref = 1.0 + 0.5j + 0.25 * np.exp(2j * np.pi * (np.arange(6) + 0.5) / 6)
        self.assertLess(np.abs(z - ref).max(), 1e-14)

    def test_eigenvalues_and_weights_bicg(self):
        h, lam, q, rng = self._hermitian()
        b = rng.standard_normal(NDIM) + 1j * rng.standard_normal(NDIM)
        center, radius = lam[4] + 0.01, 0.1
        z = komega.ss_points(32, center, radius)
        res = komega.solve("bicg", h, b, z, left=b, threshold=1e-13)
        self.assertTrue(res.converged)
        out = komega.ss_eig(res.x[0], center, radius, 12)
        inside = np.abs(lam - center) < radius
        self.assertEqual(inside.sum(), 3)
        self.assertEqual(out.eig.size, 3)
        self.assertLess(np.abs(out.eig - lam[inside]).max(), 1e-8)
        w_ref = np.abs(q[:, inside].conj().T @ b) ** 2
        self.assertLess(np.abs(out.weight - w_ref).max(), 1e-8)
        self.assertLess(out.rank, 12)

    def test_block_resolves_degeneracy(self):
        h, lam, q, rng = self._hermitian()
        nl = 2
        v = rng.standard_normal((NDIM, nl)) + 1j * rng.standard_normal((NDIM, nl))
        center, radius = lam[8], 0.1
        z = komega.ss_points(32, center, radius)
        g = np.zeros((nl, nl, z.size), dtype=complex)
        for ib in range(nl):
            res = komega.solve("bicg", h, v[:, ib], z, left=v, threshold=1e-13)
            self.assertTrue(res.converged)
            g[:, ib, :] = res.x
        out = komega.ss_eig(g, center, radius, 8)
        inside = np.abs(lam - center) < radius
        self.assertEqual(inside.sum(), 3)          # two of them degenerate
        self.assertEqual(out.eig.size, 3)
        self.assertLess(np.abs(np.sort(out.eig.real) - lam[inside]).max(), 1e-8)
        for value in np.unique(lam[inside]):
            sel = np.abs(lam - value) < 1e-12
            proj = (v.conj().T @ q[:, sel]) @ (q[:, sel].conj().T @ v)
            found = np.abs(out.eig - value) < 1e-6
            self.assertEqual(found.sum(), sel.sum())
            self.assertLess(np.abs(out.weight[:, :, found].sum(axis=2) - proj).max(), 1e-8)

    def test_scalar_method_merges_degenerate_pair(self):
        h, lam, q, rng = self._hermitian()
        b = rng.standard_normal(NDIM) + 1j * rng.standard_normal(NDIM)
        center, radius = lam[8], 0.1
        z = komega.ss_points(32, center, radius)
        g = np.array([b.conj() @ np.linalg.solve(zj * np.eye(NDIM) - h, b) for zj in z])
        out = komega.ss_eig(g, center, radius, 12)
        self.assertEqual(out.eig.size, 2)          # the pair appears once
        i = np.argmin(np.abs(out.eig - lam[8]))
        w_ref = (np.abs(q[:, 8:10].conj().T @ b) ** 2).sum()
        self.assertLess(abs(out.weight[i] - w_ref), 1e-8)

    def test_argument_checks(self):
        g = np.ones(8, dtype=complex)
        with self.assertRaises(ValueError):
            komega.ss_eig(g, 0.0, 1.0, 5)           # 2 nmom > nq
        with self.assertRaises(ValueError):
            komega.ss_eig(g, 0.0, -1.0, 2)
        with self.assertRaises(ValueError):
            komega.ss_eig(g, 0.0, 1.0, 0)
        with self.assertRaises(ValueError):
            komega.ss_eig(np.ones((2, 3, 8)), 0.0, 1.0, 2)
        g[2] = np.nan
        with self.assertRaises(ValueError):
            komega.ss_eig(g, 0.0, 1.0, 2)
        with self.assertRaises(ValueError):
            komega.ss_points(0, 0.0, 1.0)


class TestTimeEvolution(unittest.TestCase):
    """exp(coef H) psi (libkomega_expm) against the eigendecomposition."""

    @classmethod
    def setUpClass(cls):
        try:
            komega.load_expm()
        except OSError as exc:           # no libkomega_expm or no LAPACK
            raise unittest.SkipTest("libkomega_expm not loadable: %s" % exc)

    @staticmethod
    def _system(n=40, seed=11):
        rng = np.random.default_rng(seed)
        q = _unitary(rng, n, True)
        lam = rng.uniform(-2.0, 2.0, n)
        h = (q * lam) @ q.conj().T
        psi = rng.standard_normal(n) + 1j * rng.standard_normal(n)
        return h, lam, q, psi

    @staticmethod
    def _exact(lam, q, psi, coef):
        return q @ (np.exp(coef * lam) * (q.conj().T @ psi))

    def test_real_imaginary_and_general(self):
        h, lam, q, psi = self._system()
        for coef in (-0.3j, -25j, -4.0, 1.5, -0.7 + 9j):
            for mmax in (8, 30):
                res = komega.expm(h, psi, coef, tol=1e-10, mmax=mmax)
                ref = self._exact(lam, q, psi, coef)
                err = np.linalg.norm(res.psi - ref) / np.linalg.norm(ref)
                self.assertTrue(res.finished, (coef, mmax, res.status))
                self.assertEqual(res.done, 1.0)
                self.assertLess(err, 1e-9, (coef, mmax))
                self.assertLessEqual(res.error, 1e-10)
                self.assertLess(err, 2 * res.error + 1e-12, (coef, mmax))

    def test_norm_is_conserved_in_real_time(self):
        h, lam, q, psi = self._system()
        res = komega.expm(h, psi, -200j, tol=1e-8, mmax=6, itermax=100000)
        self.assertTrue(res.finished)
        self.assertGreater(res.nstep, 100)
        self.assertLess(abs(np.linalg.norm(res.psi) / np.linalg.norm(psi) - 1), 1e-13)

    def test_function_and_matrix_agree(self):
        h, lam, q, psi = self._system()
        count = [0]

        def matvec(v):
            count[0] += 1
            return h @ v

        r1 = komega.expm(h, psi, -3j)
        r2 = komega.expm(matvec, psi, -3j)
        self.assertEqual(r1.nprod, count[0])
        self.assertEqual(np.abs(r1.psi - r2.psi).max(), 0.0)

    def test_scale_invariance(self):
        h, lam, q, psi = self._system()
        ref = komega.expm(h, psi, -6j, mmax=10)
        for hs, vs in ((1e200, 1.0), (1e-200, 1.0), (1.0, 1e200), (1.0, 1e-200)):
            res = komega.expm(h * hs, psi * vs, -6j / hs, mmax=10)
            self.assertTrue(res.finished, (hs, vs))
            self.assertEqual((res.nprod, res.nstep), (ref.nprod, ref.nstep), (hs, vs))
            self.assertLess(np.linalg.norm(res.psi / vs - ref.psi) / np.linalg.norm(psi),
                            1e-12, (hs, vs))

    def test_itermax_and_continuation(self):
        h, lam, q, psi = self._system()
        coef = -40j
        part = komega.expm(h, psi, coef, mmax=8, itermax=25)
        self.assertEqual(part.status, 1)
        self.assertEqual(part.nprod, 25)
        self.assertTrue(0.0 < part.done < 1.0)
        ref = self._exact(lam, q, psi, part.done * coef)
        self.assertLess(np.linalg.norm(part.psi - ref) / np.linalg.norm(ref), 1e-9)
        rest = komega.expm(h, part.psi, (1.0 - part.done) * coef, mmax=8)
        ref = self._exact(lam, q, psi, coef)
        self.assertTrue(rest.finished)
        self.assertLess(np.linalg.norm(rest.psi - ref) / np.linalg.norm(ref), 1e-9)

    def test_eigenvector_takes_one_product(self):
        h = np.diag([0.5, -1.0, 2.0]).astype(complex)
        res = komega.expm(h, np.array([0.0, 2.0, 0.0]), -1e7j)
        self.assertTrue(res.finished)
        self.assertEqual((res.nprod, res.nstep, res.error), (1, 1, 0.0))
        self.assertLess(abs(res.psi[1] - 2.0 * np.exp(1e7j)), 1e-8)

    def test_oscillating_error_is_not_taken_for_zero(self):
        # In two dimensions the last element of exp(s c T) e_1 is a sine; an
        # error estimate which samples it at its zeros would return
        # "finished" after two products with a wrong vector.
        h = np.array([[0, 1, 0], [1, 0, 1], [0, 1, 0]], dtype=complex)
        psi = np.array([1.0, 0.0, 0.0], dtype=complex)
        w, q = np.linalg.eigh(h)
        for k in (8, 20, 40, 80, 120):
            coef = -1j * k * np.pi
            res = komega.expm(h, psi, coef, tol=1e-10, mmax=2, itermax=500)
            ref = q @ (np.exp(res.done * coef * w) * (q.conj().T @ psi))
            self.assertEqual(res.status, 1, k)
            self.assertLess(res.done, 0.5, k)
            self.assertLess(np.linalg.norm(res.psi - ref), 1e-9, k)
            # with enough dimensions it finishes, correctly
            res = komega.expm(h, psi, coef, tol=1e-10, mmax=3)
            ref = q @ (np.exp(coef * w) * (q.conj().T @ psi))
            self.assertTrue(res.finished, k)
            self.assertLess(np.linalg.norm(res.psi - ref), 1e-9, k)

    def test_trivial_cases(self):
        h, lam, q, psi = self._system()
        res = komega.expm(h, np.zeros(len(psi)), -1j)
        self.assertTrue(res.finished)
        self.assertEqual((res.nprod, np.abs(res.psi).max()), (0, 0.0))
        res = komega.expm(h, psi, 0.0)
        self.assertTrue(res.finished)
        self.assertEqual((res.nprod, np.abs(res.psi - psi).max()), (0, 0.0))

    def test_failures_are_reported(self):
        h, lam, q, psi = self._system()
        bad = h.copy()
        bad[0, -1] += 0.3                # not Hermitian
        res = komega.expm(bad, psi, -5j)
        self.assertEqual(res.status, 4)
        self.assertEqual(res.done, 0.0)
        self.assertLess(np.abs(res.psi - psi).max(), 1e-14)

        def nan_later(v, count=[0]):
            count[0] += 1
            out = h @ v
            if count[0] >= 15:
                out[3] = np.nan
            return out

        res = komega.expm(nan_later, psi, -40j, mmax=8)
        self.assertEqual(res.status, 5)
        self.assertEqual(res.nprod, 15)
        self.assertTrue(0.0 < res.done < 1.0)
        ref = self._exact(lam, q, psi, res.done * (-40j))
        self.assertLess(np.linalg.norm(res.psi - ref) / np.linalg.norm(ref), 1e-9)

        v = psi.copy()
        v[2] = np.inf
        self.assertEqual(komega.expm(h, v, -1j).status, 5)
        # the result itself overflows
        res = komega.expm(np.diag([1.0, 2.0]).astype(complex), np.array([0.0, 1.0]), 400.0)
        self.assertEqual(res.status, 5)

    def test_argument_checks(self):
        h, lam, q, psi = self._system()
        for kw in ({"mmax": 1}, {"mmax": 2.5}, {"itermax": 0}, {"tol": 0.0},
                   {"tol": float("nan")}, {"tol": float("inf")},
                   {"mmax": 2 ** 31 - 1}):
            with self.assertRaises(ValueError, msg=str(kw)):
                komega.expm(h, psi, -1j, **kw)
        with self.assertRaises(ValueError):
            komega.expm(h, psi, complex("nan"))
        with self.assertRaises(ValueError):
            komega.expm(h, psi.reshape(2, -1), -1j)

    def test_independent_of_an_active_solver(self):
        h, lam, q, psi = self._system()
        ref = komega.expm(h, psi, -3j)
        sol = komega.Solver("bicg")
        sol.init(len(psi), 1, np.array([3.0 + 1j]), 5, 1e-10)
        try:
            res = komega.expm(h, psi, -3j)
        finally:
            sol.finalize()
        self.assertEqual(np.abs(res.psi - ref.psi).max(), 0.0)


if __name__ == "__main__":
    unittest.main()
