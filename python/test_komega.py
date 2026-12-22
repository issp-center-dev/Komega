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


class TestBlockBiCG(unittest.TestCase):
    """Shifted block BiCG (libkomega_block) against dense solutions."""

    Z = np.array([-3.0 + 1.0j, 1.0 + 3.0j, 6.0 - 1.0j, 1.0 - 3.5j])

    @classmethod
    def setUpClass(cls):
        try:
            komega.load_block()
        except OSError as exc:           # no libkomega_block or no LAPACK
            raise unittest.SkipTest("libkomega_block not loadable: %s" % exc)

    @staticmethod
    def _general(n=60, seed=11):
        rng = np.random.default_rng(seed)
        h = np.diag(np.linspace(0.0, 2.0, n)) + 0.5 / np.sqrt(n) * (
            rng.standard_normal((n, n)) + 1j * rng.standard_normal((n, n)))
        return h, rng

    @staticmethod
    def _dense(h, b, left, z):
        n = h.shape[0]
        return np.stack([left.conj().T @ np.linalg.solve(zk * np.eye(n) - h, b)
                         for zk in z], axis=2)

    def test_dense(self):
        h, rng = self._general()
        n = h.shape[0]
        for nrhs in (1, 2, 4):
            b = rng.standard_normal((n, nrhs)) + 1j * rng.standard_normal((n, nrhs))
            left = rng.standard_normal((n, 3)) + 1j * rng.standard_normal((n, 3))
            out = komega.solve_block(h, b, self.Z, left=left, threshold=1e-12)
            ref = self._dense(h, b, left, self.Z)
            self.assertTrue(out.converged, out.status)
            self.assertEqual(out.x.shape, (3, nrhs, self.Z.size))
            self.assertLess(np.abs(out.x - ref).max() / np.abs(ref).max(), 1e-10)
            self.assertLessEqual(out.residual.max(), 1e-12)

    def test_no_stagnation(self):
        # Without the second biorthogonalization pass of the new block the
        # residual stops decreasing at 1e-8 ... 1e-5 in about a third of
        # these cases (W^dagger V has a condition number of 1e4 ... 1e6).
        n = 200
        rng = np.random.default_rng(5)
        for trial in range(8):
            nrhs = 3 + 2 * (trial % 2)
            h = np.diag(np.linspace(0.0, 2.0, n)) + 0.5 / np.sqrt(n) * (
                rng.standard_normal((n, n)) + 1j * rng.standard_normal((n, n)))
            b = rng.standard_normal((n, nrhs)) + 1j * rng.standard_normal((n, nrhs))
            z = rng.uniform(-1, 3, 4) + 1j * rng.uniform(1.5, 3, 4)
            out = komega.solve_block(h, b, z, itermax=100, threshold=1e-10)
            self.assertTrue(out.converged, (trial, out.status, out.residual))
            self.assertLess(out.iterations, 40)

    def test_reported_residual_is_the_true_one(self):
        h, rng = self._general()
        n = h.shape[0]
        b = rng.standard_normal((n, 3)) + 1j * rng.standard_normal((n, 3))
        out = komega.solve_block(h, b, self.Z, left=np.eye(n), threshold=1e-9)
        self.assertTrue(out.converged, out.status)
        for k, zk in enumerate(self.Z):
            true = np.linalg.norm(b - (zk * np.eye(n) - h) @ out.x[:, :, k])
            self.assertLess(abs(true / np.linalg.norm(b) - out.residual[k]),
                            1e-12)

    def test_one_rhs_agrees_with_bicg(self):
        h, rng = self._general()
        n = h.shape[0]
        b = rng.standard_normal(n) + 1j * rng.standard_normal(n)
        b /= np.linalg.norm(b)
        left = rng.standard_normal((n, 2)) + 1j * rng.standard_normal((n, 2))
        out = komega.solve_block(h, b[:, None], self.Z, left=left)
        one = komega.solve("bicg", h, b, self.Z, left=left, threshold=1e-12)
        self.assertTrue(out.converged and one.converged)
        self.assertLess(np.abs(out.x[:, 0, :] - one.x).max(), 1e-10)

    def test_callable_and_shadow(self):
        h, rng = self._general()
        n = h.shape[0]
        b = rng.standard_normal((n, 2)) + 0j
        sh = rng.standard_normal((n, 2)) + 1j * rng.standard_normal((n, 2))
        hd = h.conj().T
        out = komega.solve_block(lambda v: h @ v, b, self.Z, shadow=sh,
                                 Hdag=lambda v: hd @ v)
        ref = self._dense(h, b, b, self.Z)
        self.assertTrue(out.converged, out.status)
        self.assertLess(np.abs(out.x - ref).max() / np.abs(ref).max(), 1e-10)
        with self.assertRaises(ValueError):
            komega.solve_block(lambda v: h @ v, b, self.Z)

    def test_scale(self):
        h, rng = self._general(n=40)
        b = rng.standard_normal((40, 2)) + 1j * rng.standard_normal((40, 2))
        ref = self._dense(h, b, b, self.Z)
        it0 = komega.solve_block(h, b, self.Z).iterations
        for s in (1e30, 1e-30, 1e120):
            out = komega.solve_block(h, s * b, self.Z)        # x scales as s^2
            self.assertTrue(out.converged, out.status)
            self.assertEqual(out.iterations, it0)
            self.assertLess(np.abs(out.x / s / s - ref).max() / np.abs(ref).max(), 1e-10)
        for s in (1e30, 1e-30, 1e120):
            out = komega.solve_block(s * h, b, s * self.Z)    # x scales as 1/s
            self.assertTrue(out.converged, out.status)
            self.assertEqual(out.iterations, it0)
            self.assertLess(np.abs(out.x * s - ref).max() / np.abs(ref).max(), 1e-10)

    def test_dependent_block(self):
        h, rng = self._general(n=30)
        b = rng.standard_normal((30, 1)) + 0j
        out = komega.solve_block(h, np.hstack([b, 2.0 * b]), self.Z)
        self.assertEqual(out.status[:2], (-1, 6))
        self.assertFalse(out.converged)
        out = komega.solve_block(h, np.zeros((30, 2)), self.Z)
        self.assertEqual(out.status[:2], (-1, 6))
        # a column which is an eigenvector: its direction ends at once
        w, u = np.linalg.eig(h)
        bb = np.column_stack([u[:, 3], rng.standard_normal(30)])
        out = komega.solve_block(h, bb, self.Z)
        self.assertEqual(out.status[1], 6)
        # the solver is free again
        out = komega.solve_block(h, b, self.Z)
        self.assertTrue(out.converged)

    def test_failures(self):
        h = np.diag([1.0, 3.0]).astype(complex)
        b = np.ones((2, 1), dtype=complex)
        out = komega.solve_block(h, b, [0.5j, 2.0, -1.0])      # u_1 = 2 - 2
        self.assertEqual(out.status, (-1, 2, 2))
        self.assertEqual(np.abs(out.x).max(), 0.0)
        out = komega.solve_block(h, np.array([[1.0], [0.0]]), [0.5j],
                                 shadow=np.array([[0.0], [1.0]]))
        self.assertEqual(out.status[:2], (-1, 4))
        out = komega.solve_block(h, np.array([[1.0], [np.nan]]), [0.5j])
        self.assertEqual(out.status[:2], (-1, 5))
        hh, rng = self._general(n=40)
        bb = rng.standard_normal((40, 2)) + 0j
        out = komega.solve_block(hh, bb, self.Z, itermax=3)
        self.assertEqual(out.status[:2], (-3, 1))
        self.assertFalse(out.converged)
        self.assertTrue(np.all(out.residual > 1e-12))
        out = komega.solve_block(hh, bb, self.Z, threshold=-1.0)
        self.assertEqual(out.status[:2], (-1, 7))
        with self.assertRaises(ValueError):
            komega.solve_block(hh, bb[:, 0], self.Z)
        with self.assertRaises(ValueError):
            komega.solve_block(hh, bb, self.Z, left=np.ones((3, 1)))

    def test_degenerate_eigenvalues_with_ss(self):
        try:
            komega.load_ss()
        except OSError as exc:
            raise unittest.SkipTest("libkomega_ss not loadable: %s" % exc)
        # a threefold eigenvalue and a single one inside the circle, the
        # rest of the spectrum well away from it, so that the block solver
        # converges long before the space (n = 240) is exhausted
        n = 240
        rng = np.random.default_rng(7)
        q = _unitary(rng, n, True)
        lam = np.linspace(2.0, 4.0, n)
        lam[9] = lam[10] = lam[11] = 1.0             # three times degenerate
        lam[12] = 1.1
        h = (q * lam) @ q.conj().T
        b = rng.standard_normal((n, 3)) + 1j * rng.standard_normal((n, 3))
        center, radius = 1.0, 0.3
        inside = np.flatnonzero(np.abs(lam - center) < radius)
        z = komega.ss_points(48, center, radius)
        out = komega.solve_block(h, b, z, threshold=1e-13)
        self.assertTrue(out.converged, out.status)
        self.assertLess(3 * out.iterations, n // 2)
        ss = komega.ss_eig(out.x, center, radius, 8)
        self.assertEqual(ss.eig.size, inside.size)
        self.assertLess(np.abs(np.sort(ss.eig.real) - np.sort(lam[inside])).max(), 1e-9)
        self.assertEqual(int(np.sum(np.abs(ss.eig - lam[10]) < 1e-8)), 3)
        # the weights of the three copies add up to the projector
        sel = np.abs(ss.eig - lam[10]) < 1e-8
        proj = b.conj().T @ q[:, 9:12] @ q[:, 9:12].conj().T @ b
        wsum = ss.weight[..., sel].sum(axis=-1)
        self.assertLess(np.abs(wsum - proj).max(), 1e-8)


if __name__ == "__main__":
    unittest.main()
