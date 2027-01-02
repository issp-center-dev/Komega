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

    def test_accuracy_at_the_documented_sizes(self):
        """Exact pole models of sizes at which the manual reports small errors."""
        def worst(m, nl, nq, nmom):
            rng = np.random.default_rng(11)
            e = np.linspace(-0.8, 0.8, m)
            if nl == 1:
                u = np.ones((1, m), dtype=complex)
            else:
                u = (rng.standard_normal((nl, m)) + 1j * rng.standard_normal((nl, m))) / np.sqrt(2)
            z = komega.ss_points(nq, 0.0, 1.0)
            g = np.einsum("ai,bi,ij->abj", u, u.conj(), 1.0 / (z[None, :] - e[:, None]))
            out = komega.ss_eig(g, 0.0, 1.0, nmom)
            self.assertEqual(out.rank, m)
            self.assertEqual(len(out.eig), m)
            return np.abs(np.sort(out.eig.real) - e).max() + np.abs(out.eig.imag).max()
        # measured with OpenBLAS: 6e-15, 1e-12, and 3e-12 at worst for the
        # seeds 0..19 of the last case (4 eigenvalues per channel); the
        # singular values kept are >= 2e-5 of the largest, far from tol
        self.assertLess(worst(4, 1, 32, 8), 1e-12)
        self.assertLess(worst(6, 1, 64, 16), 1e-10)
        self.assertLess(worst(16, 4, 64, 16), 1e-9)

    def test_diagnose_sums_the_copies_of_a_degenerate_pole(self):
        h, lam, q, rng = self._hermitian()
        nl = 2
        v = rng.standard_normal((NDIM, nl)) + 1j * rng.standard_normal((NDIM, nl))
        center, radius = lam[8], 0.1
        z = komega.ss_points(32, center, radius)
        g = np.zeros((nl, nl, z.size), dtype=complex)
        for ib in range(nl):
            g[:, ib, :] = komega.solve("bicg", h, v[:, ib], z, left=v, threshold=1e-13).x
        out = komega.ss_eig(g, center, radius, 8)
        self.assertEqual(out.eig.size, 3)
        dg = komega.ss_diagnose(out.eig, out.weight, 1e-6, 1e-6)
        inside = np.flatnonzero(np.abs(lam - center) < radius)
        values = np.unique(lam[inside])
        self.assertEqual(dg.eig.size, values.size)            # 2 clusters
        self.assertEqual(dg.nchain, 0)
        self.assertEqual(sorted(np.bincount(dg.member).tolist()), [1, 2])
        for value in values:
            c = int(np.argmin(np.abs(dg.eig - value)))
            self.assertLess(abs(dg.eig[c] - value), 1e-8)
            sel = np.abs(lam - value) < 1e-12
            proj = (v.conj().T @ q[:, sel]) @ (q[:, sel].conj().T @ v)
            self.assertLess(np.abs(dg.weight[:, :, c] - proj).max(), 1e-8)
            self.assertEqual(dg.rank[c], sel.sum())            # 2 and 1
            sv = np.linalg.svd(dg.weight[:, :, c], compute_uv=False)
            self.assertLess(np.abs(dg.sv[:, c] - sv).max(), 1e-13 * sv[0])
            self.assertLess(dg.spread[c], 1e-7)
            self.assertGreater(dg.gap[c], 1e-3)
        # without the sum each copy has the rank 1
        apart = komega.ss_diagnose(out.eig, out.weight, 0.0, 1e-6)
        self.assertEqual(apart.eig.size, 3)
        self.assertEqual(apart.rank.tolist(), [1, 1, 1])
        # a distance larger than the separation merges different eigenvalues
        merged = komega.ss_diagnose(out.eig, out.weight, 2 * radius, 1e-6)
        self.assertEqual(merged.eig.size, 1)
        self.assertEqual(merged.rank.tolist(), [2])
        self.assertTrue(np.isinf(merged.gap[0]))
        self.assertGreater(merged.spread[0], 1e-3)

    def test_diagnose_rank_of_vectors_seeing_one_combination(self):
        """Two independent vectors with the same components in a degenerate
        pair: rank 1, although the pair is two-dimensional."""
        h, lam, q, rng = self._hermitian()
        v = rng.standard_normal((NDIM, 2)) + 1j * rng.standard_normal((NDIM, 2))
        pair = q[:, 8:10]
        # the second vector gets the components of the first one in the pair
        v[:, 1] += pair @ (pair.conj().T @ (v[:, 0] - v[:, 1]))
        self.assertGreater(np.linalg.svd(v, compute_uv=False)[1], 1.0)
        center, radius = lam[8], 0.02
        self.assertEqual(int(np.sum(np.abs(lam - center) < radius)), 2)
        z = komega.ss_points(32, center, radius)
        g = np.zeros((2, 2, z.size), dtype=complex)
        for ib in range(2):
            g[:, ib, :] = komega.solve("bicg", h, v[:, ib], z, left=v, threshold=1e-13).x
        out = komega.ss_eig(g, center, radius, 8)
        dg = komega.ss_diagnose(out.eig, out.weight, 1e-6, 1e-6)
        self.assertEqual(dg.eig.size, 1)
        self.assertEqual(dg.rank.tolist(), [1])
        proj = (v.conj().T @ pair) @ (pair.conj().T @ v)
        self.assertLess(np.abs(dg.weight[:, :, 0] - proj).max(), 1e-8)
        self.assertLess(dg.sv[1, 0], 1e-8 * dg.sv[0, 0])

    def test_diagnose_scalar_and_arguments(self):
        eig = np.array([0.3, 0.3 + 1e-9, 0.5])
        w = np.array([0.25, 0.75, 2.0])
        dg = komega.ss_diagnose(eig, w, 1e-6)
        self.assertEqual(dg.weight.shape, (2,))
        self.assertLess(np.abs(dg.weight - [1.0, 2.0]).max(), 1e-15)
        self.assertEqual(dg.member.tolist(), [0, 0, 1])
        self.assertEqual(dg.rank.tolist(), [1, 1])
        self.assertEqual(dg.eig[0], eig[1])         # the pole of the largest residue
        self.assertLess(np.abs(dg.gap - (0.5 - 0.3 - 1e-9)).max(), 1e-15)
        self.assertEqual(dg.nchain, 0)
        chain = komega.ss_diagnose(np.array([0.0, 0.6, 1.2]), np.ones(3), 1.0)
        self.assertEqual((chain.eig.size, chain.nchain), (1, 1))
        empty = komega.ss_diagnose(np.zeros(0), np.zeros((2, 2, 0)), 1e-6)
        self.assertEqual(empty.eig.size, 0)
        self.assertEqual(empty.weight.shape, (2, 2, 0))
        with self.assertRaises(ValueError):
            komega.ss_diagnose(eig, w, -1.0)
        with self.assertRaises(ValueError):
            komega.ss_diagnose(eig, w, 1e-6, tol=1.0)
        with self.assertRaises(ValueError):
            komega.ss_diagnose(eig, w[:2], 1e-6)
        with self.assertRaises(ValueError):
            komega.ss_diagnose(eig, np.array([0.25, np.nan, 2.0]), 1e-6)
        with self.assertRaises(ValueError):
            komega.ss_diagnose(eig, w, np.nan)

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


class TestKernelPolynomial(unittest.TestCase):
    """Chebyshev moments, spectral function and Green's function (KPM)."""

    EMIN, EMAX = 0.4, 2.1                # the eigenvalues are in [0.5, 2]

    @staticmethod
    def _hermitian(n=NDIM, seed=7):
        rng = np.random.default_rng(seed)
        q = _unitary(rng, n, True)
        lam = np.linspace(0.5, 2.0, n)
        b = rng.standard_normal(n) + 1j * rng.standard_normal(n)
        left = rng.standard_normal((n, 2)) + 1j * rng.standard_normal((n, 2))
        return (q * lam) @ q.conj().T, lam, q, b, left

    def _exact(self, lam, q, b, left, nmom, margin=0.01):
        a = 0.5 * (self.EMAX - self.EMIN) * (1 + margin)
        c = 0.5 * (self.EMAX + self.EMIN)
        t = np.cos(np.outer(np.arange(nmom), np.arccos((lam - c) / a)))   # (nmom, n)
        return ((left.conj().T @ q) * (q.conj().T @ b)) @ t.T            # (nl, nmom)

    def test_moments_against_eigendecomposition(self):
        h, lam, q, b, left = self._hermitian()
        mu = komega.kpm_moments(h, b, 40, self.EMIN, self.EMAX, left=left)
        ref = self._exact(lam, q, b, left, 40)
        self.assertEqual(mu.shape, (2, 40))
        self.assertLess(np.abs(mu - ref).max(), 1e-12 * np.abs(ref).max())

    def test_doubling_and_callable(self):
        h, lam, q, b, _ = self._hermitian()
        count = [0]

        def matvec(v):
            count[0] += 1
            return h @ v

        ref = self._exact(lam, q, b, b.reshape(-1, 1), 41)[0]
        mu = komega.kpm_moments(matvec, b, 40, self.EMIN, self.EMAX)
        self.assertEqual(count[0], 20)                 # two moments per product
        self.assertLess(np.abs(mu - ref[:40]).max(), 1e-12 * np.abs(ref).max())
        count[0] = 0
        mu = komega.kpm_moments(matvec, b, 41, self.EMIN, self.EMAX)   # odd: no doubling
        self.assertEqual(count[0], 40)
        self.assertLess(np.abs(mu - ref).max(), 1e-12 * np.abs(ref).max())

    def test_eigenvalue_outside_interval(self):
        h, _, _, b, _ = self._hermitian()
        with self.assertRaisesRegex(ValueError, "outside"):
            komega.kpm_moments(h, b, 400, self.EMIN, 1.8)
        # and the library is usable again
        komega.kpm_moments(h, b, 4, self.EMIN, self.EMAX)

    def test_coexists_with_a_solver(self):
        h, lam, q, b, left = self._hermitian()
        z = CMPLX_Z
        sol = komega.Solver("bicg")
        sol.init(NDIM, NDIM, z, 100, 1e-12)
        try:
            mu = komega.kpm_moments(h, b, 16, self.EMIN, self.EMAX, left=left)
        finally:
            sol.finalize()
        ref = self._exact(lam, q, b, left, 16)
        self.assertLess(np.abs(mu - ref).max(), 1e-12 * np.abs(ref).max())
        res = komega.solve("bicg", h, b, z)
        self.assertLess(np.abs(res.x - reference(h, b, z)).max(), TOL)

    def test_green_off_axis_is_the_resolvent(self):
        h, lam, q, b, left = self._hermitian()
        mu = komega.kpm_moments(h, b, 300, self.EMIN, self.EMAX, left=left)
        z = np.array([1.0 + 0.4j, 1.7 - 0.3j, 3.0, -0.5, 0.2 + 0.2j])
        g = komega.kpm_green(mu, self.EMIN, self.EMAX, z)
        ref = left.conj().T @ reference(h, b, z)
        self.assertLess(np.abs(g - ref).max(), 1e-9 * np.abs(ref).max())

    def test_dos_integrates_to_the_weights(self):
        h, lam, q, b, _ = self._hermitian()
        mu = komega.kpm_moments(h, b, 64, self.EMIN, self.EMAX)
        a = 0.5 * (self.EMAX - self.EMIN) * 1.01
        c = 0.5 * (self.EMAX + self.EMIN)
        m = 4000
        th = np.pi * (np.arange(m) + 0.5) / m
        e = c + a * np.cos(th)
        for kernel in ("jackson", "lorentz", "none"):
            dos = komega.kpm_dos(mu, self.EMIN, self.EMAX, e, kernel=kernel)
            self.assertLess(np.abs(dos.imag).max(), 1e-10 * np.abs(dos).max())
            # Chebyshev-Gauss quadrature of the integral over the energy
            total = (np.pi * a * np.sin(th) * dos.real).sum() / m
            self.assertAlmostEqual(total, np.vdot(b, b).real, places=10)
        dos = komega.kpm_dos(mu, self.EMIN, self.EMAX, e, kernel="jackson")
        self.assertGreater(dos.real.min(), -1e-12 * dos.real.max())
        g = komega.kpm_green(mu, self.EMIN, self.EMAX, e, kernel="jackson")
        self.assertLess(np.abs(-g.imag / np.pi - dos.real).max(), 1e-12 * dos.real.max())
        self.assertEqual(komega.kpm_dos(mu, self.EMIN, self.EMAX, [10.0, -10.0]).tolist(), [0, 0])

    def test_scale_of_the_vectors(self):
        """Products of the normalized vector: H b would underflow otherwise."""
        h, lam, q, b, left = self._hermitian()
        ref = self._exact(lam, q, b, left, 12)
        b0 = b.copy()
        for sh, sb, sl in ((1e-200, 1e-200, 1e200), (1e200, 1e200, 1e-200),
                           (1e-200, 1e200, 1.0), (1.0, 1e-200, 1e200)):
            mu = komega.kpm_moments(sh * h, sb * b, 12, sh * self.EMIN, sh * self.EMAX,
                                    left=sl * left)
            self.assertLess(np.abs(mu / (sb * sl) - ref).max(), 1e-12 * np.abs(ref).max())
        self.assertTrue((b == b0).all())               # the caller's vector is not rescaled
        # the reviewer's case: scalar H = r = 1e-200, l = 1e200, x = 1/2
        mu = komega.kpm_moments(np.array([[1e-200]]), np.array([1e-200]), 2, -2e-200, 2e-200,
                                margin=0.0, left=np.array([[1e200]]))
        self.assertLess(np.abs(mu[0] - [1.0, 0.5]).max(), 1e-14)

    def test_extreme_scales(self):
        """Results in the range of double although intermediate values are not."""
        # elements of b spanning 400 decades: the small one must survive
        mu = komega.kpm_moments(np.zeros((2, 2)), np.array([1e300, 1e-100]), 1, -1.0, 1.0,
                                margin=0.0, left=np.array([[0.0], [1e100]]))
        self.assertLess(abs(mu[0, 0] - 1.0), 1e-14)
        # 600 decades: no exponent keeps both the norm and the small element
        with self.assertRaisesRegex(ValueError, "NaN or Inf"):
            komega.kpm_moments(np.zeros((2, 2)), np.array([1e300, 1e-300]), 1, -1.0, 1.0,
                               margin=0.0, left=np.array([[0.0], [1e300]]))
        # g = mu / (a s) = 1e-200 / (1e-200 * 1e300); zeta = 1e400
        g = komega.kpm_green([1e-200], -1e-200, 1e-200, [1e100], margin=0.0)
        self.assertLess(abs(g[0] / 1e-300 - 1.0), 1e-14)
        g = komega.kpm_green([1e-100], -1e-200, 1e-200, [1e200], margin=0.0)
        self.assertLess(abs(g[0] / 1e-300 - 1.0), 1e-14)
        # w^3 underflows, 2 mu_3 w^3 / s does not
        g = komega.kpm_green([0.0, 0.0, 0.0, 1e308], -1.0, 1.0, [1e120], margin=0.0)
        self.assertLess(abs(g[0] / 2.5e-173 - 1.0), 1e-13)
        # 2 mu_1 overflows, the density does not
        d = komega.kpm_dos([1.5e308, 1.5e308], -1e10, 1e10, [3e9], kernel="none", margin=0.0)
        self.assertLess(abs(d[0] / (2.4e298 / (np.pi * np.sqrt(0.91))) - 1.0), 1e-14)
        # just below the real axis: the advanced value
        mu = np.array([1.0, 0.3, -0.2])
        for x in np.linspace(-0.99, 0.99, 199):
            gr = komega.kpm_green(mu, -1.0, 1.0, [x], kernel="jackson", margin=0.0)[0]
            ga = komega.kpm_green(mu, -1.0, 1.0, [x - 1e-20j], kernel="jackson", margin=0.0)[0]
            self.assertLess(abs(ga - gr.conjugate()), 1e-12 * abs(gr))

    # ---- independent references in decimal arithmetic (60 or 700 digits,
    #      no limit of the exponent that matters here) ----
    @staticmethod
    def _dec(x):
        from decimal import Decimal
        return Decimal(x)

    @staticmethod
    def _dec_ab(emin, emax):
        """a, b as the library computes them (margin = 0), as exact decimals."""
        from decimal import Decimal
        return Decimal(0.5 * emax - 0.5 * emin), Decimal(0.5 * emax + 0.5 * emin)

    @staticmethod
    def _dec_green(mu, a, b, z):
        """[mu_0 + 2 sum mu_n w^n] / (a s) and sum |terms| / (a |s|), with
        700 digits; the root with |w| <= 1 is found by comparing
        |zeta - s| and |zeta + s|, the retarded one for a real zeta in (-1, 1)."""
        from decimal import Decimal, getcontext
        # 700 digits: next to the real axis |zeta + s| and |zeta - s| differ
        # by Im zeta, which is down to 1e-300 here
        getcontext().prec = 700
        D = Decimal

        def mul(p, q):
            return (p[0] * q[0] - p[1] * q[1], p[0] * q[1] + p[1] * q[0])

        def div(p, q):
            d = q[0] * q[0] + q[1] * q[1]
            return ((p[0] * q[0] + p[1] * q[1]) / d, (p[1] * q[0] - p[0] * q[1]) / d)

        def cabs(p):
            return (p[0] * p[0] + p[1] * p[1]).sqrt()

        def csqrt(p):
            m = cabs(p)
            if m == 0:
                return (D(0), D(0))
            re = ((m + abs(p[0])) / 2).sqrt()
            im = abs(p[1]) / (2 * re)
            if p[0] < 0:
                re, im = im, re
            return (re, -im if p[1] < 0 else im)

        zeta = ((D(z.real) - b) / a, D(z.imag) / a)
        if zeta[1] == 0 and abs(zeta[0]) < 1:
            s = (D(0), (1 - zeta[0] * zeta[0]).sqrt())
        else:
            s = csqrt((zeta[0] * zeta[0] - zeta[1] * zeta[1] - 1, 2 * zeta[0] * zeta[1]))
            if cabs((zeta[0] + s[0], zeta[1] + s[1])) < cabs((zeta[0] - s[0], zeta[1] - s[1])):
                s = (-s[0], -s[1])
        # w = zeta - s as 1 / (zeta + s): the difference cancels far away
        w = div((D(1), D(0)), (zeta[0] + s[0], zeta[1] + s[1]))
        total, size, wn = (D(0), D(0)), D(0), (D(1), D(0))
        for n, m in enumerate(mu):
            t = mul((D(m.real), D(m.imag)), wn)
            c = 1 if n == 0 else 2
            total = (total[0] + c * t[0], total[1] + c * t[1])
            size += c * cabs(t)
            wn = mul(wn, w)
        den = (s[0] * a, s[1] * a)
        return div(total, den), size / cabs(den)

    def _check_against_decimal(self, func, mu, emin, emax, x, ref, size, label):
        """func(mu, ..., [x]) must be ref to 1e-11 size, or report the
        overflow, or be below the range if ref is."""
        from decimal import Decimal
        big, tiny = Decimal(2) ** 1024, Decimal(2) ** -1022
        mag = (ref[0] * ref[0] + ref[1] * ref[1]).sqrt()
        if max(abs(ref[0]), abs(ref[1])) >= big * (1 - Decimal(10) ** -10):
            if max(abs(ref[0]), abs(ref[1])) > big * (1 + Decimal(10) ** -10):
                with self.assertRaisesRegex(ValueError, "NaN or Inf", msg=label):
                    func(mu, emin, emax, [x], kernel="none", margin=0.0)
            return "overflow"
        got = func(mu, emin, emax, [x], kernel="none", margin=0.0)[0]
        err = ((Decimal(got.real) - ref[0]) ** 2 + (Decimal(got.imag) - ref[1]) ** 2).sqrt()
        # 1e-11 of the sum of the moduli of the terms (cancellation between
        # them is not the routine's), plus one unit of the subnormal numbers
        self.assertLessEqual(err, Decimal(10) ** -11 * size + Decimal(2) ** -1073, msg=label)
        return "subnormal" if mag < tiny else "normal"

    def test_green_random_against_decimal(self):
        """200 random (mu, a, b, z) with extreme exponents: same result as
        an evaluation with 700 digits, or the overflow is reported."""
        rng = np.random.default_rng(20261223)
        kinds = {"normal": 0, "subnormal": 0, "overflow": 0}
        ncase = 0
        while ncase < 200:
            a0 = 10.0 ** rng.uniform(-250, 250)
            b0 = a0 * rng.uniform(-3, 3) * rng.integers(0, 2)
            emin, emax = b0 - a0, b0 + a0
            a, b = self._dec_ab(emin, emax)
            kind = ncase % 5
            if kind == 0:        # far away, any direction
                zeta = 10.0 ** rng.uniform(0.5, 300) * np.exp(2j * np.pi * rng.uniform())
            elif kind == 1:      # near the interval
                zeta = rng.uniform(1.1, 3) * np.exp(2j * np.pi * rng.uniform())
            elif kind == 2:      # on it
                zeta = complex(rng.uniform(-0.99, 0.99))
            elif kind == 3:      # next to the real axis, either side, inside and outside
                zeta = complex(rng.uniform(-3, 3),
                               10.0 ** rng.uniform(-300, -5) * rng.choice([-1, 1]))
            else:                # real, outside
                zeta = complex(rng.choice([-1, 1]) * 10.0 ** rng.uniform(0.05, 200))
            with np.errstate(over="ignore", invalid="ignore"):
                z = complex(float(a) * zeta.real + float(b), float(a) * zeta.imag)
            x = float((self._dec(z.real) - b) / a)
            if not (np.isfinite(z.real) and np.isfinite(z.imag)) or abs(abs(x) - 1) < 0.01:
                continue
            nmom = int(rng.integers(1, 13))
            mu = np.zeros(nmom, dtype=complex)
            for n in range(nmom):
                if rng.uniform() < 0.3:
                    continue
                mu[n] = 10.0 ** rng.uniform(-300, 300) * rng.choice([-1, 1])
                if rng.uniform() < 0.5:
                    mu[n] *= np.exp(2j * np.pi * rng.uniform())
            ref, size = self._dec_green(mu, a, b, z)
            kinds[self._check_against_decimal(
                komega.kpm_green, mu, emin, emax, z, ref, size,
                "case %d: mu=%r emin=%r emax=%r z=%r" % (ncase, mu.tolist(), emin, emax, z))] += 1
            ncase += 1
        # all three outcomes occur
        self.assertGreater(kinds["normal"], 50)
        self.assertGreater(kinds["overflow"], 5)

    def test_dos_random_against_decimal(self):
        """The same for kpm_dos, with T_n(x) from the recurrence in decimals."""
        from decimal import Decimal, getcontext
        getcontext().prec = 60
        rng = np.random.default_rng(20261224)
        pi = Decimal("3.14159265358979323846264338327950288419716939937510582097494")
        kinds = {"normal": 0, "subnormal": 0, "overflow": 0}
        for ncase in range(200):
            a0 = 10.0 ** rng.uniform(-250, 250)
            b0 = a0 * rng.uniform(-3, 3) * rng.integers(0, 2)
            emin, emax = b0 - a0, b0 + a0
            a, b = self._dec_ab(emin, emax)
            e = float(b) + float(a) * rng.uniform(-0.99, 0.99)
            # the library takes x = e / a - b / a in double precision
            x = Decimal(e / float(a) - float(b) / float(a))
            nmom = int(rng.integers(1, 13))
            mu = np.zeros(nmom, dtype=complex)
            for n in range(nmom):
                if rng.uniform() < 0.3:
                    continue
                mu[n] = 10.0 ** rng.uniform(-300, 300) * np.exp(2j * np.pi * rng.uniform())
            t0, t1 = Decimal(1), x
            re = im = size = Decimal(0)
            for n in range(nmom):
                c = (1 if n == 0 else 2) * t0
                re += c * Decimal(mu[n].real)
                im += c * Decimal(mu[n].imag)
                size += abs(c) * (Decimal(mu[n].real) ** 2 + Decimal(mu[n].imag) ** 2).sqrt()
                t0, t1 = t1, 2 * x * t1 - t0
            den = pi * a * (1 - x * x).sqrt()
            kinds[self._check_against_decimal(
                komega.kpm_dos, mu, emin, emax, e, (re / den, im / den), size / den,
                "case %d: mu=%r emin=%r emax=%r e=%r" % (ncase, mu.tolist(), emin, emax, e))] += 1
        self.assertGreater(kinds["normal"], 50)
        self.assertGreater(kinds["overflow"], 5)

    def test_green_moments_of_different_sizes(self):
        """The cases of the review: a smaller moment or a later term dominates."""
        g = komega.kpm_green([1e-200, 1.0], -1.0, 1.0, [1e150], margin=0.0)
        self.assertLess(abs(g[0] / 1e-300 - 1.0), 1e-14)
        g = komega.kpm_green([1e-100, 1e308], -1e-200, 1e-200, [1e210], margin=0.0)
        self.assertLess(abs(g[0] - 1.01e-310), 1e-320)
        # Lorentz factor exp(-1500) on a moment of 1e308: representable
        d = komega.kpm_dos([0.0, 1e308], -1e-300, 1e-300, [5e-301], kernel="lorentz",
                           kparam=3000.0, margin=0.0)
        # 2 exp(-1500) 1e308 (1/2) / (pi 1e-300 sqrt(3/4)), compared by the logarithms
        logref = -1500.0 + 608 * np.log(10.0) - np.log(np.pi * np.sqrt(0.75))
        self.assertEqual(d[0].imag, 0.0)
        self.assertLess(abs(np.log(d[0].real) - logref), 1e-11)
        d = komega.kpm_dos([1e-300, 1e308], -1e-300, 1e-300, [0.0], kernel="lorentz",
                           kparam=3000.0, margin=0.0)
        self.assertLess(abs(d[0] * np.pi - 1.0), 1e-14)

    def test_lorentz_kernel_small_lambda(self):
        """g_n -> 1 - n / N for lambda -> 0 (was 0 / 0)."""
        n = 8
        e = [0.3]
        for m in range(n):
            mu = np.zeros(n)
            mu[m] = 1.0
            d0 = komega.kpm_dos(mu, -1.0, 1.0, e, kernel="none", margin=0.0)[0].real
            for lam in (1e-20, 1e-8, 1.0, 50.0, 800.0):
                d2 = komega.kpm_dos(mu, -1.0, 1.0, e, kernel="lorentz", kparam=lam,
                                    margin=0.0)[0].real
                u = 1.0 - m / n
                ref = np.exp(-lam * (1 - u)) * np.expm1(-2 * lam * u) / np.expm1(-2 * lam)
                self.assertLess(abs(d2 / d0 - ref), 1e-13 * ref + 1e-300)

    def test_argument_checks(self):
        h, _, _, b, left = self._hermitian()
        with self.assertRaises(ValueError):
            komega.kpm_moments(h, b, 8, 2.0, 1.0)
        with self.assertRaises(ValueError):
            komega.kpm_moments(h, b, 0, self.EMIN, self.EMAX)
        with self.assertRaises(ValueError):
            komega.kpm_moments(h, b, 8, self.EMIN, self.EMAX, margin=-1.0)
        bad = b.copy()
        bad[3] = np.nan
        with self.assertRaisesRegex(ValueError, "NaN"):
            komega.kpm_moments(h, bad, 8, self.EMIN, self.EMAX)
        mu = komega.kpm_moments(h, b, 8, self.EMIN, self.EMAX)
        with self.assertRaises(ValueError):
            komega.kpm_dos(mu, self.EMIN, self.EMAX, [1.0], kernel="gauss")
        # a number is not passed to C unless it is 0, 1 or 2: 2**32 would
        # wrap to 0 there and silently select "no kernel"
        for bad in (2 ** 32, 2 ** 32 + 1, 2 ** 31, -1, 3, -2 ** 32, 1.0, True, None,
                    np.int64(2 ** 32), np.float64(2.0)):
            for func in (komega.kpm_dos, komega.kpm_green):
                with self.assertRaisesRegex(ValueError, "kernel must be"):
                    func(mu, self.EMIN, self.EMAX, [1.0 + 0.5j] if func is komega.kpm_green
                         else [1.0], kernel=bad)
        for name, num in komega.KPM_KERNELS.items():
            for knum in (num, np.int32(num), np.int64(num)):
                self.assertEqual(
                    komega.kpm_dos(mu, self.EMIN, self.EMAX, [1.0], kernel=knum).tolist(),
                    komega.kpm_dos(mu, self.EMIN, self.EMAX, [1.0], kernel=name).tolist())
        for bad in (0, -1, 2 ** 31, 2 ** 32, 2 ** 32 + 8, 8.5, True):
            with self.assertRaises(ValueError):
                komega.kpm_moments(h, b, bad, self.EMIN, self.EMAX)
        with self.assertRaises(ValueError):
            komega.kpm_dos(mu, self.EMIN, self.EMAX, [1.0], kernel="lorentz", kparam=0.0)
        with self.assertRaises(ValueError):
            komega.kpm_dos(mu, self.EMIN, self.EMAX, [np.nan])
        a = 0.5 * (self.EMAX - self.EMIN) * 1.01
        c = 0.5 * (self.EMAX + self.EMIN)
        with self.assertRaisesRegex(ValueError, "singular"):
            komega.kpm_green(mu, self.EMIN, self.EMAX, [c + a])
        self.assertEqual(komega.kpm_green(mu, self.EMIN, self.EMAX, []).shape, (0,))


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
        # 1e+-250: the squares of the norms overflow and underflow
        for s in (1e30, 1e-30, 1e120, 1e250, 1e-250):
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

    def test_deflation_dependent_columns(self):
        """Columns which are dependent at the start: the solutions of the
        original columns; the solver without deflation refuses them."""
        h, rng = self._general(n=40)
        n = h.shape[0]
        b2 = rng.standard_normal((n, 2)) + 1j * rng.standard_normal((n, 2))
        b = np.column_stack([b2[:, 0], b2[:, 1], 2 * b2[:, 0] - 3j * b2[:, 1],
                             np.zeros(n), b2[:, 0]])
        left = rng.standard_normal((n, 3)) + 0j
        self.assertEqual(komega.solve_block(h, b, self.Z, left=left).status[1], 6)
        out = komega.solve_block(h, b, self.Z, left=left, deflation=True)
        self.assertIsInstance(out, komega.BlockDeflResult)
        self.assertTrue(out.converged, out.status)
        self.assertEqual((out.rank, out.width, out.deflated, out.restarts),
                         (2, 2, 0, 0))
        ref = self._dense(h, b, left, self.Z)
        self.assertLess(np.abs(out.x - ref).max() / np.abs(ref).max(), 1e-9)
        self.assertEqual(np.abs(out.x[:, 3, :]).max(), 0.0)      # zero column
        self.assertEqual(out.residual_col[3].max(), 0.0)
        self.assertLess(out.residual_col.max(), 1e-10)
        self.assertLess(out.dropped.max(), 1e-13)
        self.assertEqual(out.products, 2 * out.iterations)
        # the block of the two independent columns: the same numbers
        two = komega.solve_block(h, b2, self.Z, left=left)
        self.assertLessEqual(abs(two.iterations - out.iterations), 1)
        self.assertLess(np.abs(two.x - out.x[:, :2, :]).max() / np.abs(ref).max(), 1e-9)
        # full rank: the same numbers as without deflation, to the bit, as
        # long as nothing is left out (here the Krylov subspace is exhausted
        # in the last iteration: its residuals are rounding errors)
        b3 = rng.standard_normal((n, 3)) + 0j
        for itermax in (8, 0):
            plain = komega.solve_block(h, b3, self.Z, left=left, itermax=itermax)
            defl = komega.solve_block(h, b3, self.Z, left=left, itermax=itermax,
                                      deflation=True)
            self.assertEqual(plain.status, defl.status)
            self.assertEqual(plain.converged, itermax == 0)
            self.assertTrue(np.array_equal(plain.x, defl.x))
            if itermax:
                self.assertTrue(np.array_equal(plain.residual, defl.residual))
                self.assertEqual(defl.deflated, 0)
        self.assertEqual(defl.rank, 3)
        # B = 0
        out = komega.solve_block(h, np.zeros((n, 2)), self.Z, deflation=True)
        self.assertTrue(out.converged)
        self.assertEqual((out.rank, out.products, np.abs(out.x).max()), (0, 0, 0.0))

    def test_deflation_tolerance(self):
        """deftol: what is dropped is reported, it is part of the residual,
        and status 6 tells that it is above the threshold."""
        h, rng = self._general(n=40)
        n = h.shape[0]
        q = np.linalg.qr(rng.standard_normal((n, 2)) + 0j)[0]
        b = np.column_stack([q[:, 0], q[:, 0] + 1e-6 * q[:, 1]])
        left = np.eye(n)
        kept = komega.solve_block(h, b, self.Z, left=left, threshold=1e-9,
                                  deflation=True)
        self.assertEqual((kept.status[1], kept.rank), (0, 2))
        self.assertEqual(kept.dropped.max(), 0.0)
        out = komega.solve_block(h, b, self.Z, left=left, threshold=1e-9,
                                 deflation=True, deftol=1e-4)
        self.assertEqual((out.status[1], out.rank), (6, 1))
        self.assertFalse(out.converged)
        self.assertLess(abs(out.dropped[1] / 1e-6 - 1.0), 1e-6)
        self.assertEqual(out.dropped[0], 0.0)
        # x is the solution without what was dropped
        bc = np.column_stack([q[:, 0], q[:, 0]])
        ref = self._dense(h, bc, left, self.Z)
        self.assertLess(np.abs(out.x - ref).max() / np.abs(ref).max(), 1e-7)
        # the reported residual of the column bounds the true one
        for k, zk in enumerate(self.Z):
            true = np.linalg.norm(b - (zk * out.x[:, :, k] - h @ out.x[:, :, k]),
                                  axis=0) / np.linalg.norm(b, axis=0)
            self.assertTrue(np.all(true <= out.residual_col[:, k] + 1e-9))
        self.assertLess(abs(out.residual_col[1].min() / 1e-6 - 1.0), 1e-2)
        # a threshold above what was dropped: converged
        out = komega.solve_block(h, b, self.Z, left=left, threshold=1e-5,
                                 deflation=True, deftol=1e-4)
        self.assertEqual((out.status[1], out.rank), (0, 1))
        for bad in (-1e-3, 1.0, float("nan")):
            out = komega.solve_block(h, b, self.Z, deflation=True, deftol=bad)
            self.assertEqual(out.status[:2], (-1, 7))
        with self.assertRaises(ValueError):
            komega.solve_block(h, b, self.Z, deftol=1e-4)      # no deflation
        with self.assertRaises(ValueError):
            komega.solve_block(h, b, self.Z, deflation=True, deftol="1e-4")

    def test_deflation_in_iteration(self):
        """A column which is an eigenvector: its direction ends at once.
        Hermitian H: both blocks lose it (narrower blocks); general H:
        only the right block does (restart from the new right block)."""
        rng = np.random.default_rng(5)
        n = 40
        q = _unitary(rng, n, True)
        lam = np.linspace(0.5, 4.0, n)
        herm = (q * lam) @ q.conj().T
        herm = 0.5 * (herm + herm.conj().T)
        t = np.triu(0.3 * (rng.standard_normal((n, n)) + 1j * rng.standard_normal((n, n))), 1)
        gen = q @ (np.diag(lam) + t) @ q.conj().T       # q[:, 0]: right eigenvector
        for h, restarts in ((herm, 0), (gen, 1)):
            b = np.column_stack([q[:, 0], rng.standard_normal(n)]).astype(complex)
            self.assertEqual(komega.solve_block(h, b, self.Z).status[1], 6)
            calls = []

            def mv(v, h=h):
                calls.append(v.shape[1])
                return h @ v

            out = komega.solve_block(mv, b, self.Z, left=np.eye(n), Hdag=h.conj().T,
                                     threshold=1e-11, deflation=True)
            self.assertTrue(out.converged, out.status)
            self.assertEqual((out.rank, out.width, out.deflated), (2, 1, 1))
            self.assertGreaterEqual(out.restarts, restarts)
            one = komega.solve_block(h, b, self.Z, left=np.eye(n), itermax=1,
                                     threshold=1e-11, deflation=True)
            self.assertEqual((one.status[1], one.width, one.deflated, one.restarts,
                              one.last_change), (1, 1, 1, restarts, 1))
            ref = self._dense(h, b, np.eye(n), self.Z)
            self.assertLess(np.abs(out.x - ref).max() / np.abs(ref).max(), 1e-8)
            # the criterion of the solver, with the true residuals: Frobenius
            # norm of the residual block relative to that of B (the Hermitian
            # matrix is well conditioned: nothing but rounding errors is
            # allowed in addition; the Schur form is non-normal, see below)
            for iz, zk in enumerate(self.Z):
                true = (np.linalg.norm(b - (zk * out.x[:, :, iz] - h @ out.x[:, :, iz]))
                        / np.linalg.norm(b))
                self.assertLess(true, 1e-11 + (1e-13 if restarts == 0 else 1e-10),
                                (restarts, iz, true, out.residual[iz]))
                self.assertLess(out.residual[iz], 1e-11)
            # H is called with the columns in use only
            self.assertEqual(calls, [2] + [1] * (out.iterations - 1))
            self.assertEqual(out.products, sum(calls))

    def test_deflation_nonnormal(self):
        """Strongly non-normal H (Schur form with a full upper triangle),
        dependent right-hand sides, some of them in a small invariant
        subspace: the directions end at different iterations and the two
        blocks become nearly orthogonal now and then. This is a stress test
        with acceptance limits above the threshold of 1e-10, which the
        recurrences can not guarantee for such matrices: a solve which
        reports convergence must have an error below 1e-7 and a true
        residual of each column not more than 1e-8 above the reported one
        (without the restart at a near breakdown the errors reach 1e-1);
        a few may end with 1 or 6."""
        rs = np.random.RandomState(20270102)       # (a frozen stream)

        def cnormal(*shape):
            return rs.standard_normal(shape) + 1j * rs.standard_normal(shape)

        z = np.array([-3.0 + 1.0j, 1.0 + 3.0j, 7.0 - 1.0j, 1.0 - 3.5j, 2.0 + 0.5j])
        ntrial = 450
        nconv = 0
        for trial in range(ntrial):
            n = int(rs.randint(20, 50))
            s = int(rs.randint(2, 5))
            ninv = int(rs.randint(1, 4))
            q = np.linalg.qr(cnormal(n, n))[0]
            t = np.diag(np.linspace(0.3, 4.0, n)) + np.triu(0.3 * cnormal(n, n), 1)
            t[:ninv, :ninv] += 0.3 * cnormal(ninv, ninv)
            h = q @ t @ q.conj().T                 # q[:, :ninv]: right-invariant
            r = int(rs.randint(1, s + 1))
            base = cnormal(n, r)
            k = min(r, int(rs.randint(1, ninv + 1)))
            base[:, :k] = q[:, :ninv] @ cnormal(ninv, k)
            b = base @ cnormal(r, s)
            out = komega.solve_block(h, b, z, left=np.eye(n), itermax=600,
                                     threshold=1e-10, deflation=True)
            if not out.converged:
                self.assertIn(out.status[1], (1, 6), (trial, out.status))
                continue
            nconv += 1
            ref = self._dense(h, b, np.eye(n), z)
            self.assertLess(np.abs(out.x - ref).max() / np.abs(ref).max(), 1e-7,
                            (trial, out.iterations, out.restarts, out.deflated))
            bn = np.linalg.norm(b, axis=0)
            for iz, zk in enumerate(z):
                true = np.linalg.norm(b - (zk * out.x[:, :, iz] - h @ out.x[:, :, iz]),
                                      axis=0) / bn
                self.assertLess((true - out.residual_col[:, iz]).max(), 1e-8,
                                (trial, out.iterations, out.restarts, out.deflated))
        self.assertGreaterEqual(nconv, ntrial - 20)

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

    def test_arguments(self):
        # nothing may reach the library as a wrapped C int: 2**32 would be
        # itermax = 0 (no limit) and -(2**32) would pass as not negative
        hh, rng = self._general(n=12)
        bb = rng.standard_normal((12, 2)) + 0j
        calls = []
        counting = lambda v: (calls.append(1), hh @ v)[1]
        for bad in (2 ** 32, -(2 ** 32), 2 ** 31, -1, 2 ** 64 + 3, 2.5, True,
                    np.True_, "3", None, float("nan"), float("inf"), 1 + 0j,
                    [3]):
            with self.assertRaises(ValueError, msg=repr(bad)):
                komega.solve_block(counting, bb, self.Z, itermax=bad,
                                   Hdag=hh.conj().T)
        for bad in (True, np.False_, "1e-8", None, 1e-8 + 0j, [1e-8]):
            with self.assertRaises(ValueError, msg=repr(bad)):
                komega.solve_block(counting, bb, self.Z, threshold=bad,
                                   Hdag=hh.conj().T)
        with self.assertRaises(ValueError):
            komega.solve_block(counting, bb, np.reshape(self.Z, (1, -1)),
                               Hdag=hh.conj().T)
        with self.assertRaises(ValueError):
            komega.solve_block(counting, bb, [], Hdag=hh.conj().T)
        with self.assertRaises(ValueError):
            komega.solve_block(counting, np.zeros((12, 0)), self.Z,
                               Hdag=hh.conj().T)
        self.assertEqual(calls, [])                 # refused before any work
        # ... and the solver is not left busy; integers of other types pass
        ref = komega.solve_block(hh, bb, self.Z, itermax=3)
        self.assertEqual(ref.status[:2], (-3, 1))
        for good in (np.int64(3), 3.0, np.float64(3.0)):
            out = komega.solve_block(hh, bb, self.Z, itermax=good)
            self.assertEqual(out.status, ref.status)
        out = komega.solve_block(hh, bb, self.Z, itermax=0,
                                 threshold=np.float32(1e-10))
        self.assertTrue(out.converged, out.status)
        out = komega.solve_block(hh, bb, self.Z, itermax=2 ** 31 - 1)
        self.assertTrue(out.converged, out.status)
        for bad in (float("nan"), float("inf"), -1e-300):   # by the library
            out = komega.solve_block(hh, bb, self.Z, threshold=bad)
            self.assertEqual(out.status[:2], (-1, 7), repr(bad))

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
