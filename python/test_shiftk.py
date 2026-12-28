#!/usr/bin/env python3
"""Tests of libshiftk and of its Python front end (shiftk.py).

    python3 test_shiftk.py -v

Environment (all optional in a build tree):
``SHIFTK_LIB``, ``KOMEGA_LIB``, ``KOMEGA_BLAS`` ... : the libraries (see
shiftk.py and komega.py); ``SHIFTK_EXE`` : ShiftK.out, for the comparison of
the two front ends (default: ``<repo>/app/src/ShiftK.out``; these tests are
skipped when it does not exist and ``SHIFTK_EXE`` is not set);
``SHIFTK_SAMPLE`` : the sample directory (default ``<repo>/app/sample``).
"""
import contextlib
import os
import shutil
import subprocess
import sys
import tempfile
import unittest

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

# The command is run in temporary directories: make the paths absolute.
for _var in ("SHIFTK_LIB", "KOMEGA_LIB", "KOMEGA_BLAS", "KOMEGA_LAPACK",
             "KOMEGA_SS_LIB", "SHIFTK_SAMPLE"):
    if os.environ.get(_var) and os.path.exists(os.environ[_var]):
        os.environ[_var] = os.path.abspath(os.environ[_var])

import komega          # noqa: E402
import shiftk          # noqa: E402
import shiftk_tool     # noqa: E402

SAMPLE = os.environ.get("SHIFTK_SAMPLE") or os.path.join(HERE, "..", "app", "sample")
EXE = os.environ.get("SHIFTK_EXE") or os.path.join(HERE, "..", "app", "src", "ShiftK.out")
EXE_REQUIRED = bool(os.environ.get("SHIFTK_EXE"))
EXE = os.path.abspath(EXE)
FILES = ("zvo_Ham.dat", "zvo_Excited.dat")


def copy_sample(name, dst):
    """Copy the files (not the modes: the source may be read-only)."""
    src = os.path.join(SAMPLE, name)
    os.makedirs(dst, exist_ok=True)
    for f in os.listdir(src):
        if os.path.isfile(os.path.join(src, f)):
            shutil.copyfile(os.path.join(src, f), os.path.join(dst, f))


def run_front(front, work, namelist, *options):
    """Run ShiftK.out ("exe") or shiftk.py ("py") in ``work``; return stdout."""
    if front == "exe":
        cmd = [EXE, namelist]
    else:
        cmd = [sys.executable, os.path.join(HERE, "shiftk.py"), namelist] + list(options)
    r = subprocess.run(cmd, cwd=work, text=True, stdout=subprocess.PIPE,
                       stderr=subprocess.STDOUT)
    if r.returncode != 0:
        raise AssertionError("%s failed (%d):\n%s" % (cmd, r.returncode, r.stdout[-3000:]))
    return r.stdout


def read_g(path):
    a = np.loadtxt(path, ndmin=2)
    return a[:, 0] + 1j * a[:, 1], a[:, 2] + 1j * a[:, 3]


def dense_g(H, b, z):
    return shiftk_tool.reference(H, b, np.asarray(z).reshape(-1))


def dense_h(n):
    """The Hamiltonian of the library as a dense matrix."""
    H = np.zeros((n, n), dtype=complex)
    for i in range(n):
        e = np.zeros(n, dtype=complex)
        e[i] = 1.0
        H[:, i] = shiftk.ham_prod(e)
    return H


@contextlib.contextmanager
def workdir(sample=None):
    """A temporary directory (with the files of a sample) as the cwd."""
    old = os.getcwd()
    with tempfile.TemporaryDirectory() as tmp:
        if sample:
            copy_sample(sample, tmp)
        os.chdir(tmp)
        try:
            yield tmp
        finally:
            os.chdir(old)
            # whatever the test did, leave the library free for the next one
            shiftk.finalize()


def need_exe(test):
    if not os.path.exists(EXE):
        if EXE_REQUIRED:
            test.fail("SHIFTK_EXE=%s does not exist" % EXE)
        test.skipTest("ShiftK.out not built")


#: one unit of the last digit of the 5-digit output files, relative to max|G|
DIGIT = 2e-4


class FrontEnds(unittest.TestCase):
    """shiftk.py writes what ShiftK.out writes, and both agree with dense solves."""

    def both(self, sample):
        need_exe(self)
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        out = {}
        for front in ("exe", "py"):
            work = os.path.join(tmp.name, front)
            copy_sample(sample, work)
            out[front] = (work, run_front(front, work, "namelist.def"))
        return out

    def check_from_file(self, sample):
        out = self.both(sample)
        for f in ("output/dynamicalG.dat", "output/TriDiagComp.dat",
                  "output/ResVec.dat0", "residual.dat"):
            with open(os.path.join(out["exe"][0], f), "rb") as a, \
                    open(os.path.join(out["py"][0], f), "rb") as b:
                self.assertEqual(a.read(), b.read(), "%s differs" % f)
        # the messages of the calculation are the same lines
        cut = out["exe"][1].index("#####  Done  #####")
        self.assertEqual(out["exe"][1][:cut].split(), out["py"][1][:cut].split())
        self.assertEqual(shiftk_tool.check_dir(out["py"][0], 1e-4), 0)

    def test_from_file(self):
        self.check_from_file("from_file")

    def test_chain_real(self):
        self.check_from_file("chain_real")

    def test_chain_complex(self):
        self.check_from_file("chain_complex")

    def test_denovo(self):
        # the ground state starts from unseeded random numbers: G is the same
        # only up to the convergence, i.e. to the last digit of the file
        out = self.both("denovo")
        z1, g1 = read_g(os.path.join(out["exe"][0], "output", "dynamicalG.dat"))
        z2, g2 = read_g(os.path.join(out["py"][0], "output", "dynamicalG.dat"))
        scale = np.abs(g1).max()
        self.assertEqual(g1.shape, (100,))
        self.assertLess(np.abs(z1 - z2).max(), DIGIT * max(1.0, np.abs(z1).max()))
        self.assertLess(np.abs(g1 - g2).max(), DIGIT * scale)
        # dense reference with the matrix and the vector of the library
        with workdir("denovo") as tmp:
            shiftk.init(os.path.join(tmp, "log"))
            shiftk.setup("namelist.def")
            inf = shiftk.info()
            self.assertEqual((inf.ndim, inf.bicg, inf.nomega), (16, True, 100))
            z = shiftk.get_z()
            H = dense_h(inf.ndim)
            self.assertLess(np.abs(H - H.conj().T).max(), 1e-14)
            ref = dense_g(H, shiftk.get_rhs(), z)
            emin, emax = shiftk.energy_range()
            ev = np.linalg.eigvalsh(H)
            self.assertLess(abs(emin - ev[0]) + abs(emax - ev[-1]), 1e-4)
            shiftk.finalize()
        self.assertLess(np.abs(z - z2).max(), DIGIT * max(1.0, np.abs(z).max()))
        self.assertLess(np.abs(ref - g2).max(), DIGIT * scale)


class Restart(unittest.TestCase):
    """restart / recalc (sample "restart") against an uninterrupted run."""

    def steps(self, front):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        work = tmp.name
        copy_sample("restart", work)
        H = shiftk_tool.read_hamiltonian(os.path.join(work, FILES[0]))
        b = shiftk_tool.read_vector(os.path.join(work, FILES[1]))
        out1 = run_front(front, work, "step1.def")
        self.assertIn("Not Converged in iteration", out1)
        _, g1 = read_g(os.path.join(work, "output", "dynamicalG.dat"))
        out2 = run_front(front, work, "step2.def")
        self.assertIn("Converged in iteration", out2)
        self.assertNotIn("Not Converged", out2)
        z2, g2 = read_g(os.path.join(work, "output", "dynamicalG.dat"))
        with open(os.path.join(work, "output", "ResVec.dat0"), "rb") as f:
            resvec = f.read()
        ref2 = dense_g(H, b, z2)
        scale = np.abs(ref2).max()
        # the interrupted run is not converged, the continued one is
        self.assertGreater(np.abs(g1 - ref2).max(), 100 * DIGIT * scale)
        self.assertLess(np.abs(g2 - ref2).max(), DIGIT * scale)
        # recalc: other frequencies, no iteration, restart files untouched
        out3 = run_front(front, work, "step3.def")
        self.assertNotIn("Iteration  #####\n\n    iter status1 status2 status3      "
                         "Residual       Proj. Res.\n       1", out3)
        z3, g3 = read_g(os.path.join(work, "output", "dynamicalG.dat"))
        self.assertEqual(z3.size, 61)
        self.assertLess(np.abs(g3 - dense_g(H, b, z3)).max(), DIGIT * scale)
        with open(os.path.join(work, "output", "ResVec.dat0"), "rb") as f:
            self.assertEqual(f.read(), resvec)
        # uninterrupted run of the same frequencies as step 2
        with open(os.path.join(work, "step2.def")) as f:
            text = f.read().replace('"restart"', '"normal"')
        with open(os.path.join(work, "full.def"), "w") as f:
            f.write(text)
        run_front(front, work, "full.def")
        _, gf = read_g(os.path.join(work, "output", "dynamicalG.dat"))
        self.assertLess(np.abs(g2 - gf).max(), DIGIT * scale)
        return g1, g2, g3

    def test_python(self):
        self.steps("py")

    def test_both_front_ends(self):
        need_exe(self)
        for a, b in zip(self.steps("exe"), self.steps("py")):
            self.assertTrue(np.array_equal(a, b))

    def generated(self, front):
        """Restart of a run whose right-hand side vector was generated.

        The first run is cut after 1 iteration, which also cuts the LOBPCG
        iteration: its vector is not the converged ground state which the
        second run computes. The restart must continue with the saved one.
        """
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        work = tmp.name
        with open(os.path.join(SAMPLE, "denovo", "namelist.def")) as f:
            text = f.read()
        for old in ("!  omegamin = (-2d0, 0.1d0)", "!  omegamax = ( 1d0, 0.1d0)",
                    "maxloops = 100", '"normal"'):
            self.assertIn(old, text)
        text = text.replace("!  omegamin = (-2d0, 0.1d0)", "  omegamin = (-2d0, 0.1d0)")
        text = text.replace("!  omegamax = ( 1d0, 0.1d0)", "  omegamax = ( 1d0, 0.1d0)")
        with open(os.path.join(work, "gen1.def"), "w") as f:
            f.write(text.replace("maxloops = 100", "maxloops = 1"))
        with open(os.path.join(work, "gen2.def"), "w") as f:
            f.write(text.replace('"normal"', '"restart"'))
        z = shiftk_tool.frequencies(shiftk_tool.read_namelist(os.path.join(work, "gen1.def")))
        self.assertIn("Not Converged in iteration", run_front(front, work, "gen1.def"))
        b = shiftk_tool.read_vector(os.path.join(work, "output", "RHSVec.dat0"))
        out = run_front(front, work, "gen2.def")
        self.assertIn("Input Restart RHS Vector", out)
        self.assertNotIn("Not Converged", out)
        _, g = read_g(os.path.join(work, "output", "dynamicalG.dat"))
        with workdir() as tmp2:
            shiftk.init(os.path.join(tmp2, "log"))
            shiftk.set_ham_chain(nsite=4, Jx=1.0, Jy=0.0, Jz=1.0, Dz=1.0)
            H = dense_h(16)
            shiftk.set_rhs_ground()
            bnew = shiftk.get_rhs()
            shiftk.finalize()
        ref = dense_g(H, b, z)
        scale = np.abs(ref).max()
        self.assertLess(np.abs(g - ref).max(), DIGIT * scale)
        # the test distinguishes the two vectors: with the regenerated one
        # (what the restart used before the vector was saved) G is different
        self.assertGreater(np.abs(dense_g(H, bnew, z) - ref).max(), 20 * DIGIT * scale)
        # without the saved vector the restart is refused
        os.remove(os.path.join(work, "output", "RHSVec.dat0"))
        cmd = [EXE, "gen2.def"] if front == "exe" else \
            [sys.executable, os.path.join(HERE, "shiftk.py"), "gen2.def"]
        r = subprocess.run(cmd, cwd=work, text=True, stdout=subprocess.PIPE,
                           stderr=subprocess.STDOUT)
        self.assertEqual(r.returncode, 1)
        self.assertIn("Cannot read output/RHSVec.dat0", r.stdout)

    def test_generated_rhs_python(self):
        self.generated("py")

    def test_generated_rhs_executable(self):
        need_exe(self)
        self.generated("exe")

    def test_generated_rhs_module(self):
        with workdir() as tmp:
            z = np.linspace(-3.0, 3.0, 7) + 0.1j
            log = os.path.join(tmp, "log")
            shiftk.init(log)
            shiftk.set_ham_chain(nsite=4, Jx=1.0, Jy=0.0, Jz=1.0, Dz=1.0)
            H = dense_h(16)
            shiftk.set_cg(maxloops=2, convfactor=10)
            shiftk.set_rhs_ground()            # LOBPCG cut after 2 iterations
            b = shiftk.get_rhs()
            self.assertFalse(shiftk.green(z, outrestart=True).converged)
            shiftk.finalize()
            shiftk.init(log)                   # as in another run
            shiftk.set_ham_chain(nsite=4, Jx=1.0, Jy=0.0, Jz=1.0, Dz=1.0)
            shiftk.set_cg(maxloops=100, convfactor=10)
            shiftk.set_rhs_ground()
            self.assertGreater(np.abs(shiftk.get_rhs() - b).max(), 1e-3)
            res = shiftk.green(z, mode="restart")
            self.assertTrue(res.converged)
            self.assertLess(np.abs(shiftk.get_rhs() - b).max(), 1e-14)
            self.assertLess(np.abs(res.g - dense_g(H, b, z)).max(), 1e-8)
            # a vector given by the caller is not replaced
            shiftk.set_rhs(2.0 * b)
            shiftk.green(z, mode="restart")
            self.assertTrue(np.array_equal(shiftk.get_rhs(), 2.0 * b))
            os.remove(os.path.join("output", "RHSVec.dat0"))
            shiftk.set_rhs_ground()
            with self.assertRaises(shiftk.ShiftKError) as cm:
                shiftk.green(z, mode="restart")
            self.assertEqual(cm.exception.code, 4)
            shiftk.finalize()

    def test_module(self):
        with workdir("restart") as tmp:
            H = shiftk_tool.read_hamiltonian(FILES[0])
            b = shiftk_tool.read_vector(FILES[1])
            z = np.linspace(-3.0, 3.0, 13) + 0.1j
            ref = dense_g(H, b, z)
            shiftk.init(os.path.join(tmp, "log"))
            shiftk.set_ham_file(FILES[0])
            shiftk.set_rhs_file(FILES[1])
            shiftk.set_cg(maxloops=5, convfactor=10)
            r1 = shiftk.green(z, outrestart=True)
            self.assertFalse(r1.converged)
            self.assertEqual(r1.iterations, 5)
            self.assertFalse(os.path.exists("residual.dat"))
            shiftk.set_cg(maxloops=100, convfactor=10)
            r2 = shiftk.green(z, mode="restart", outrestart=True)
            self.assertTrue(r2.converged)
            self.assertGreater(r2.iterations, 5)
            self.assertLess(np.abs(r2.g - ref).max(), 1e-8)
            self.assertGreater(np.abs(r1.g - ref).max(), 1e-3)
            full = shiftk.green(z)
            self.assertLess(np.abs(r2.g - full.g).max(), 1e-8)
            z3 = np.linspace(-1.0, 2.0, 7).reshape(7, 1) + 0.05j
            r3 = shiftk.green(z3, mode="recalc")
            self.assertEqual(r3.g.shape, (7, 1))
            self.assertIsNone(r3.converged)
            self.assertLess(np.abs(r3.g.ravel() - dense_g(H, b, z3)).max(), 1e-8)
            shiftk.finalize()


class Methods(unittest.TestCase):
    """--method kpm / ss against komega.py called with a dense matrix."""

    def test_kpm(self):
        for sample in ("chain_real", "chain_complex"):
            with workdir(sample) as work:
                H = shiftk_tool.read_hamiltonian(FILES[0])
                b = shiftk_tool.read_vector(FILES[1])
                run_front("py", work, "namelist.def", "--method", "kpm",
                          "--nmom", "400", "--kernel", "jackson")
                z, g = read_g(os.path.join("output", "dynamicalG_kpm.dat"))
                with open(os.path.join("output", "kpm_moments.dat")) as f:
                    head = f.readline().replace(",", " ").split()
                emin, emax = float(head[3]), float(head[6])
                mom = np.loadtxt(os.path.join("output", "kpm_moments.dat"))
                ev = np.linalg.eigvalsh(H)
                self.assertLess(abs(emin - ev[0]) + abs(emax - ev[-1]), 1e-6)
                mu = komega.kpm_moments(H, b, 400, emin, emax)
                self.assertEqual(mom.shape, (400, 3))
                self.assertLess(np.abs(mom[:, 1] + 1j * mom[:, 2] - mu).max(), 1e-10)
                ref = komega.kpm_green(mu, emin, emax, z, kernel="jackson")
                self.assertLess(np.abs(g - ref).max(), 1e-8)
                # and it is the Green's function: z has Im z = 0.1
                self.assertLess(np.abs(g - dense_g(H, b, z)).max(),
                                0.05 * np.abs(g).max())

    def test_kpm_module(self):
        with workdir("chain_complex") as tmp:
            H = shiftk_tool.read_hamiltonian(FILES[0])
            b = shiftk_tool.read_vector(FILES[1])
            z = np.linspace(-3.0, 3.0, 9) + 0.2j
            shiftk.init(os.path.join(tmp, "log"))
            shiftk.set_ham_file(FILES[0])
            shiftk.set_rhs_file(FILES[1])
            res = shiftk.kpm(z, nmom=600, emin=-2.5, emax=2.5)
            self.assertEqual((res.emin, res.emax), (-2.5, 2.5))
            self.assertLess(np.abs(res.g - dense_g(H, b, z)).max(), 1e-6)
            shiftk.finalize()

    def test_ss(self):
        for sample in ("chain_real", "chain_complex"):
            with workdir(sample) as work:
                H = shiftk_tool.read_hamiltonian(FILES[0])
                b = shiftk_tool.read_vector(FILES[1])
                out = run_front("py", work, "namelist.def", "--method", "ss",
                                "--center", "-0.1", "--radius", "0.45", "--nq", "32")
                self.assertNotIn("WARNING", out)
                a = np.loadtxt(os.path.join("output", "ss_eig.dat"), ndmin=2)
                zq = komega.ss_points(32, -0.1, 0.45)
                ref = komega.ss_eig(dense_g(H, b, zq), -0.1, 0.45, 8)
                # a spurious eigenvalue (rounding level of the Hankel matrix)
                # has a negligible weight; it is not reproducible
                a = a[np.abs(a[:, 2]) > 1e-8]
                keep = np.abs(ref.weight) > 1e-8
                ev, vec = np.linalg.eigh(H)
                inside = np.abs(ev + 0.1) < 0.45
                self.assertEqual(inside.sum(), 2)
                self.assertEqual(a.shape[0], 2)
                self.assertEqual(keep.sum(), 2)
                self.assertLess(np.abs(a[:, 0] + 1j * a[:, 1] - ref.eig[keep]).max(), 1e-8)
                self.assertLess(np.abs(a[:, 0] - ev[inside]).max(), 1e-8)
                w = np.abs(vec[:, inside].conj().T @ b) ** 2
                self.assertLess(np.abs(a[:, 2] - w).max(), 1e-8)


class Errors(unittest.TestCase):
    """Errors are status codes (exceptions here), and the library stays usable."""

    def code(self, expected, func, *args, **kwargs):
        with self.assertRaises(shiftk.ShiftKError) as cm:
            func(*args, **kwargs)
        self.assertEqual(cm.exception.code, expected)

    def usable(self, tmp):
        """A small calculation from scratch still gives the right answer."""
        shiftk.finalize()
        shiftk.init(os.path.join(tmp, "log"))
        shiftk.set_ham_chain(nsite=3, Jx=1.0, Jy=0.5, Jz=0.7, Dz=0.3)
        self.assertEqual(shiftk.info()[:2], (8, True))
        rng = np.random.default_rng(1)
        b = rng.standard_normal(8) + 1j * rng.standard_normal(8)
        shiftk.set_rhs(b)
        self.assertTrue(np.array_equal(shiftk.get_rhs(), b))
        z = np.array([0.3 + 0.2j, -1.0 + 0.5j])
        res = shiftk.green(z)
        self.assertTrue(res.converged)
        self.assertLess(np.abs(res.g - dense_g(dense_h(8), b, z)).max(), 1e-7)
        shiftk.finalize()

    def test_state(self):
        with workdir("chain_real") as tmp:
            log = os.path.join(tmp, "log")
            # nothing before init
            self.code(6, shiftk.set_ham_file, FILES[0])
            self.code(6, shiftk.solve)
            self.code(6, shiftk.info)
            shiftk.init(log)
            self.code(6, shiftk.init, log)            # second init
            self.code(6, shiftk.run, "namelist.def")  # run inside a calculation
            self.code(6, shiftk.set_rhs_file, FILES[1])   # no Hamiltonian yet
            self.code(6, shiftk.green, [0.1j])
            shiftk.set_ham_file(FILES[0])
            self.code(6, shiftk.set_ham_file, FILES[0])   # second Hamiltonian
            self.code(6, shiftk.setup, "namelist.def")    # setup after a set_*
            self.code(6, shiftk.green, [0.1j])            # no right-hand side
            self.code(6, shiftk.get_rhs)
            self.code(6, shiftk.get_z)
            self.code(6, shiftk.solve)
            self.usable(tmp)

    def test_files(self):
        with workdir("chain_real") as tmp:
            log = os.path.join(tmp, "log")
            self.code(1, shiftk.run, "no_such_file.def")
            shiftk.init(log)                          # run released the state
            self.code(1, shiftk.setup, "no_such_file.def")
            with open("empty.def", "w") as f:
                f.write("&filename\n/\n")             # namelist HAM is missing
            self.code(1, shiftk.setup, "empty.def")
            shiftk.finalize()
            shiftk.init(log)
            self.code(2, shiftk.set_ham_file, "no_such_file.dat")
            with open("bad_ham.dat", "w") as f:
                f.write("%%MatrixMarket\n3 3 2\n1 1 1.0 0.0\n")       # too short
            self.code(2, shiftk.set_ham_file, "bad_ham.dat")
            with open("bad_ham.dat", "w") as f:
                f.write("%%MatrixMarket\n3 3 1\n1 4 1.0 0.0\n")       # index
            self.code(2, shiftk.set_ham_file, "bad_ham.dat")
            with open("bad_ham.dat", "w") as f:
                f.write("%%MatrixMarket\n3 4 1\n1 1 1.0 0.0\n")       # not square
            self.code(2, shiftk.set_ham_file, "bad_ham.dat")
            shiftk.set_ham_file(FILES[0])
            self.code(3, shiftk.set_rhs_file, "no_such_file.dat")
            with open("bad_vec.dat", "w") as f:
                f.write("3\n1.0 0.0\n1.0 0.0\n1.0 0.0\n")             # dimension
            self.code(3, shiftk.set_rhs_file, "bad_vec.dat")
            with open("bad_vec.dat", "w") as f:
                f.write("12\n1.0 0.0\n")                              # too short
            self.code(3, shiftk.set_rhs_file, "bad_vec.dat")
            self.assertRaises(ValueError, shiftk.set_rhs, np.ones(5))
            self.assertRaises(ValueError, shiftk.ham_prod, np.ones(5))
            self.assertRaises(ValueError, shiftk.set_ham_file, "x" * 300)
            shiftk.set_rhs_file(FILES[1])
            # no restart files in output/
            self.code(4, shiftk.green, [0.1j], mode="restart")
            self.code(4, shiftk.green, [0.1j], mode="recalc")
            self.assertRaises(ValueError, shiftk.green, [0.1j], mode="other")
            self.assertRaises(ValueError, shiftk.green, [])
            # restart files of another dimension
            shiftk.green([0.1j], outrestart=True)
            with open(os.path.join("output", "ResVec.dat0"), "w") as f:
                f.write("3\n")
            self.code(4, shiftk.green, [0.1j], mode="restart")
            self.usable(tmp)

    def test_parameters(self):
        with workdir("chain_real") as tmp:
            log = os.path.join(tmp, "log")
            shiftk.init(log)
            self.code(5, shiftk.set_ham_chain, nsite=31)
            self.assertRaises(ValueError, shiftk.set_ham_chain, nsite=0)
            shiftk.set_ham_chain(nsite=2)
            self.code(5, shiftk.set_cg, 10, 400)
            shiftk.finalize()
            # calctype and nomega of the input file
            for old, new, code in (('"normal"', '"other"', 5),
                                   ("nomega = 41", "nomega = 0", 5),
                                   ('"normal"', '"recalc"', 4)):
                with open("namelist.def") as f:
                    text = f.read()
                self.assertIn(old, text)
                with open("bad.def", "w") as f:
                    f.write(text.replace(old, new))
                self.code(code, shiftk.run, "bad.def")
                rc = subprocess.run([sys.executable, os.path.join(HERE, "shiftk.py"),
                                     "bad.def"], stdout=subprocess.DEVNULL,
                                    stderr=subprocess.DEVNULL).returncode
                self.assertEqual(rc, 1)
            self.usable(tmp)

    def test_executable_exit_status(self):
        need_exe(self)
        with workdir("chain_real") as tmp:
            r = subprocess.run([EXE, "no_such_file.def"], cwd=tmp, text=True,
                               stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
            self.assertEqual(r.returncode, 1)
            self.assertIn("Cannot open input file", r.stdout)
            self.assertNotIn("Done", r.stdout)


if __name__ == "__main__":
    unittest.main()
