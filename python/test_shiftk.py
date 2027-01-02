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
import ctypes
import contextlib
import io
import os
import shutil
import stat
import subprocess
import sys
import tempfile
import unittest
import warnings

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
        raise AssertionError("%s failed (%d):\n%s" % (cmd, r.returncode, r.stdout[-1500:]))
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
            er = shiftk.energy_range()
            ev = np.linalg.eigvalsh(H)
            self.assertTrue(er.converged)
            self.assertLess(er.residual, shiftk.info().threshold)
            self.assertLess(abs(er.emin - ev[0]) + abs(er.emax - ev[-1]), 1e-4)
            shiftk.finalize()
        self.assertLess(np.abs(z - z2).max(), DIGIT * max(1.0, np.abs(z).max()))
        self.assertLess(np.abs(ref - g2).max(), DIGIT * scale)


class ReferenceOutputs(unittest.TestCase):
    """The files shipped in output/ of a sample are what its input gives.

    "denovo" generates its right-hand side vector from unseeded random
    numbers: G is reproduced up to the convergence (the last digit of the
    file), the restart files (TriDiagComp.dat, ResVec.dat0, RHSVec.dat0) are
    those of one run and differ from run to run, also in the number of
    iterations. What is tested for them is that they are a complete set: a
    restart from them gives the shipped G, and the calculation repeated with
    the shipped vector gives the shipped coefficients and residual vectors.
    "from_file" is deterministic.
    """

    def run_sample(self, sample, calctype=None):
        """Run ShiftK.out in a copy of the sample; with calctype, on the shipped output/."""
        need_exe(self)
        refdir = os.path.join(SAMPLE, sample, "output")
        work = tempfile.TemporaryDirectory()
        self.addCleanup(work.cleanup)
        copy_sample(sample, work.name)
        if calctype:
            copy_sample(os.path.join(sample, "output"), os.path.join(work.name, "output"))
            # only the restart files: G must be written by this run
            os.remove(os.path.join(work.name, "output", "dynamicalG.dat"))
            with open(os.path.join(work.name, "namelist.def")) as f:
                text = f.read()
            self.assertIn('"normal"', text)
            with open(os.path.join(work.name, "namelist.def"), "w") as f:
                f.write(text.replace('"normal"', '"%s"' % calctype))
        out = run_front("exe", work.name, "namelist.def")
        self.assertIn("Converged in iteration", out)
        self.assertNotIn("Not Converged", out)
        return work.name, refdir, out

    def check_g(self, work, refdir):
        z, g = read_g(os.path.join(work, "output", "dynamicalG.dat"))
        zref, gref = read_g(os.path.join(refdir, "dynamicalG.dat"))
        self.assertEqual(g.shape, gref.shape)
        self.assertTrue(np.all(np.isfinite(gref.real)) and np.all(np.isfinite(gref.imag)))
        # the files have 5 significant digits
        self.assertLess(np.abs(z - zref).max(), DIGIT * max(1.0, np.abs(zref).max()))
        self.assertLess(np.abs(g - gref).max(), DIGIT * np.abs(gref).max())
        return zref, gref

    def test_denovo(self):
        work, refdir, _ = self.run_sample("denovo")
        self.check_g(work, refdir)

    def test_from_file(self):
        work, refdir, _ = self.run_sample("from_file")
        self.check_g(work, refdir)
        # no random numbers here: the restart files are reproduced as well
        for name in ("TriDiagComp.dat", "ResVec.dat0"):
            with open(os.path.join(work, "output", name)) as f:
                new = np.array([float(v) for v in f.read().split()])
            with open(os.path.join(refdir, name)) as f:
                ref = np.array([float(v) for v in f.read().split()])
            self.assertEqual(new.shape, ref.shape, name)
            self.assertLess(np.abs(new - ref).max(), 1e-9 * max(1.0, np.abs(ref).max()), name)

    def test_from_file_restart(self):
        work, refdir, out = self.run_sample("from_file", "restart")
        self.assertIn("Input Restart Vector", out)
        self.check_g(work, refdir)

    def test_denovo_restart(self):
        # the shipped RHSVec.dat0 is the vector of the shipped run
        work, refdir, out = self.run_sample("denovo", "restart")
        self.assertIn("Input Restart RHS Vector", out)
        zref, gref = self.check_g(work, refdir)
        b = shiftk_tool.read_vector(os.path.join(refdir, "RHSVec.dat0"))
        with workdir("denovo") as tmp:
            shiftk.init(os.path.join(tmp, "log"))
            shiftk.setup("namelist.def")
            n = shiftk.info().ndim
            self.assertEqual(b.shape, (n,))
            z = shiftk.get_z()
            H = dense_h(n)
            shiftk.finalize()
        # G of the shipped file is <b|(z - H)^-1|b> of the shipped vector ...
        self.assertLess(np.abs(z - zref).max(), DIGIT * max(1.0, np.abs(z).max()))
        self.assertLess(np.abs(dense_g(H, b, z) - gref).max(), DIGIT * np.abs(gref).max())
        # ... which is S_z of the first site applied to a normalized vector
        self.assertLess(abs(np.linalg.norm(b) - 0.5), 1e-10)

    def test_denovo_files_of_one_run(self):
        """TriDiagComp.dat, ResVec.dat0 and RHSVec.dat0 of "denovo" belong together.

        With the shipped vector as InVec and the saved seed frequency as the
        only frequency the calculation has no random numbers: it must give
        the coefficients and the residual vectors of the shipped files. (The
        restart tests above can not see a wrong ResVec.dat0: the shipped run
        has converged, and G is rebuilt from the coefficients.)
        """
        need_exe(self)
        refdir = os.path.join(SAMPLE, "denovo", "output")
        with open(os.path.join(refdir, "TriDiagComp.dat")) as f:
            lines = f.read().split("\n")
        niter, zseed = int(lines[0]), lines[1].split()
        with tempfile.TemporaryDirectory() as work:
            copy_sample("denovo", work)
            shutil.copyfile(os.path.join(refdir, "RHSVec.dat0"), os.path.join(work, "RHSVec.dat0"))
            with open(os.path.join(work, "namelist.def")) as f:
                text = f.read()
            for old, new in (('invec = ""', 'invec = "RHSVec.dat0"'),
                             ("nomega = 100", "nomega = 1"),
                             ("!  omegamin = (-2d0, 0.1d0)", "  omegamin = (%s, %s)" % tuple(zseed)),
                             ("!  omegamax = ( 1d0, 0.1d0)", "  omegamax = (%s, %s)" % tuple(zseed))):
                self.assertIn(old, text)
                text = text.replace(old, new)
            with open(os.path.join(work, "namelist.def"), "w") as f:
                f.write(text)
            out = run_front("exe", work, "namelist.def")
            self.assertIn("Converged in iteration", out)
            self.assertNotIn("Not Converged", out)
            files = {}
            for name in ("TriDiagComp.dat", "ResVec.dat0"):
                with open(os.path.join(work, "output", name)) as f:
                    new = np.array([float(v) for v in f.read().split()])
                with open(os.path.join(refdir, name)) as f:
                    ref = np.array([float(v) for v in f.read().split()])
                self.assertEqual(new.shape, ref.shape, name)
                files[name] = (new, ref)
        new, ref = files["TriDiagComp.dat"]
        self.assertEqual(int(new[0]), niter)
        # the coefficients of the last iterations are sensitive to rounding
        self.assertTrue(np.all(np.abs(new - ref) <= 1e-5 * np.maximum(1.0, np.abs(ref))),
                        "TriDiagComp.dat: max difference %g" % np.abs(new - ref).max())
        new, ref = files["ResVec.dat0"]
        self.assertLess(np.abs(new - ref).max(), 1e-9)
        # ... and this comparison would see a file of zeros
        self.assertGreater(np.abs(ref[1:]).max(), 1e-6)

    def test_denovo_restart_needs_rhs(self):
        """Without RHSVec.dat0 the restart is refused (a regenerated vector would differ)."""
        need_exe(self)
        with tempfile.TemporaryDirectory() as work:
            copy_sample("denovo", work)
            copy_sample(os.path.join("denovo", "output"), os.path.join(work, "output"))
            os.remove(os.path.join(work, "output", "RHSVec.dat0"))
            os.remove(os.path.join(work, "output", "dynamicalG.dat"))
            with open(os.path.join(work, "namelist.def")) as f:
                text = f.read()
            with open(os.path.join(work, "namelist.def"), "w") as f:
                f.write(text.replace('"normal"', '"restart"'))
            r = subprocess.run([EXE, "namelist.def"], cwd=work, text=True,
                               stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
            self.assertEqual(r.returncode, 1)
            self.assertIn("Cannot read output/RHSVec.dat0", r.stdout)
            self.assertFalse(os.path.exists(os.path.join(work, "output", "dynamicalG.dat")))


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
            # the file has 17 digits: the vector read back is the same bits
            self.assertTrue(np.array_equal(shiftk.get_rhs(), b))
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


class Verdict(unittest.TestCase):
    """The verdict at the end of the iteration: converged or not, and the
    limit of the iterations, with and without the restart files."""

    def namelist(self, work, name, **changes):
        with open(os.path.join(work, "step1.def")) as f:
            text = f.read()
        for old, val in changes.items():
            self.assertIn(old, text)
            text = text.replace(old, val)
        with open(os.path.join(work, name), "w") as f:
            f.write(text)

    def test_limit_without_restart_files(self):
        """maxloops reached is "not converged", whatever outrestart is."""
        need_exe(self)
        with workdir("restart") as work:
            self.namelist(work, "nosave.def", **{"outrestart = .TRUE.": "outrestart = .FALSE."})
            for front in ("exe", "py"):
                for name in ("step1.def", "nosave.def"):
                    out = run_front(front, work, name)
                    self.assertIn("Not Converged in iteration            5", out,
                                  (front, name))
            shiftk.init(os.path.join(work, "log"))
            shiftk.setup("step1.def")
            z = shiftk.get_z()
            H = dense_h(shiftk.info().ndim)
            ref = dense_g(H, shiftk.get_rhs(), z)
            for save in (False, True):
                res = shiftk.green(z, outrestart=save)
                self.assertEqual(res.status[:2], (-5, 1), save)
                self.assertIs(res.converged, False, save)
                self.assertEqual(res.iterations, 5)
                self.assertGreater(np.abs(res.g - ref).max(), 1.0)
            # enough iterations: the same verdict with and without the files
            shiftk.set_cg(120, 10)
            for save in (False, True):
                res = shiftk.green(z, outrestart=save)
                self.assertLess(res.status[0], 0)
                self.assertEqual(res.status[1], 0)
                self.assertIs(res.converged, True)
                self.assertLess(np.abs(res.g - ref).max(), 1e-8)

    def test_ss_refuses_unconverged_equations(self):
        """The command ends with the status 3 and the function tells it."""
        with workdir("restart") as work:
            cmd = [sys.executable, os.path.join(HERE, "shiftk.py"), "step1.def",
                   "--method", "ss", "--center", "-0.1", "--radius", "0.45", "--nq", "32"]
            r = subprocess.run(cmd, cwd=work, text=True, stdout=subprocess.PIPE,
                               stderr=subprocess.STDOUT)
            self.assertEqual(r.returncode, 3, r.stdout[-800:])
            self.assertIn("did not converge", r.stdout)
            with open(os.path.join("output", "ss_eig.dat")) as f:
                self.assertIn("NOT converged", f.read())
            self.namelist(work, "long.def", **{"maxloops = 5": "maxloops = 120"})
            cmd[2] = "long.def"
            r = subprocess.run(cmd, cwd=work, text=True, stdout=subprocess.PIPE,
                               stderr=subprocess.STDOUT)
            self.assertEqual(r.returncode, 0, r.stdout[-800:])
            a = np.loadtxt(os.path.join("output", "ss_eig.dat"), ndmin=2)
            a = a[np.abs(a[:, 2]) > 1e-8]
            H = shiftk_tool.read_hamiltonian(FILES[0])
            ev = np.linalg.eigvalsh(H)
            inside = ev[np.abs(ev + 0.1) < 0.45]
            self.assertEqual(inside.size, 2)
            self.assertEqual(a.shape[0], 2)
            self.assertLess(np.abs(np.sort(a[:, 0]) - inside).max(), 1e-8)
            shiftk.init(os.path.join(work, "log"))
            shiftk.setup("step1.def")
            eig, lin = shiftk.ss(-0.1, 0.45, nq=32)
            self.assertIs(lin.converged, False)
            self.assertEqual(lin.status[:2], (-5, 1))

    def test_maxloops_zero_in_the_input_file(self):
        """maxloops <= 0 is the dimension, as in shiftk_set_cg: no "converged
        in 0 iterations" with G = 0."""
        need_exe(self)
        with workdir("restart") as work:
            H = shiftk_tool.read_hamiltonian(FILES[0])
            b = shiftk_tool.read_vector(FILES[1])
            for save, value in ((".TRUE.", "0"), (".FALSE.", "0"), (".FALSE.", "-3")):
                self.namelist(work, "zero.def", **{"maxloops = 5": "maxloops = " + value,
                                                   "outrestart = .TRUE.": "outrestart = " + save})
                for front in ("exe", "py"):
                    out = run_front(front, work, "zero.def")
                    self.assertNotIn("Converged in iteration            0", out)
                    self.assertIn("Converged in iteration", out)
                    self.assertNotIn("Not Converged", out)
                    z, g = read_g(os.path.join(work, "output", "dynamicalG.dat"))
                    ref = dense_g(H, b, z)
                    self.assertLess(np.abs(g - ref).max(), DIGIT * np.abs(ref).max())
            shiftk.init(os.path.join(work, "log"))
            shiftk.setup("zero.def")
            self.assertEqual(shiftk.info().maxloops, shiftk.info().ndim)

    def test_restart_keeps_the_limit(self):
        """maxloops counts the iterations of all the runs together, with and
        without the restart files (one more iteration here, not six)."""
        with workdir("restart") as work:
            shiftk.init(os.path.join(work, "log"))
            shiftk.setup("step1.def")
            z = shiftk.get_z()
            self.assertEqual(shiftk.green(z, outrestart=True).status[:2], (-5, 1))
            saved = {}
            for f in ("TriDiagComp.dat", "ResVec.dat0"):
                with open(os.path.join("output", f), "rb") as h:
                    saved[f] = h.read()
            g = {}
            for save in (False, True):
                for f, data in saved.items():
                    with open(os.path.join("output", f), "wb") as h:
                        h.write(data)
                shiftk.set_cg(6, 10)
                res = shiftk.green(z, mode="restart", outrestart=save)
                self.assertEqual(res.status[:2], (-6, 1), save)
                self.assertIs(res.converged, False, save)
                self.assertEqual(res.iterations, 6)
                g[save] = res.g
                if not save:
                    for f, data in saved.items():
                        with open(os.path.join("output", f), "rb") as h:
                            self.assertEqual(h.read(), data, f)
            self.assertLess(np.abs(g[False] - g[True]).max(), 1e-12)
            # the result of six iterations in one run
            shiftk.set_cg(6, 10)
            res = shiftk.green(z)
            self.assertEqual(res.status[:2], (-6, 1))
            self.assertLess(np.abs(res.g - g[False]).max(), 1e-9)
            # a limit at or below the saved iterations: no iteration, not
            # converged, the result of the saved run, the files untouched
            for f, data in saved.items():
                with open(os.path.join("output", f), "wb") as h:
                    h.write(data)
            shiftk.set_cg(5, 10)
            g5 = shiftk.green(z).g
            for limit in (5, 3):
                for save in (False, True):
                    shiftk.set_cg(limit, 10)
                    res = shiftk.green(z, mode="restart", outrestart=save)
                    self.assertEqual(res.status[:2], (-5, 1), (limit, save))
                    self.assertIs(res.converged, False, (limit, save))
                    self.assertLess(np.abs(res.g - g5).max(), 1e-9)
                    self.assertEqual(shiftk.info().maxloops, limit)
                    for f, data in saved.items():
                        with open(os.path.join("output", f), "rb") as h:
                            self.assertEqual(h.read(), data, (f, limit, save))

    def test_restart_of_a_converged_calculation(self):
        """No further iteration; converged, not a breakdown."""
        with workdir() as work:
            shiftk_tool.write_hamiltonian("diag.dat", np.diag([1., 2.]))
            shiftk.init(os.path.join(work, "log"))
            shiftk.set_ham_file("diag.dat")
            shiftk.set_cg(5, 10)
            shiftk.set_rhs([1., 0.])
            first = shiftk.green([1j], outrestart=True)
            self.assertEqual(first.status, (-1, 0, 1))
            files = {}
            for f in ("TriDiagComp.dat", "ResVec.dat0"):
                with open(os.path.join("output", f), "rb") as h:
                    files[f] = h.read()
            for save in (True, False, True):
                res = shiftk.green([1j], mode="restart", outrestart=save)
                self.assertEqual(res.status, (-1, 0, 1), save)
                self.assertIs(res.converged, True)
                self.assertLess(abs(res.g[0] - (-0.5 - 0.5j)), 1e-14)
                for f, data in files.items():
                    with open(os.path.join("output", f), "rb") as h:
                        self.assertEqual(h.read(), data, (f, save))

    def test_restart_of_a_converged_calculation_command(self):
        """The sample: step 2 converges; running it again changes nothing."""
        need_exe(self)
        for front in ("exe", "py"):
            with workdir("restart") as work:
                run_front(front, work, "step1.def")
                out2 = run_front(front, work, "step2.def")
                z, g2 = read_g(os.path.join(work, "output", "dynamicalG.dat"))
                with open(os.path.join(work, "output", "ResVec.dat0"), "rb") as f:
                    resvec = f.read()
                out = run_front(front, work, "step2.def")
                self.assertIn("Converged in iteration", out)
                self.assertNotIn("Not Converged", out)
                for bad in ("Alpha becomes", "Pi_seed", "orthogonal", "NaN"):
                    self.assertNotIn(bad, out)
                line = [s for s in out2.splitlines() if "Converged in iteration" in s]
                self.assertEqual([s for s in out.splitlines()
                                  if "Converged in iteration" in s], line)
                _, g = read_g(os.path.join(work, "output", "dynamicalG.dat"))
                self.assertLess(np.abs(g - g2).max(), 1e-12)
                with open(os.path.join(work, "output", "ResVec.dat0"), "rb") as f:
                    self.assertEqual(f.read(), resvec)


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


def run_rc(front, work, namelist, *options):
    """Like `run_front`, but returns (exit status, output)."""
    if front == "exe":
        cmd = [EXE, namelist]
    else:
        cmd = [sys.executable, os.path.join(HERE, "shiftk.py"), namelist] + list(options)
    r = subprocess.run(cmd, cwd=work, text=True, stdout=subprocess.PIPE,
                       stderr=subprocess.STDOUT)
    return r.returncode, r.stdout


class Robustness(unittest.TestCase):
    """Nothing in the input or in the file system stops the calling program:
    the library returns a code (the exit status of both commands is 1)."""

    code = Errors.code
    usable = Errors.usable

    def test_residual_dat_is_a_directory(self):
        for front in ("py", "exe"):
            if front == "exe" and not os.path.exists(EXE):
                continue
            with workdir("chain_real") as work:
                os.mkdir("residual.dat")
                rc, out = run_rc(front, work, "namelist.def")
                self.assertEqual(rc, 1, out[-2000:])
                self.assertIn("Cannot open residual.dat", out)
                self.assertNotIn("Done", out)
        with workdir("chain_real") as tmp:
            os.mkdir("residual.dat")
            shiftk.init(os.path.join(tmp, "log"))
            shiftk.setup("namelist.def")
            z = shiftk.get_z()
            self.code(8, shiftk.solve)
            self.code(6, shiftk.solve)        # solve has used the frequencies
            # without the files of ShiftK.out the calculation works, and the
            # solver was left in order by the failure
            self.assertTrue(shiftk.green(z).converged)
            self.usable(tmp)

    def test_read_only_directory(self):
        with workdir("chain_real") as work:
            ro = os.path.join(work, "ro")
            copy_sample("chain_real", ro)
            os.chmod(ro, stat.S_IRUSR | stat.S_IXUSR)
            try:
                if os.access(ro, os.W_OK):
                    self.skipTest("the directory can not be made read-only (root ?)")
                for front in ("py", "exe"):
                    if front == "exe" and not os.path.exists(EXE):
                        continue
                    rc, out = run_rc(front, ro, "namelist.def")
                    self.assertEqual(rc, 1, out[-2000:])
                    self.assertIn("Cannot open residual.dat", out)
                rc, out = run_rc("py", ro, "namelist.def", "--method", "kpm")
                self.assertEqual(rc, 1, out[-2000:])
                os.chdir(ro)
                shiftk.init(os.path.join(work, "log"))
                shiftk.setup("namelist.def")
                z = shiftk.get_z()
                self.code(8, shiftk.solve)
                self.code(8, shiftk.green, z, outrestart=True)
                H = shiftk_tool.read_hamiltonian(FILES[0])
                b = shiftk_tool.read_vector(FILES[1])
                res = shiftk.green(z)
                self.assertLess(np.abs(res.g - dense_g(H, b, z)).max(), 1e-7)
                shiftk.finalize()
                self.code(8, shiftk.init, "log")       # the log file itself
                os.chdir(work)
            finally:
                os.chdir(work)
                os.chmod(ro, stat.S_IRWXU)
            self.usable(work)

    def test_messages_can_not_be_written(self):
        if not os.path.exists("/dev/full"):
            self.skipTest("no /dev/full")
        with workdir("chain_real") as work:
            H = shiftk_tool.read_hamiltonian(FILES[0])
            b = shiftk_tool.read_vector(FILES[1])
            shiftk.init("/dev/full")
            shiftk.setup("namelist.def")
            z = shiftk.get_z()
            res = shiftk.green(z)
            self.assertLess(np.abs(res.g - dense_g(H, b, z)).max(), 1e-7)
            # an output file must be a file: what was written is read back
            os.symlink("/dev/full", "residual.dat")
            self.code(8, shiftk.solve)
            self.usable(work)

    def test_full_disk(self):
        """A file that can not be written completely is the code 8. (The
        disk is "full" at a file size limit; gfortran reports no error of
        the WRITE and CLOSE statements then, so the end of the file is read.)"""
        try:
            import resource                                # noqa: F401
        except ImportError:
            self.skipTest("no resource module")
        code = r"""
import os, resource, sys
sys.path.insert(0, %r)
import numpy as np
import shiftk

def code(func, *args, **kwargs):
    try:
        func(*args, **kwargs)
    except shiftk.ShiftKError as e:
        return e.code
    return 0

def limit(n):
    resource.setrlimit(resource.RLIMIT_FSIZE, (n, hard))

hard = resource.getrlimit(resource.RLIMIT_FSIZE)[1]
with open("namelist.def") as f:
    text = f.read()
assert "outrestart = .TRUE." in text
with open("norestart.def", "w") as f:
    f.write(text.replace("outrestart = .TRUE.", "outrestart = .FALSE."))
out = []
limit(300)
out.append(code(shiftk.run, "namelist.def"))            # residual.dat
shiftk.init("")
shiftk.setup("namelist.def")
out.append(code(shiftk.green, [0.1j], outrestart=True))  # output/TriDiagComp.dat
limit(700)
shiftk.set_cg(1, 10)
out.append(code(shiftk.green, [0.1j], outrestart=True))  # output/ResVec.dat0
limit(hard)
out.append(code(shiftk.green, [0.1j], outrestart=True))
shiftk.finalize()
out.append(code(shiftk.run, "namelist.def"))
sys.stdout.flush()
print("RESULT", out)
""" % HERE
        with workdir("chain_real") as tmp:
            r = subprocess.run([sys.executable, "-c", code], cwd=tmp, text=True,
                               stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                               restore_signals=False)      # SIGXFSZ stays ignored
            self.assertEqual(r.returncode, 0, r.stdout[-1500:])
            self.assertIn("RESULT [8, 8, 8, 0, 0]", r.stdout, r.stdout[-1500:])
            for name in ("residual.dat", "output/TriDiagComp.dat", "output/ResVec.dat0"):
                self.assertEqual(r.stdout.count("Cannot write " + name), 1, name)
            # a longer file of an earlier run is cut to the new length
            n = os.path.getsize(os.path.join("output", "dynamicalG.dat"))
            self.assertEqual(n, 41 * 53)

    def test_sizes_in_the_files(self):
        """Sizes read from a file are checked before anything is allocated."""
        with workdir("chain_real") as tmp:
            shiftk.init(os.path.join(tmp, "log"))
            for head in ("4 4 2000000000", "4 4 17", "2000000000 2000000000 2000000000",
                         "4 4 0", "0 0 1", "-4 -4 1", "4 4 99999999999999"):
                with open("huge.dat", "w") as f:
                    f.write("%%MatrixMarket matrix coordinate complex hermitian\n"
                            + head + "\n1 1 1.0 0.0\n")
                self.code(2, shiftk.set_ham_file, "huge.dat")
            shiftk.set_ham_file(FILES[0])
            shiftk.set_rhs_file(FILES[1])
            shiftk.green([0.1j], outrestart=True)
            with open(os.path.join("output", "TriDiagComp.dat")) as f:
                lines = f.read().split("\n")
            for n in ("2000000000", "-1", "99999999999999"):
                with open(os.path.join("output", "TriDiagComp.dat"), "w") as f:
                    f.write("\n".join([n] + lines[1:]))
                self.code(4, shiftk.green, [0.1j], mode="recalc")
                self.code(4, shiftk.green, [0.1j], mode="restart")
            self.usable(tmp)

    def test_memory(self):
        """An allocation that fails is the code 9, in a process whose address
        space is limited (the interpreter must survive)."""
        try:
            import resource                                # noqa: F401
        except ImportError:
            self.skipTest("no resource module")
        code = r"""
import os, resource, sys
sys.path.insert(0, %r)
import numpy as np
import shiftk
shiftk.load()
shiftk.init("log")
shiftk.set_ham_chain(nsite=3)
shiftk.green                                        # everything is loaded
shiftk.finalize()
try:
    resource.setrlimit(resource.RLIMIT_AS, (3 << 30, 3 << 30))
except (ValueError, OSError) as e:
    # Seen on macOS: setrlimit refuses to lower this limit ("current limit
    # exceeds maximum limit"). On Linux the limit can be set, so a refusal
    # there is an error of the test and not a reason to skip it.
    if sys.platform.startswith("linux"):
        raise
    print("NOLIMIT", e)
    sys.exit(0)

def code(func, *args, **kwargs):
    try:
        func(*args, **kwargs)
    except shiftk.ShiftKError as e:
        return e.code
    return 0

out = []
# a Hamiltonian file whose header claims a huge dimension
with open("huge.dat", "w") as f:
    f.write("%%%%MatrixMarket matrix coordinate complex hermitian\n"
            "2000000000 2000000000 1\n1 1 1.0 0.0\n")
shiftk.init("log")
shiftk.set_ham_file("huge.dat")
out.append(code(shiftk.set_rhs_ground))
out.append(code(shiftk.energy_range))
with open("vec.dat", "w") as f:
    f.write("2000000000\n1.0 0.0\n")
out.append(code(shiftk.set_rhs_file, "vec.dat"))
shiftk.finalize()
# the chain of 30 sites
shiftk.init("log")
out.append(code(shiftk.set_ham_chain, nsite=30))
shiftk.set_ham_chain(nsite=3)
shiftk.set_rhs(np.ones(8))
# a huge number of iterations to store, a huge number of frequencies
shiftk.set_cg(2000000000, 8)
out.append(code(shiftk.green, [0.1j], outrestart=True))
shiftk.set_cg(0, 8)
res = shiftk.green([0.3 + 0.2j], outrestart=True)
out.append(res.converged)
shiftk.finalize()
with open("nomega.def", "w") as f:
    f.write("&filename\n/\n&ham\n nsite = 3\n/\n&cg\n/\n&dyn\n nomega = 2000000000\n/\n")
out.append(code(shiftk.run, "nomega.def"))
print("RESULT", out)
""" % HERE
        with workdir() as tmp:
            env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
            r = subprocess.run([sys.executable, "-c", code], cwd=tmp, text=True, env=env,
                               stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
            self.assertEqual(r.returncode, 0, r.stdout[-1500:])
            nolimit = [l for l in r.stdout.splitlines() if l.startswith("NOLIMIT")]
            if nolimit:
                self.skipTest("the address space of a process can not be limited here: "
                              + nolimit[0][len("NOLIMIT"):].strip())
            self.assertIn("RESULT [9, 9, 9, 9, 9, True, 9]", r.stdout, r.stdout[-1500:])

    def test_failed_allocation_of_the_restart_variables(self):
        """An ALLOCATE of several arrays which fails in the middle leaves
        nothing allocated: the next calculation of the same session works.

        The arrays are small, so that a limit of the address space can not
        hit them: malloc() is replaced (LD_PRELOAD, glibc) by one which
        fails the n-th request of a given size once.
        """
        cc = os.environ.get("CC") or shutil.which("cc") or shutil.which("gcc")
        if not sys.platform.startswith("linux") or not cc:
            self.skipTest("needs Linux (glibc) and a C compiler")
        try:
            getattr(ctypes.CDLL(None), "__libc_malloc")   # getattr: no name mangling
        except (AttributeError, OSError):
            self.skipTest("needs glibc (__libc_malloc)")
        shim = r"""
#include <stddef.h>
extern void *__libc_malloc(size_t);
static volatile size_t fail_size = 0;
static volatile int fail_nth = 0, fired = 0;
void shim_arm(size_t size, int nth) { fail_size = size; fail_nth = nth; fired = 0; }
int shim_fired(void) { return fired; }
void *malloc(size_t n) {
  if (fail_size != 0 && n == fail_size && --fail_nth == 0) {
    fail_size = 0; fired = 1; return NULL;
  }
  return __libc_malloc(n);
}
"""
        code = r"""
import ctypes, os, sys
sys.path.insert(0, %r)
import numpy as np
import shiftk
shim = ctypes.CDLL(os.environ["SHIM"])
shim.shim_arm.argtypes = [ctypes.c_size_t, ctypes.c_int]
niter = 37                                  # 16 * 37 bytes: alpha, beta, r_l_save
z = np.array([0.3 + 0.2j, -0.4 + 0.2j])
out = []
shiftk.init("log")
shiftk.set_ham_chain(nsite=10, Jx=1.0, Jy=1.0, Jz=0.7, Dz=0.2)
shiftk.set_rhs(np.cos(np.arange(1024.0)) + 0.5j)
shiftk.set_cg(niter, 14)                    # not converged in 37 iterations
ref = shiftk.green(z, outrestart=True)
assert not ref.converged and ref.iterations == niter, ref
# requests of this size in the call: three of Komega (alpha_save, beta_save,
# r_l_save), then alpha, beta, r_l_save of the library
for nth in (5, 6, 4):
    shim.shim_arm(16 * niter, nth)
    try:
        shiftk.green(z, outrestart=True)
        out.append(0)
    except shiftk.ShiftKError as e:
        out.append(e.code)
    out.append(shim.shim_fired())
    shim.shim_arm(0, 0)
    res = shiftk.green(z, outrestart=True)  # the same session, no failure now
    out.append(bool(np.array_equal(res.g, ref.g)))
shiftk.finalize()
print("RESULT", out)
""" % HERE
        with workdir() as tmp:
            with open("shim.c", "w") as f:
                f.write(shim)
            so = os.path.join(tmp, "shim.so")
            try:
                r = subprocess.run(cc.split() + ["-shared", "-fPIC", "-O1", "-o", so, "shim.c"],
                                   text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
            except OSError as e:
                self.skipTest("the C compiler can not be run: %s" % e)
            if r.returncode != 0:
                self.skipTest("the malloc shim can not be built: " + r.stdout[-300:])
            preload = " ".join(x for x in (so, os.environ.get("LD_PRELOAD")) if x)
            env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
                       LD_PRELOAD=preload, SHIM=so)
            r = subprocess.run([sys.executable, "-c", code], cwd=tmp, text=True, env=env,
                               stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
            self.assertEqual(r.returncode, 0, r.stdout[-1500:])
            self.assertIn("RESULT [9, 1, True, 9, 1, True, 9, 1, True]", r.stdout,
                          r.stdout[-1500:])

    def test_failed_replacement(self):
        """A setting that fails after a successful one leaves the old one."""
        with workdir("chain_real") as tmp:
            H = shiftk_tool.read_hamiltonian(FILES[0])
            b = shiftk_tool.read_vector(FILES[1])
            z = np.array([0.3 + 0.2j, -1.0 + 0.5j])
            shiftk.init(os.path.join(tmp, "log"))
            shiftk.set_ham_file(FILES[0])
            shiftk.set_rhs_file(FILES[1])
            with open("short.dat", "w") as f:
                f.write("12\n0.0 0.0\n")
            for bad in ("short.dat", "no_such_file.dat"):
                self.code(3, shiftk.set_rhs_file, bad)
                self.assertTrue(np.array_equal(shiftk.get_rhs(), b))
                self.assertLess(np.abs(shiftk.green(z).g - dense_g(H, b, z)).max(), 1e-7)
            # the same after a vector from an array and after the ground state
            shiftk.set_rhs(2.0 * b)
            self.code(3, shiftk.set_rhs_file, "short.dat")
            self.assertTrue(np.array_equal(shiftk.get_rhs(), 2.0 * b))
            shiftk.set_cg(300, 8)           # a converged range is kept
            shiftk.set_rhs_ground()
            g = shiftk.get_rhs()
            er = shiftk.energy_range()
            self.assertTrue(er.converged)
            self.code(3, shiftk.set_rhs_file, "short.dat")
            self.assertTrue(np.array_equal(shiftk.get_rhs(), g))
            self.assertEqual(shiftk.energy_range(), er)
            # a second Hamiltonian is refused, the first one stays
            self.code(6, shiftk.set_ham_file, "no_such_file.dat")
            self.code(6, shiftk.set_ham_chain, nsite=3)
            self.assertLess(np.abs(shiftk.ham_prod(b) - H @ b).max(), 1e-13)
            shiftk.finalize()
            # setup which fails in the middle: what was set stays consistent
            with open("namelist.def") as f:
                text = f.read()
            with open("bad.def", "w") as f:
                f.write(text.replace('"zvo_Excited.dat"', '"short.dat"'))
            shiftk.init(os.path.join(tmp, "log"))
            self.code(3, shiftk.setup, "bad.def")
            self.code(6, shiftk.setup, "namelist.def")     # the Hamiltonian is set
            self.code(6, shiftk.get_rhs)
            self.code(6, shiftk.green, z)
            self.code(6, shiftk.solve)
            self.assertLess(np.abs(shiftk.ham_prod(b) - H @ b).max(), 1e-13)
            shiftk.set_rhs_file(FILES[1])
            self.assertLess(np.abs(shiftk.green(z).g - dense_g(H, b, z)).max(), 1e-7)
            self.usable(tmp)

    def test_green_keeps_the_input_frequencies(self):
        with workdir("chain_real") as tmp:
            shiftk.init(os.path.join(tmp, "log"))
            shiftk.setup("namelist.def")
            z = shiftk.get_z()
            inf = shiftk.info()
            self.assertEqual(z.size, 41)
            shiftk.green(np.array([0.5 + 0.3j, 0.1j]))
            shiftk.ss(-0.1, 0.45)
            self.code(4, shiftk.green, [0.1j], mode="recalc")     # also after an error
            self.assertEqual(shiftk.info(), inf)
            self.assertTrue(np.array_equal(shiftk.get_z(), z))
            shiftk.solve()                    # as the input file says
            zf, gf = read_g(os.path.join("output", "dynamicalG.dat"))
            self.assertEqual(zf.size, 41)
            self.assertTrue(os.path.exists(os.path.join("output", "TriDiagComp.dat")))
            self.code(6, shiftk.get_z)        # solve has used them
            shiftk.finalize()


class Bounds(unittest.TestCase):
    """The energy range of LOBPCG and the bounds of the kernel polynomial method."""

    def namelist(self, **replace):
        with open(os.path.join(SAMPLE, "chain_complex", "namelist.def")) as f:
            text = f.read()
        for old, new in replace.items():
            self.assertIn(old, text)
            text = text.replace(old, new)
        with open("test.def", "w") as f:
            f.write(text)

    def test_energy_range(self):
        with workdir("chain_complex") as tmp:
            H = shiftk_tool.read_hamiltonian(FILES[0])
            ev = np.linalg.eigvalsh(H)
            shiftk.init(os.path.join(tmp, "log"))
            shiftk.set_ham_file(FILES[0])
            shiftk.set_cg(200, 10)
            er = shiftk.energy_range()
            self.assertTrue(er.converged)
            self.assertLess(er.residual, 1e-10)
            self.assertLess(abs(er.emin - ev[0]) + abs(er.emax - ev[-1]), 1e-9)
            shiftk.finalize()
            shiftk.init(os.path.join(tmp, "log"))
            shiftk.set_ham_file(FILES[0])
            shiftk.set_cg(1, 10)
            er = shiftk.energy_range()
            self.assertFalse(er.converged)
            self.assertGreater(er.residual, 1e-3)
            # Rayleigh quotients: inside the spectrum, and the residual
            # bounds the distance to an eigenvalue
            self.assertGreaterEqual(er.emin, ev[0] - 1e-12)
            self.assertLessEqual(er.emax, ev[-1] + 1e-12)
            self.assertLessEqual(np.abs(ev - er.emin).min(), er.residual)
            self.assertLessEqual(np.abs(ev - er.emax).min(), er.residual)
            with open(os.path.join(tmp, "log")) as f:
                self.assertIn("WARNING ! LOBPCG did not converge", f.read())
            shiftk.finalize()

    def test_unconverged_bounds_are_refused(self):
        with workdir("chain_complex") as work:
            H = shiftk_tool.read_hamiltonian(FILES[0])
            b = shiftk_tool.read_vector(FILES[1])
            ev = np.linalg.eigvalsh(H)
            self.namelist(**{"maxloops = 120": "maxloops = 1"})
            rc, out = run_rc("py", work, "test.def", "--method", "kpm")
            self.assertEqual(rc, 1, out[-2000:])
            self.assertIn("not converged", out)
            self.assertIn("--emin", out)
            self.assertFalse(os.path.exists(os.path.join("output", "dynamicalG_kpm.dat")))
            self.assertFalse(os.path.exists(os.path.join("output", "kpm_moments.dat")))
            # one bound is not enough
            rc, out = run_rc("py", work, "test.def", "--method", "kpm", "--emax", "3.0")
            self.assertEqual(rc, 1, out[-2000:])
            # with both bounds it works (the estimates are inside them), and
            # says that they could not be verified
            rc, out = run_rc("py", work, "test.def", "--method", "kpm", "--nmom", "600",
                             "--emin", str(ev[0] - 0.1), "--emax", str(ev[-1] + 0.1))
            self.assertEqual(rc, 0, out[-2000:])
            self.assertIn("could not be verified", out)
            z, g = read_g(os.path.join("output", "dynamicalG_kpm.dat"))
            self.assertLess(np.abs(g - dense_g(H, b, z)).max(), 1e-4 * np.abs(g).max())
            shiftk.init(os.path.join(work, "log"))
            shiftk.setup("test.def")
            with self.assertRaises(RuntimeError) as cm:
                shiftk.kpm(shiftk.get_z())
            self.assertNotIsInstance(cm.exception, shiftk.ShiftKError)
            with warnings.catch_warnings(record=True) as w:
                warnings.simplefilter("always")
                shiftk.kpm(shiftk.get_z(), emin=ev[0] - 0.1, emax=ev[-1] + 0.1)
            self.assertTrue(any(issubclass(x.category, RuntimeWarning) for x in w))
            # what the message recommends works in the same session: the
            # range which was not converged is not kept
            self.assertFalse(shiftk.energy_range().converged)
            shiftk.set_cg(120, 8)
            er = shiftk.energy_range()
            self.assertTrue(er.converged)
            self.assertLess(abs(er.emin - ev[0]), 1e-6)
            self.assertLess(abs(er.emax - ev[-1]), 1e-6)
            z = shiftk.get_z()
            res = shiftk.kpm(z, nmom=600)
            self.assertLess(np.abs(res.g - dense_g(H, b, z)).max(), 1e-4 * np.abs(res.g).max())
            # ... and a converged range is not kept for other parameters
            shiftk.set_cg(1, 8)
            self.assertFalse(shiftk.energy_range().converged)
            shiftk.finalize()

    def test_too_narrow_bounds_are_an_error(self):
        with workdir("chain_complex") as work:
            H = shiftk_tool.read_hamiltonian(FILES[0])
            b = shiftk_tool.read_vector(FILES[1])
            ev, vec = np.linalg.eigh(H)
            width = ev[-1] - ev[0]
            self.namelist()
            # slightly too narrow on either side: beyond the margin of 1 %
            for lo, hi in ((ev[0] + 0.02 * width, ev[-1] + 0.1),
                           (ev[0] - 0.1, ev[-1] - 0.02 * width)):
                shutil.rmtree("output", ignore_errors=True)
                rc, out = run_rc("py", work, "test.def", "--method", "kpm",
                                 "--emin", "%.17g" % lo, "--emax", "%.17g" % hi)
                self.assertEqual(rc, 1, out[-2000:])
                self.assertIn("not inside the interval", out)
                self.assertFalse(os.path.exists(os.path.join("output", "dynamicalG_kpm.dat")))
            # an eigenvalue outside without weight in the vector is not seen by
            # the Chebyshev vectors (komega.kpm_moments), but by this check
            shiftk.init(os.path.join(work, "log"))
            shiftk.set_ham_file(FILES[0])
            shiftk.set_cg(200, 10)
            b0 = b - vec[:, -1] * (vec[:, -1].conj() @ b)
            shiftk.set_rhs(b0)
            z = np.linspace(-3.0, 3.0, 7) + 0.2j
            lo, hi = ev[0] - 0.1, ev[-1] - 0.02 * width
            if ev[-2] < hi:
                shiftk.kpm(z, emin=lo, emax=hi, check=False)      # nothing is noticed
            self.assertRaises(ValueError, shiftk.kpm, z, emin=lo, emax=hi)
            # with weight, komega.kpm_moments stops too
            shiftk.set_rhs(b)
            self.assertRaises(ValueError, shiftk.kpm, z, nmom=2000, emin=lo, emax=hi,
                              check=False)
            # bounds which enclose the spectrum
            res = shiftk.kpm(z, nmom=600, emin=ev[0] - 0.1, emax=ev[-1] + 0.1)
            self.assertLess(np.abs(res.g - dense_g(H, b, z)).max(), 1e-6)
            self.assertRaises(ValueError, shiftk.kpm, z, emin=1.0, emax=1.0)
            self.assertRaises(ValueError, shiftk.kpm, z, emin=float("nan"), emax=1.0)
            shiftk.finalize()

    def test_errors_of_komega_end_the_command(self):
        """main() turns what komega.py raises into a message and the status 1."""
        with workdir("chain_complex") as tmp:
            for exc in (RuntimeError("komega_ss_eig: LAPACK failed"),
                        FloatingPointError("not finite"), ValueError("invalid")):
                def boom(*args, **kwargs):
                    raise exc
                old, err = komega.ss_eig, io.StringIO()
                komega.ss_eig = boom
                try:
                    with contextlib.redirect_stderr(err), \
                            contextlib.redirect_stdout(io.StringIO()):
                        rc = shiftk.main(["namelist.def", "--method", "ss"])
                finally:
                    komega.ss_eig = old
                self.assertEqual(rc, 1)
                self.assertEqual(err.getvalue().strip(), "shiftk.py: %s" % exc)
                self.assertFalse(os.path.exists(os.path.join("output", "ss_eig.dat")))
                shiftk.init(os.path.join(tmp, "log"))      # the library was released
                shiftk.finalize()

    def test_lapack_of_the_environment_is_loaded(self):
        """KOMEGA_LAPACK is loaded before libshiftk (a wrong path is an error)."""
        with workdir("chain_complex") as work:
            cmd = [sys.executable, os.path.join(HERE, "shiftk.py"), "namelist.def"]
            env = dict(os.environ, KOMEGA_LAPACK=os.path.join(work, "no_such_lapack.so"))
            r = subprocess.run(cmd, cwd=work, text=True, env=env,
                               stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
            self.assertEqual(r.returncode, 1, r.stdout[-2000:])
            self.assertIn("no_such_lapack.so", r.stdout)
            self.assertIn("a library could not be loaded", r.stdout)   # the hint
            self.assertNotIn("Traceback", r.stdout)
            lapack = os.environ.get("KOMEGA_LAPACK") or os.environ.get("KOMEGA_BLAS")
            if lapack:
                env = dict(os.environ, KOMEGA_LAPACK=lapack)
                r = subprocess.run(cmd, cwd=work, text=True, env=env,
                                   stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
                self.assertEqual(r.returncode, 0, r.stdout[-2000:])


if __name__ == "__main__":
    unittest.main()
