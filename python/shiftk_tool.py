#!/usr/bin/env python3
"""Small helper for the ShiftK.out sample program: make inputs, check outputs.

  generate  write a small sample (Hamiltonian, right-hand side, namelist.def)

      python3 shiftk_tool.py generate DIR --ndim 12 --kind complex

  check     compare output/dynamicalG.dat with a dense direct calculation of
            G(z) = <b|(z - H)^-1|b>

      python3 shiftk_tool.py check DIR                     # existing output
      python3 shiftk_tool.py check DIR --shiftk ShiftK.out # run it first, in
                                                           # a temporary copy

"check" needs the Hamiltonian and the right-hand side as files (``inham`` and
``invec`` in namelist.def), so it does not apply to the "denovo" sample.
It exits with status 1 when the difference exceeds the tolerance.
"""
import argparse
import os
import re
import shutil
import subprocess
import sys
import tempfile

import numpy as np

HAM, VEC = "zvo_Ham.dat", "zvo_Excited.dat"


# ---------------------------------------------------------------- file formats
def write_hamiltonian(path, H):
    """Lower triangle of a Hermitian matrix, in the format ShiftK.out reads."""
    n = H.shape[0]
    rows = [(i, j) for j in range(n) for i in range(j, n) if H[i, j] != 0]
    with open(path, "w") as f:
        f.write("%%MatrixMarket matrix coordinate complex hermitian\n")
        f.write("%d %d %d\n" % (n, n, len(rows)))
        for i, j in rows:
            f.write("%d %d %.15e %.15e\n" % (i + 1, j + 1, H[i, j].real, H[i, j].imag))


def read_hamiltonian(path):
    with open(path) as f:
        f.readline()
        n, n2, nham = (int(v) for v in f.readline().split()[:3])
        H = np.zeros((n, n2), dtype=complex)
        for _ in range(nham):
            i, j, re_, im_ = f.readline().split()[:4]
            i, j, v = int(i) - 1, int(j) - 1, complex(float(re_), float(im_))
            H[i, j] += v
            if i != j:
                H[j, i] += v.conjugate()
    return H


def write_vector(path, b):
    with open(path, "w") as f:
        f.write("%d\n" % b.size)
        for v in b:
            f.write("%.15e %.15e\n" % (v.real, v.imag))


def read_vector(path):
    with open(path) as f:
        n = int(f.readline().split()[0])
        data = np.loadtxt(f, ndmin=2)
    assert data.shape[0] == n, "wrong number of lines in %s" % path
    return data[:, 0] + 1j * data[:, 1]


def read_namelist(path):
    """Very small namelist reader: returns {lower-case key: raw string}."""
    out = {}
    with open(path) as f:
        for line in f:
            line = line.split("!")[0]
            m = re.match(r"\s*(\w+)\s*=\s*(.+?)\s*,?\s*$", line)
            if m:
                out[m.group(1).lower()] = m.group(2)
    return out


def _fnum(s):
    return float(s.lower().replace("d", "e"))


def _fcomplex(s):
    m = re.match(r"\(\s*([^,]+),\s*([^)]+)\)", s)
    return complex(_fnum(m.group(1)), _fnum(m.group(2)))


def frequencies(nml):
    """The frequency grid ShiftK.out uses when ``invec`` is given."""
    nomega = int(nml.get("nomega", 10))
    zmin = _fcomplex(nml["omegamin"]) if "omegamin" in nml else complex(0.0, 0.01)
    zmax = _fcomplex(nml["omegamax"]) if "omegamax" in nml else complex(1.0, 0.01)
    if nomega == 1:
        return np.array([zmin])     # as ShiftK.out does
    return zmin + (zmax - zmin) * np.arange(nomega) / (nomega - 1)


# -------------------------------------------------------------------- generate
def make_chain(ndim, kind, seed):
    """Open chain: hopping -1 (times a phase for kind="complex"), random on-site."""
    rng = np.random.default_rng(seed)
    H = np.zeros((ndim, ndim), dtype=complex)
    H[np.diag_indices(ndim)] = rng.uniform(-0.5, 0.5, ndim).round(6)
    hop = -1.0 if kind == "real" else -np.exp(0.3j)
    for i in range(ndim - 1):
        H[i + 1, i] = hop
        H[i, i + 1] = np.conj(hop)
    b = rng.standard_normal(ndim)
    if kind == "complex":
        b = b + 1j * rng.standard_normal(ndim)
    return H, (b / np.linalg.norm(b)).astype(complex)


def generate(args):
    os.makedirs(args.dir, exist_ok=True)
    H, b = make_chain(args.ndim, args.kind, args.seed)
    write_hamiltonian(os.path.join(args.dir, HAM), H)
    write_vector(os.path.join(args.dir, VEC), b)
    with open(os.path.join(args.dir, "namelist.def"), "w") as f:
        f.write('&filename\n  inham = "%s"\n  invec = "%s"\n/\n' % (HAM, VEC))
        f.write("&ham\n/\n&cg\n  maxloops = %d\n  convfactor = 10\n/\n" % (10 * args.ndim))
        f.write('&dyn\n  calctype = "normal"\n  nomega = %d\n' % args.nomega)
        f.write("  omegamin = (%.6fd0, %.6fd0)\n" % (args.omegamin, args.eta))
        f.write("  omegamax = (%.6fd0, %.6fd0)\n" % (args.omegamax, args.eta))
        f.write("  outrestart = .TRUE.\n/\n")
    print("wrote %s: ndim=%d, %s Hamiltonian (%s is used)" % (
        args.dir, args.ndim, args.kind, "BiCG" if args.kind == "complex" else "COCG"))
    return 0


# ----------------------------------------------------------------------- check
def reference(H, b, z):
    n = b.size
    return np.array([np.vdot(b, np.linalg.solve(zk * np.eye(n) - H, b)) for zk in z])


def check_dir(d, tol):
    nml = read_namelist(os.path.join(d, "namelist.def"))
    inham = nml.get("inham", '""').strip("\"'")
    invec = nml.get("invec", '""').strip("\"'")
    if not inham or not invec:
        print("check needs both inham and invec in namelist.def")
        return 2
    H = read_hamiltonian(os.path.join(d, inham))
    b = read_vector(os.path.join(d, invec))
    z = frequencies(nml)
    out = np.loadtxt(os.path.join(d, "output", "dynamicalG.dat"), ndmin=2)
    if out.shape[0] != z.size:
        print("FAIL: %d frequencies in dynamicalG.dat, %d expected from namelist.def"
              % (out.shape[0], z.size))
        return 1
    if not np.all(np.isfinite(out[:, :4])):
        print("FAIL: NaN or Inf in dynamicalG.dat")
        return 1
    zerr = np.abs(out[:, 0] + 1j * out[:, 1] - z).max()
    if zerr > 1e-4 * max(1.0, np.abs(z).max()):
        print("FAIL: frequency grid of dynamicalG.dat differs from namelist.def "
              "(max diff %.3e)" % zerr)
        return 1
    g = out[:, 2] + 1j * out[:, 3]
    ref = reference(H, b, z)
    err = np.abs(g - ref).max()
    scale = max(1.0, np.abs(ref).max())
    # the file has 5 significant digits; a NaN error must not pass
    ok = bool(np.isfinite(err) and err <= tol * scale)
    print("%s: ndim=%d nomega=%d max|G - G_ref| = %.3e (tolerance %.1e)"
          % ("PASS" if ok else "FAIL", b.size, z.size, err, tol * scale))
    return 0 if ok else 1


def check(args):
    if not args.shiftk:
        return check_dir(args.dir, args.tol)
    exe = os.path.abspath(args.shiftk)
    with tempfile.TemporaryDirectory() as tmp:
        work = os.path.join(tmp, "run")
        # Copy only the file contents: the sample directory may be read-only
        # (make distcheck, an installed copy), and copytree would carry the
        # directory mode over.
        os.mkdir(work)
        for name in os.listdir(args.dir):
            src = os.path.join(args.dir, name)
            if os.path.isfile(src):
                shutil.copyfile(src, os.path.join(work, name))
        os.mkdir(os.path.join(work, "output"))
        run = subprocess.run([exe, "namelist.def"], cwd=work, text=True,
                             stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        if run.returncode != 0 or "Not Converged" in run.stdout \
                or "Converged in iteration" not in run.stdout:
            print(run.stdout[-2000:])
            print("FAIL: %s did not converge (exit status %d)" % (exe, run.returncode))
            return 1
        return check_dir(work, args.tol)


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = p.add_subparsers(dest="cmd", required=True)
    g = sub.add_parser("generate", help="write a small sample")
    g.add_argument("dir")
    g.add_argument("--ndim", type=int, default=12)
    g.add_argument("--kind", choices=("real", "complex"), default="real",
                   help="real symmetric (COCG) or complex Hermitian (BiCG)")
    g.add_argument("--seed", type=int, default=0)
    g.add_argument("--nomega", type=int, default=41)
    g.add_argument("--omegamin", type=float, default=-3.0)
    g.add_argument("--omegamax", type=float, default=3.0)
    g.add_argument("--eta", type=float, default=0.1, help="imaginary part of omega")
    g.set_defaults(func=generate)
    c = sub.add_parser("check", help="compare dynamicalG.dat with a dense solve")
    c.add_argument("dir")
    c.add_argument("--shiftk", help="run this ShiftK.out first, in a temporary copy")
    c.add_argument("--tol", type=float, default=1e-4)
    c.set_defaults(func=check)
    args = p.parse_args()
    return args.func(args)


if __name__ == "__main__":
    sys.exit(main())
