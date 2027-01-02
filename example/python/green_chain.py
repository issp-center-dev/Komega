#!/usr/bin/env python3
#
# Komega library - example
#
# This library is free software; you can redistribute it and/or
# modify it under the terms of the GNU Lesser General Public
# License as published by the Free Software Foundation; either
# version 2.1 of the License, or (at your option) any later version.
#
# This library is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
# Lesser General Public License for more details.
#
# You should have received a copy of the GNU Lesser General Public
# License along with this library; if not, write to the Free Software
# Foundation, Inc., 51 Franklin Street, Fifth Floor, Boston, MA  02110-1301  USA
#
# For more details, See `COPYING.LESSER' in the root directory of this library.
#
"""Green's functions of a tight-binding chain with an absorbing end, with
``komega.green``.

The model is the one of the C example ``example/c/green_chain.c``: 100 sites,
hopping 1, and -0.5i on the last site, so that H is not Hermitian.

1. Local Green's function G(omega) = <i0|(omega + i eta - H)^-1|i0> at the
   middle site for 11 frequencies, with H given as a matrix. The table has
   the format of the C example; ``--compare FILE`` checks it against the
   output of that program.
2. Several projections at once: <i|(z - H)^-1|i0> for three sites i and
   seven complex frequencies, with H and H^dagger given as functions.

Both parts are compared with ``numpy.linalg.solve``.

Run:  python3 green_chain.py [--compare OUTPUT_OF_THE_C_EXAMPLE]
(KOMEGA_LIB and KOMEGA_BLAS select the libraries; see komega.py)
"""
import os
import sys

import numpy as np

try:
    import komega
except ImportError:
    # komega.py: installed in ../../python below share/komega, and in
    # python/ of the source tree
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                    "..", "..", "python"))
    import komega

# [model]
NSITE = 100           # number of sites = dimension of the vectors
SITE0 = NSITE // 2    # the site i0 of the Green's function
HOPPING = 1.0         # H[i, i+1] = H[i+1, i] = -hopping
GAMMA = 0.5           # H[N-1, N-1] = -i gamma: absorbing end, H is not Hermitian


def hamiltonian():
    h = np.zeros((NSITE, NSITE), dtype=complex)
    i = np.arange(NSITE - 1)
    h[i, i + 1] = h[i + 1, i] = -HOPPING
    h[-1, -1] = -1j * GAMMA
    return h


def matvec(v):
    """H v without the matrix."""
    out = np.zeros_like(v)
    out[1:] -= HOPPING * v[:-1]
    out[:-1] -= HOPPING * v[1:]
    out[-1] -= 1j * GAMMA * v[-1]
    return out


def matvec_dagger(v):
    """H^dagger v: the sign of the absorbing term changes."""
    out = np.zeros_like(v)
    out[1:] -= HOPPING * v[:-1]
    out[:-1] -= HOPPING * v[1:]
    out[-1] += 1j * GAMMA * v[-1]
    return out
# [model-end]


def direct(h, rhs, z):
    """Dense solutions, shape (ndim, nz)."""
    n = rhs.size
    return np.stack([np.linalg.solve(zk * np.eye(n) - h, rhs) for zk in z], axis=1)


def c_table(path):
    """The lines "omega  Re G  Im G  residual" of the C example."""
    rows = []
    with open(path) as f:
        for line in f:
            w = line.split()
            if len(w) == 4:
                try:
                    rows.append([float(v) for v in w])
                except ValueError:
                    pass
    return np.array(rows)


def main(argv):
    if len(argv) not in (1, 3) or (len(argv) == 3 and argv[1] != "--compare"):
        print("usage: green_chain.py [--compare OUTPUT_OF_THE_C_EXAMPLE]",
              file=sys.stderr)
        return 2
    ok = True
    h = hamiltonian()
    rhs = np.zeros(NSITE)
    rhs[SITE0] = 1.0                                   # |i0>

    # [local]
    z = np.linspace(-2.5, 2.5, 11) + 0.1j
    res = komega.green(h, rhs, z, left=rhs, threshold=1e-10)
    g = res.x[0]                                       # x[a, k]: one projection
    # [local-end]
    err = np.abs(g - direct(h, rhs, z)[SITE0]).max()
    print("1. local Green's function: %s (%d iterations)" % (res.message, res.iterations))
    print("\n#    omega       Re G          Im G       residual")
    for zk, gk, rk in zip(z, g, res.residual):
        print("%10.4f %13.6e %13.6e %9.1e" % (zk.real, gk.real, gk.imag, rk))
    print("max |G - G_direct| = %.2e" % err)
    ok = ok and err < 1e-8
    if len(argv) == 3:
        tab = c_table(argv[2])
        if tab.shape != (z.size, 4) or np.abs(tab[:, 0] - z.real).max() > 1e-12:
            print("FAILED: %s is not the output of green_chain.c" % argv[2])
            return 1
        # the C program prints seven significant digits
        diff = np.abs(tab[:, 1] + 1j * tab[:, 2] - g)
        rel = (diff / np.abs(g)).max()
        print("max |G - G_C| / |G| = %.1e (C example, 7 digits printed)" % rel)
        ok = ok and rel < 2e-6

    # [projections]
    sites = [SITE0 - 1, SITE0, NSITE - 1]
    left = np.zeros((NSITE, len(sites)))
    left[sites, range(len(sites))] = 1.0               # columns |i>
    z2 = np.array([-1.5 + 0.2j, -0.3 + 0.05j, 0.1j, 0.4 - 0.3j, 1.1 + 0.5j,
                   2.2 + 0.1j, 3.0])
    res2 = komega.green(matvec, rhs, z2, left=left, Hdag=matvec_dagger,
                        threshold=1e-10)
    # res2.x[a, k] = <sites[a]| (z2[k] - H)^-1 |i0>
    # [projections-end]
    ref2 = direct(h, rhs, z2)[sites]
    err2 = np.abs(res2.x - ref2).max()
    print("\n2. %d projections, %d frequencies: %s (%d iterations)"
          % (res2.x.shape + (res2.message, res2.iterations)))
    print("#        z               " + "".join("   site %3d            " % s for s in sites))
    for k, zk in enumerate(z2):
        print("%6.2f%+6.2fi " % (zk.real, zk.imag)
              + "".join("  %10.6f%+10.6fi" % (v.real, v.imag) for v in res2.x[:, k]))
    print("max |x - x_direct| = %.2e" % err2)
    ok = ok and err2 < 1e-8

    if not ok:
        print("FAILED: the results differ from the reference")
        return 1
    print("OK")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
