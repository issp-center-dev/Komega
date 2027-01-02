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
"""How many states of an excitation do the chosen operators see?

Antiferromagnetic Heisenberg ring of 8 sites (S = 1/2, J = 1, total Sz = 0).
The excitation at E - E0 = 1.1923549 is doubly degenerate. With the vectors
Sz_i |ground state> for the sites i of a selection, the Sakurai-Sugiura
method gives the poles of the response matrix inside a circle around it, and
``komega.ss_diagnose`` sums the residues of the copies of the pole and
returns the rank of the sum:

    sites {0}     rank 1   (one vector can see one combination only)
    sites {0, 1}  rank 2   (both states)
    sites {0, 4}  rank 1   (two independent vectors, which see the same
                            combination of the two states)

Each result is compared with the dense diagonalization by numpy. Three more
tables show the limits: the result against the parameters of the method, a
doublet which is split by less than the distance of the clusters, and a
rank threshold below the noise of the input.

Run:  python3 residue_rank.py      (KOMEGA_LIB, KOMEGA_BLAS, KOMEGA_LAPACK
                                    select the libraries, as for komega.py)
komega.py is taken from ../../python (source tree and installation); for a
copy of this script elsewhere add the directory of komega.py to PYTHONPATH.
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
# komega.py: ../../python in the source tree and in share/komega; a copy of
# this script elsewhere needs its directory in PYTHONPATH
_PYDIR = os.path.join(HERE, os.pardir, os.pardir, "python")
if os.path.isfile(os.path.join(_PYDIR, "komega.py")):
    sys.path.insert(0, _PYDIR)
import komega  # noqa: E402

NSITE = 8
CENTER, RADIUS = 1.19, 0.1        # circle in E - E0
DIST = 1e-6                       # poles closer than this are one cluster
RANK_TOL = 1e-6                   # relative cut-off of the singular values


# [model]
def heisenberg_ring(nsite, delta=0.0):
    """H in the sector of total Sz = 0, and the bit patterns of the basis.

    The bond between the sites 0 and 1 has the coupling 1 + delta
    (delta != 0 breaks the translation symmetry and splits the doublet).
    """
    states = [s for s in range(1 << nsite) if bin(s).count("1") == nsite // 2]
    index = {s: i for i, s in enumerate(states)}
    h = np.zeros((len(states), len(states)))
    for i, s in enumerate(states):
        for k in range(nsite):
            m = (k + 1) % nsite
            j = 1.0 + delta if k == 0 else 1.0
            if (s >> k) & 1 == (s >> m) & 1:
                h[i, i] += 0.25 * j
            else:
                h[i, i] -= 0.25 * j
                h[index[s ^ (1 << k) ^ (1 << m)], i] += 0.5 * j
    return h, states


def sz(states, site):
    """Diagonal of Sz at the site."""
    return np.array([((s >> site) & 1) - 0.5 for s in states])
# [model-end]


# [response]
def response(hshift, vecs, nq, threshold=1e-13):
    """g[a, b, j] = <v_a|(z_j - H)^-1|v_b> at the quadrature points z_j."""
    nl = vecs.shape[1]
    z = komega.ss_points(nq, CENTER, RADIUS)
    g = np.zeros((nl, nl, nq), dtype=complex)
    for b in range(nl):
        res = komega.solve("bicg", hshift, vecs[:, b], z, left=vecs,
                           threshold=threshold)
        if not res.converged:
            raise RuntimeError("komega_bicg did not converge: %r" % (res.status,))
        g[:, b, :] = res.x
    return g
# [response-end]


def main():
    h, states = heisenberg_ring(NSITE)
    # independent reference: dense diagonalization
    energy, phi = np.linalg.eigh(h)
    e0, ground = energy[0], phi[:, 0]
    hshift = h - e0 * np.eye(len(states))
    inside = np.abs(energy - e0 - CENTER) < RADIUS
    print("dimension %d, E0 = %.10f, %d eigenvalues inside the circle: %s"
          % (len(states), e0, inside.sum(),
             " ".join("%.7f" % x for x in energy[inside] - e0)))

    failed = False
    expected = {(0,): 1, (0, 1): 2, (0, 4): 1}
    print("\n# sites   poles  clusters  rank  singular values of the summed residue"
          "      |R - R_ref|  rank of the input  weight in the circle / total")
    for sites, rank_expected in expected.items():
        vecs = np.stack([sz(states, i) * ground for i in sites], axis=1)
        # [diagnose]
        g = response(hshift, vecs, 32)
        ss = komega.ss_eig(g, CENTER, RADIUS, 8)
        dg = komega.ss_diagnose(ss.eig, ss.weight, DIST, RANK_TOL)
        # [diagnose-end]
        # reference: R = V^T P V with the projector onto the states inside
        pv = phi[:, inside].T @ vecs
        ref = pv.T @ pv
        gram = vecs.T @ vecs
        rank_in = int(np.sum(np.linalg.svd(gram, compute_uv=False)
                             > RANK_TOL * np.linalg.norm(gram, 2)))
        err = np.abs(dg.weight[:, :, 0] - ref).max() if dg.eig.size == 1 else np.nan
        frac = np.trace(dg.weight.sum(axis=2)).real / np.trace(gram)
        print("%-9s %5d %8d %5s  %-42s %9.1e %10d %22.6f"
              % ("{" + ",".join(map(str, sites)) + "}", ss.eig.size, dg.eig.size,
                 " ".join(map(str, dg.rank)),
                 " ".join("%.6e" % x for x in dg.sv[:, 0]) if dg.eig.size else "-",
                 err, rank_in, frac))
        ok = (dg.eig.size == 1 and dg.rank[0] == rank_expected and err < 1e-8
              and abs(dg.eig[0] - (energy[inside] - e0).mean()) < 1e-8
              and dg.nchain == 0)
        failed = failed or not ok

    # [sensitivity]
    # Position and total weight of the cluster against the number of
    # quadrature points, the number of moments and the cut-off of ss_eig
    sites = (0, 1)
    vecs = np.stack([sz(states, i) * ground for i in sites], axis=1)
    pv = phi[:, inside].T @ vecs
    ref = pv.T @ pv
    e_ref = (energy[inside] - e0).mean()
    print("\n# sites {0,1}:  nq nmom    tol  Hankel rank  poles  rank"
          "   |E - E_ref|   |tr R - tr R_ref|")
    for nq, nmom, tol in ((8, 2, 1e-12), (8, 4, 1e-12), (16, 4, 1e-12),
                          (32, 8, 1e-12), (64, 16, 1e-12), (32, 8, 1e-6),
                          (32, 8, 1e-2)):
        g = response(hshift, vecs, nq)
        ss = komega.ss_eig(g, CENTER, RADIUS, nmom, tol)
        dg = komega.ss_diagnose(ss.eig, ss.weight, DIST, RANK_TOL)
        if dg.eig.size == 1:
            print("%17d %4d %6.0e %12d %6d %5d %13.1e %19.1e"
                  % (nq, nmom, tol, ss.rank, ss.eig.size, dg.rank[0],
                     abs(dg.eig[0] - e_ref),
                     abs(np.trace(dg.weight[:, :, 0]) - np.trace(ref))))
        else:
            print("%17d %4d %6.0e %12d %6d   (%d clusters)"
                  % (nq, nmom, tol, ss.rank, ss.eig.size, dg.eig.size))
    # [sensitivity-end]

    # [split]
    # Two different eigenvalues closer than DIST are summed as one cluster:
    # the coupling of one bond is changed by delta, which splits the doublet
    print("\n# sites {0,1}, one bond 1 + delta, dist = %.0e:\n"
          "#   delta   true splitting  poles  clusters  ranks   spread        gap"
          % DIST)
    split_ok = True
    for delta, ncl_expected in ((0.0, 1), (1e-8, 1), (1e-6, 1), (1e-5, 1),
                                (1e-4, 2), (1e-3, 2)):
        hd, _ = heisenberg_ring(NSITE, delta)
        ed, pd = np.linalg.eigh(hd)
        vecs = np.stack([sz(states, i) * pd[:, 0] for i in sites], axis=1)
        level = ed[np.abs(ed - ed[0] - CENTER) < RADIUS] - ed[0]
        g = response(hd - ed[0] * np.eye(len(states)), vecs, 32)
        ss = komega.ss_eig(g, CENTER, RADIUS, 8)
        dg = komega.ss_diagnose(ss.eig, ss.weight, DIST, RANK_TOL)
        print("  %7.0e %16.3e %6d %9d  %-6s %8.1e %10.1e"
              % (delta, level[-1] - level[0], ss.eig.size, dg.eig.size,
                 " ".join(map(str, dg.rank)), dg.spread.max(), dg.gap.min()))
        split_ok = split_ok and dg.eig.size == ncl_expected \
            and dg.rank.sum() == 2 and level.size == 2
    failed = failed or not split_ok
    # [split-end]

    # [noise]
    # The rank threshold must stay above the noise of g: the sites {0,4}
    # (rank 1) with a loose convergence threshold of the solver
    sites = (0, 4)
    vecs = np.stack([sz(states, i) * ground for i in sites], axis=1)
    print("\n# sites {0,4}:  threshold of the solver  poles  sv(2)/sv(1)"
          "   rank with tol = 1e-6, 1e-9, 1e-12")
    for threshold in (1e-13, 1e-6, 1e-4):
        g = response(hshift, vecs, 32, threshold)
        ss = komega.ss_eig(g, CENTER, RADIUS, 8)
        ranks = []
        for rank_tol in (1e-6, 1e-9, 1e-12):
            dg = komega.ss_diagnose(ss.eig, ss.weight, DIST, rank_tol)
            ranks.append(" ".join(map(str, dg.rank)))
        print("%37.0e %6d %12.1e   %s"
              % (threshold, ss.eig.size, dg.sv[1, 0] / dg.sv[0, 0],
                 ", ".join(ranks)))
        if threshold == 1e-13:
            failed = failed or ranks != ["1", "1", "1"]
    # [noise-end]

    if failed:
        print("FAILED: a rank, a position or a summed residue differs from the reference")
        return 1
    print("OK")
    return 0


if __name__ == "__main__":
    sys.exit(main())
