#!/usr/bin/env python3
# ISSP Math Library - A library for solving linear systems in materials science
# Copyright (C) 2016 Mitsuaki Kawamura
"""Example of `komega.solve_block` with deflation: dependent right-hand sides.

Heisenberg chain of 8 spins 1/2 (periodic), H = sum_i S_i . S_{i+1}. The
dynamical spin correlation

    G_ij(w) = <0| S^z_i (E_0 + w + i eta - H)^{-1} S^z_j |0>

needs the 8 right-hand sides S^z_j |0>. Their sum vanishes (the ground state
has total S^z = 0), so that the block has rank 7: without deflation the block
solver returns the status 6, with ``deflation=True`` it returns G for the 8
original columns. The result is compared with dense solutions.

Run:  python3 spin_block.py     (exit status 1 on a mismatch)
The script imports komega.py from its own directory; a copy elsewhere needs
that directory (install_dir/share/komega/python) in PYTHONPATH.
This is the Python version of example/c/spin_block.c.
"""
import sys

import numpy as np

import komega

NSPIN = 8


def hamiltonian():
    """Dense H in the basis where bit i of the index is 1 for spin i up."""
    ndim = 1 << NSPIN
    h = np.zeros((ndim, ndim))
    for s in range(ndim):
        for i in range(NSPIN):
            j = (i + 1) % NSPIN
            if (s >> i) & 1 == (s >> j) & 1:
                h[s, s] += 0.25
            else:
                h[s, s] -= 0.25
                h[s ^ (1 << i) ^ (1 << j), s] += 0.5
    return h


def main():
    h = hamiltonian()
    ndim = h.shape[0]
    w, u = np.linalg.eigh(h)
    e0, gs = w[0], u[:, 0]
    print("ground-state energy %.10f" % e0)

    # column j = S^z_j |0>
    index = np.arange(ndim)
    b = np.stack([(((index >> j) & 1) - 0.5) * gs for j in range(NSPIN)], axis=1)
    z = e0 + np.linspace(0.0, 4.0, 41) + 0.1j

    out = komega.solve_block(h, b, z, threshold=1e-10)
    print("without deflation: status %d (%s)"
          % (out.status[1], komega.BLOCK_STATUS_MESSAGE[out.status[1]]))

    out = komega.solve_block(h, b, z, threshold=1e-10, deflation=True)
    print("with deflation:    status %d, %d iterations, %d products with H"
          % (out.status[1], out.iterations, out.products))
    print("  rank of the right-hand sides %d of %d, last width %d, "
          "%d columns left out later, %d restarts"
          % (out.rank, NSPIN, out.width, out.deflated, out.restarts))
    print("  largest residual of a column: %.1e" % out.residual_col.max())

    # dense solutions; the cost of separate solves of the columns
    ref = np.stack([b.T @ np.linalg.solve(zk * np.eye(ndim) - h, b) for zk in z],
                   axis=2)
    err = np.abs(out.x - ref).max()
    total = np.abs(out.x.sum(axis=1)).max()          # sum_j S^z_j |0> = 0
    products = 0
    for j in range(NSPIN):
        one = komega.solve_block(h, b[:, j:j + 1], z, left=b, threshold=1e-10,
                                 deflation=True)
        products += one.products
    print("8 separate solves: %d products with H" % products)
    print("max |G - G(dense)| = %.1e, max |sum_j G_ij| = %.1e" % (err, total))

    sign = (-1.0) ** np.arange(NSPIN)
    spec = -np.einsum("a,abk,b->k", sign, out.x, sign).imag / NSPIN / np.pi
    print("#  w      -Im G(pi, w) / pi")
    for k in range(0, z.size, 4):
        print("  %5.2f  %12.6f" % (z[k].real - e0, spec[k]))

    ok = (out.converged and out.rank == NSPIN - 1 and err < 1e-7
          and total < 1e-7)
    if not ok:
        print("FAILED")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
