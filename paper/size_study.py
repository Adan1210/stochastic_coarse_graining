"""Infinite-time readout distances for even open chains by exact diagonalization."""

import csv
from pathlib import Path

import numpy as np
from scipy.linalg import eigh

from spin_model import hamiltonian


def stationary_distances(n):
    h, labels = hamiltonian(n)
    energies, basis = eigh(h, overwrite_a=True, driver="evd")
    del h
    groups = [np.flatnonzero(labels == ell) for ell in range(n + 1)]
    states = np.zeros((len(labels), 3))
    states[sum(1 << site for site in range(0, n, 2)), 0] = 1
    states[[0, -1], 1] = 1 / np.sqrt(2)
    states[groups[1], 2] = 1 / np.sqrt(n)
    # Each column gives the diagonal of the block-uniform representative.
    weights = np.array([np.sum(states[g] ** 2, axis=0) / len(g) for g in groups])[
        labels
    ]
    energy_readout = np.array([np.sum(basis[g] ** 2, axis=0) for g in groups])
    amplitudes = basis.T @ states
    q = energy_readout @ (amplitudes**2)
    q_uniform = energy_readout @ ((basis.T**2) @ weights)
    # Distinct-energy dephasing retains coherences within a degenerate eigenspace.
    scale = max(1.0, np.max(abs(energies)))
    tolerance = 32 * np.finfo(float).eps * scale
    cuts = np.flatnonzero(np.diff(energies) > tolerance) + 1
    for block in np.split(np.arange(len(energies)), cuts):
        if len(block) == 1:
            continue
        v = basis[:, block]
        for ell, g in enumerate(groups):
            effect = v[g].T @ v[g]
            np.fill_diagonal(effect, 0)
            for s in range(3):
                a = amplitudes[block, s]
                q[ell, s] += a @ effect @ a
                sigma = v.T @ (weights[:, s, None] * v)
                q_uniform[ell, s] += np.sum(effect * sigma.T)
    for prob in (q, q_uniform):
        np.testing.assert_allclose(prob.sum(axis=0), 1, atol=1e-10, rtol=0)
        if np.min(prob) < -1e-12:
            raise ValueError("Negative dephased probability")
    return abs(q - q_uniform).sum(axis=0) / 2, np.min(np.diff(energies)), len(cuts) + 1


def generate(output):
    rows = []
    for n in (6, 8, 10, 12):
        d, gap, count = stationary_distances(n)
        rows.append((n, *d, gap, count))
        if n == 8:
            np.testing.assert_allclose(
                d, [0.205077585616, 0.008729558366, 0.068920562867], atol=1e-10, rtol=0
            )
    with (output / "size_dependence.csv").open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(
            [
                "N",
                "Neel",
                "GHZ",
                "W",
                "minimum_adjacent_energy_spacing",
                "distinct_energy_blocks",
            ]
        )
        writer.writerows(rows)
    return rows


if __name__ == "__main__":
    import sys

    generate(Path(sys.argv[1]))


def table_tex(rows):
    """Format the three distances, retaining full precision in the source CSV."""
    rows_tex = "".join(
        f"{int(row[0])} & "
        + " & ".join(f"{float(x):.6f}" for x in row[1:4])
        + " "
        + chr(92) * 2
        + "\n"
        for row in rows
    )
    return r"\newcommand{\PaperSizeRows}{%" + "\n" + rows_tex + "}\n"
