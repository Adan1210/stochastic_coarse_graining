"""Open-boundary spin-chain Hamiltonian and magnetization labels. Equations use Pauli eigenvalues ±1."""

import numpy as np


def hamiltonian(n):
    states = np.arange(2**n)
    z = 2 * ((states[:, None] >> np.arange(n)) & 1) - 1
    coupling = 1.0
    g = (5 + np.sqrt(5)) / 8
    h = (1 + np.sqrt(5)) / 4
    diagonal = h * z[:, 1:-1].sum(axis=1)
    diagonal += (h - coupling) * (z[:, 0] + z[:, -1])
    diagonal += coupling * (z[:, :-1] * z[:, 1:]).sum(axis=1)
    result = np.diag(diagonal)
    for site in range(n):
        result[states, states ^ (1 << site)] = g
    return result, ((z + 1) // 2).sum(axis=1)
