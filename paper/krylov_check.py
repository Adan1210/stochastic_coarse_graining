"""Fixed-dimension Lanczos check at t=1 for the open spin chain.

This independent implementation repeats every propagation with the same initial
vector and compares the sector probabilities. It uses two passes through the
three-term recurrence to keep memory bounded. Requires NumPy >=2.0 and SciPy.
"""

import json
import numpy as np
from scipy.linalg import eigh_tridiagonal, expm
from scipy.special import jv


def chain(n):
    index = np.arange(1 << n, dtype=np.uint32)
    populations = np.bitwise_count(index)
    walls = np.bitwise_count((index ^ (index >> 1)) & ((1 << (n - 1)) - 1)).astype(int)
    ends = 2 * ((index & 1).astype(int) + ((index >> (n - 1)) & 1).astype(int)) - 2
    h, g = (1 + np.sqrt(5)) / 4, (5 + np.sqrt(5)) / 8
    diag = h * (2 * populations.astype(int) - n) + n - 1 - 2 * walls - ends

    def apply(vec):
        total = np.zeros_like(vec)
        for site in range(n):
            size = 1 << site
            pair = vec.reshape(-1, 2, size)
            block = total.reshape(-1, 2, size)
            block[:, 0] += pair[:, 1]
            block[:, 1] += pair[:, 0]
        return diag * vec + g * total

    return populations, apply


def paired_propagation(psi, apply, dims, time=1.0):
    alphas, betas = [], []
    q, prev = psi, np.zeros_like(psi)
    for j in range(max(dims)):
        v = apply(q)
        if j:
            v -= betas[-1] * prev
        alpha = np.vdot(q, v).real
        v -= alpha * q
        beta = np.linalg.norm(v)
        alphas.append(alpha)
        betas.append(beta)
        prev, q = q, v / beta
    coeff = []
    for r in dims:
        vals, vecs = eigh_tridiagonal(alphas[:r], betas[: r - 1])
        coeff.append(vecs @ (np.exp(-1j * time * vals) * vecs[0]))
    propagated = [np.zeros_like(psi) for r in dims]
    q, prev = psi, np.zeros_like(psi)
    for j in range(max(dims)):
        for y, c in zip(propagated, coeff):
            if j < len(c):
                y += c[j] * q
        if j + 1 < max(dims):
            v = apply(q) - alphas[j] * q
            if j:
                v -= betas[j - 1] * prev
            prev, q = q, v / betas[j]
    return propagated


def chebyshev(psi, apply, n):
    # A triangle-inequality spectral bound for the Hamiltonian; order 120
    # puts the Bessel tail below double precision for n=8 and n=20.
    g, h = (5 + np.sqrt(5)) / 8, (1 + np.sqrt(5)) / 4
    radius = n * g + (n - 2) * h + 2 * abs(h - 1) + n - 1
    prev, curr = psi, apply(psi) / radius
    y = jv(0, radius) * prev - 2j * jv(1, radius) * curr
    for k in range(2, 121):
        prev, curr = curr, 2 * apply(curr) / radius - prev
        y += 2 * (-1j) ** k * jv(k, radius) * curr
    return y


def run(out):
    results = []
    for n, seeds in [(8, [27112026]), (20, [27112026, 27112027])]:
        groups, apply = chain(n)
        ids = np.flatnonzero(groups == n // 2)
        for seed in seeds:
            rng = np.random.default_rng(seed)
            v = rng.normal(size=len(ids)) + 1j * rng.normal(size=len(ids))
            psi = np.zeros(1 << n, dtype=complex)
            psi[ids] = v / np.linalg.norm(v)
            a, b = paired_propagation(psi, apply, [30, 45])

            def readout(y):
                return np.bincount(groups, weights=np.abs(y) ** 2, minlength=n + 1)

            diff = readout(a) - readout(b)
            row = dict(
                N=n,
                seed=seed,
                time=1.0,
                max_entry_change=float(abs(diff).max()),
                TV_change=float(abs(diff).sum() / 2),
                state_change=float(np.linalg.norm(a - b)),
                norm_error=float(abs(np.linalg.norm(a) - 1)),
            )
            independent = chebyshev(psi, apply, n)
            half = paired_propagation(psi, apply, [30], time=0.5)[0]
            split = paired_propagation(
                half / np.linalg.norm(half), apply, [30], time=0.5
            )[0]
            row["max_entry_r45_vs_chebyshev"] = float(
                abs(readout(b) - readout(independent)).max()
            )
            row["max_entry_r30_two_steps_vs_chebyshev"] = float(
                abs(readout(split) - readout(independent)).max()
            )
            if n == 8:
                ident = np.eye(1 << n)
                dense = np.column_stack([apply(c) for c in ident])
                exact = expm(-1j * dense) @ psi
                row["max_entry_r45_vs_dense"] = float(
                    abs(readout(b) - readout(exact)).max()
                )
                assert row["max_entry_r45_vs_dense"] < 1e-11
            print(row, flush=True)
            results.append(row)
    (out / "krylov_validation.json").write_text(json.dumps(results, indent=2))
