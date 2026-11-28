"""Compare fixed-time ensemble RMS with exact Haar moments, using new draws."""

import csv
import numpy as np
from scipy.linalg import expm
from spin_model import hamiltonian


def generate(out):
    h, counts = hamiltonian(8)
    target = np.flatnonzero(counts == 1)
    U = expm(-1j * h)[:, target]
    effects = np.array([U[counts == i].conj().T @ U[counts == i] for i in range(9)])
    d = len(target)
    truth = effects.trace(axis1=1, axis2=2).real / d
    variance = (np.sum(abs(effects) ** 2, axis=(1, 2)) / d - truth**2) / (d + 1)
    ks = [100, 1000, 10000]
    rng = np.random.default_rng(27112027)
    errors = []
    for _ in range(256):
        X = rng.normal(size=(d, ks[-1])) + 1j * rng.normal(size=(d, ks[-1]))
        X /= np.linalg.norm(X, axis=0)
        row = []
        for k in ks:
            cov = X[:, :k] @ X[:, :k].conj().T / k
            estimated = np.einsum("mij,ji->m", effects, cov).real
            row.append(np.sum((estimated - truth) ** 2))
        errors.append(row)
    errors = np.array(errors)
    with (out / "haar_scaling.csv").open("w") as f:
        writer = csv.writer(f)
        writer.writerow(
            ["K", "replicas", "RMS_l2_empirical", "RMS_l2_exact", "SE_RMS_delta_method"]
        )
        for j, k in enumerate(ks):
            rms = np.sqrt(errors[:, j].mean())
            writer.writerow(
                [
                    k,
                    len(errors),
                    rms,
                    np.sqrt(variance.sum() / k),
                    errors[:, j].std(ddof=1) / (2 * rms * np.sqrt(len(errors))),
                ]
            )
