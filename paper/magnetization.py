"""Sector-resolved magnetization dynamics for Figs. 2–9."""

import json

import matplotlib.pyplot as plt
import numpy as np
from scipy.linalg import eigh, expm

from spin_model import hamiltonian

STATES = ("down", "up", "neel", "ghz", "w")
SIGNALS = ("exact", "predictor", "corrected", "intra", "inter")


def generate(plot, output, reference):
    h, labels = hamiltonian(8)
    energies, vectors = eigh(h)
    sectors = (labels == np.arange(9)[:, None]).astype(float)
    dims = sectors.sum(axis=1)
    mu = np.arange(9) / 4 - 1
    initial = np.zeros((256, len(STATES)))
    initial[0, 0] = initial[-1, 1] = initial[85, 2] = 1
    initial[[0, 255], 3] = 1 / np.sqrt(2)
    initial[labels == 1, 4] = 1 / np.sqrt(8)
    input_weights = sectors @ initial**2
    times = np.linspace(0, 100, 1001)
    values = np.empty((len(times), len(STATES), len(SIGNALS)))
    closure = direct = 0.0
    blocks = [
        (ids, initial[ids]) for ids in [np.where(labels == m)[0] for m in range(9)]
    ]
    for i, t in enumerate(times):
        u = (vectors * np.exp(-1j * t * energies)) @ vectors.T
        exact = sectors @ abs(u @ initial) ** 2
        prediction = (sectors @ abs(u) ** 2 @ sectors.T / dims) @ input_weights
        # Pinching the preparation removes inter-sector coherence and preserves each block.
        pinched = sum(
            sectors @ abs(u[:, ids] @ amplitudes) ** 2 for ids, amplitudes in blocks
        )
        intra = mu @ (pinched - prediction)
        inter = mu @ (exact - pinched)
        values[i] = np.column_stack(
            (mu @ exact, mu @ prediction, mu @ prediction + intra + inter, intra, inter)
        )
        closure = max(closure, abs((exact - prediction)[:, :2]).sum(axis=0).max())
        if i in (0, 10, 70):
            independent = expm(-1j * h * t) @ initial
            direct = max(direct, abs(exact - sectors @ abs(independent) ** 2).max())
    error = np.max(abs(values[:, :, 0] - values[:, :, 2]))
    forbidden = max(
        abs(values[:, [0, 1, 3], 3]).max(), abs(values[:, [0, 1, 2, 4], 4]).max()
    )
    if max(closure, direct, error, forbidden) > 1e-10:
        raise ValueError("Magnetization verification failed")
    cols = [f"{state}_{signal}" for state in STATES for signal in SIGNALS]
    np.savetxt(
        output / "magnetization.csv",
        np.column_stack((times, values.reshape(len(times), -1))),
        delimiter=",",
        comments="",
        header="time," + ",".join(cols),
    )
    archived = np.genfromtxt(
        reference / "magnetization_8-spins_w_state_data.csv", delimiter=",", names=True
    )
    historical = np.genfromtxt(
        reference / "errors_8-spins_w_state_data.csv", delimiter=",", names=True
    )
    np.testing.assert_allclose(archived["time"], times, atol=1e-12)
    np.testing.assert_allclose(historical["time"], times, atol=1e-12)
    checks = {
        k: float(np.max(abs(values[:, 4, j] - archived[k])))
        for j, k in enumerate(archived.dtype.names[1:])
    }
    checks["W_intra"] = float(np.max(abs(values[:, 4, 3] - historical["error_intra"])))
    checks["W_inter"] = float(np.max(abs(values[:, 4, 4] - historical["error_inter"])))
    if max(checks.values()) > 1e-10:
        raise ValueError("Archived W-state series failed the 1e-10 absolute tolerance")
    report = dict(
        polarized_max_l1=float(closure),
        max_expm_difference=float(direct),
        max_decomposition_difference=float(error),
        forbidden_component_max=float(forbidden),
        historical_W_differences=checks,
    )
    (output / "magnetization_checks.json").write_text(json.dumps(report, indent=2))
    for j, state in enumerate(STATES):
        fig, ax = plt.subplots(figsize=(4.2, 2.7), layout="constrained")
        ax.plot(times, values[:, j, 0], color="black", lw=1, label="Exact")
        ax.plot(
            times, values[:, j, 1], "--", color="tab:blue", lw=0.85, label="Stochastic"
        )
        if state not in ("up", "down"):
            ax.plot(
                times, values[:, j, 2], ":", color="tab:red", lw=1, label="Corrected"
            )
        ax.set(xlabel=r"$Jt$", ylabel=r"$\langle M_z\rangle$", xlim=(0, 100))
        ax.legend(frameon=False, fontsize=8)
        fig.savefig(plot / f"magnetization_8-spins_{state}_state.pdf")
        plt.close(fig)
        if state in ("neel", "ghz", "w"):
            kind = "inter" if state == "ghz" else "intra"
            fig, ax = plt.subplots(figsize=(4.2, 2.7), layout="constrained")
            ax.plot(times, values[:, j, SIGNALS.index(kind)], lw=0.85, color="tab:blue")
            ax.set(
                xlabel=r"$Jt$",
                ylabel=r"$\sum_\ell\mu_\ell\varepsilon_\ell^{\mathrm{"
                + kind
                + r"}}(t)$",
                xlim=(0, 100),
            )
            fig.savefig(plot / f"{kind}_magnetization_8-spins_{state}_state.pdf")
            plt.close(fig)
    return report
