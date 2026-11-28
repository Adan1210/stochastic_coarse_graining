"""Render the matrix decomposition in Fig. 1. Argument: output PDF."""

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm


def generate(destination):
    state = np.array([1.0, 1.0, 1.0, 2.0]) / np.sqrt(7.0)
    rho = np.outer(state, state)
    sector = np.array([0, 0, 1, 1])
    pinch = rho * (sector[:, None] == sector[None, :])
    tau = np.diag(np.array([rho.diagonal()[sector == m].sum() / 2 for m in sector]))
    intra = pinch - tau
    inter = rho - pinch
    assert np.allclose(rho, tau + intra + inter)
    fig, axes = plt.subplots(1, 4, figsize=(8.1, 2.45), layout="constrained")
    ops = [rho, tau, intra, inter]
    titles = [
        r"$\rho_0$",
        r"$\mathcal{T}_F(\rho_0)$",
        r"$I_F(\rho_0)$",
        r"$C_F(\rho_0)$",
    ]
    for ax, op, title in zip(axes, ops, titles):
        im = ax.imshow(
            op, cmap="RdBu_r", norm=TwoSlopeNorm(vmin=-4 / 7, vcenter=0, vmax=4 / 7)
        )
        ax.set(xticks=[], yticks=[], title=title)
        ax.axhline(1.5, color=".28", lw=1)
        ax.axvline(1.5, color=".28", lw=1)
    cb = fig.colorbar(im, ax=axes, fraction=0.025, pad=0.03, ticks=[-4 / 7, 0, 4 / 7])
    cb.set_ticklabels(["−4/7", "0", "4/7"])
    fig.savefig(destination)
    plt.close(fig)
