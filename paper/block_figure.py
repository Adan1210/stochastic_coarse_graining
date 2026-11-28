"""Figure 1: a coherent ten-level preparation in two rank-five sectors."""

from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize


def preparation_matrices():
    """Return the four complex operators before converting entries to colors."""
    # A pi/4 pulse between two normalized, orthogonal sector modes |a>, |b>
    # prepares (|a> - i|b>)/sqrt(2). The B envelope mirrors the A envelope.
    weights = np.arange(1, 6, dtype=float)
    state = np.concatenate((weights, -1j * weights[::-1]))
    state /= np.linalg.norm(state)
    rho = np.outer(state, state.conj())

    sector_ids = np.repeat([0, 1], len(weights))
    pinched = np.where(sector_ids[:, None] == sector_ids[None, :], rho, 0)
    populations = np.bincount(sector_ids, weights=rho.diagonal().real)
    per_level = populations / np.bincount(sector_ids)
    uniform = np.diag(per_level[sector_ids])
    return rho, uniform, pinched - uniform, rho - pinched


def display_entries(operator):
    """Keep the real diagonal signed and show the modulus of every coherence."""
    values = np.abs(operator)
    np.fill_diagonal(values, operator.diagonal().real)
    return values


def generate(destination):
    operators = preparation_matrices()
    rho, uniform, intra, inter = operators
    np.testing.assert_allclose(rho, uniform + intra + inter, atol=1e-15)
    limit = max(np.max(np.abs(operator)) for operator in operators)
    norm = Normalize(vmin=-limit, vmax=limit)
    titles = (r"$\rho_0$", r"$\mathcal{T}_F(\rho_0)$", r"$I_F(\rho_0)$", r"$C_F(\rho_0)$")

    with plt.rc_context({"mathtext.fontset": "stix", "pdf.fonttype": 42}):
        fig = plt.figure(figsize=(8.1, 2.2))
        grid = fig.add_gridspec(
            1, 5, width_ratios=[1, 1, 1, 1, 0.055],
            left=0.015, right=0.934, bottom=0.185, top=0.845, wspace=0.09,
        )
        for i, (operator, title) in enumerate(zip(operators, titles)):
            ax = fig.add_subplot(grid[0, i])
            image = ax.imshow(
                display_entries(operator), cmap="RdBu_r", norm=norm,
                interpolation="nearest", origin="upper",
            )
            ax.set(xticks=[], yticks=[])
            ax.set_title(title, fontsize=14, pad=5)
            ax.axhline(4.5, color="0.25", lw=0.9)
            ax.axvline(4.5, color="0.25", lw=0.9)

        colorbar = fig.colorbar(image, cax=fig.add_subplot(grid[0, 4]))
        colorbar.set_ticks([-limit, 0, limit], labels=[r"$-5/22$", "$0$", "$5/22$"])
        colorbar.ax.tick_params(labelsize=10, length=3)
        fig.text(
            0.48, 0.065, r"Diagonal  $X_{jj}$        Off-diagonal  $|X_{jk}|$",
            ha="center", va="center", fontsize=10,
        )
        fig.savefig(destination, dpi=240, bbox_inches="tight", pad_inches=0.05,
                    metadata={"CreationDate": None})
        plt.close(fig)


if __name__ == "__main__":
    generate(Path("figures/fig01_block_decomposition.pdf"))
