"""Render the three-level preparation from Figure 1 of the manuscript."""

from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib import patheffects

# Rows and columns follow the manuscript basis |0>, |1>, |2>.
ENTRY_LABELS = {
    0: r"$0$",
    0.25: r"$1/4$",
    -0.25: r"$-1/4$",
    0.5: r"$1/2$",
    0.5j: r"$i/2$",
    -0.5j: r"$-i/2$",
}


def generate(destination):
    """Draw the block decomposition at preparation time g t_p = pi/4."""
    state = np.array([1, 0, -1j]) / np.sqrt(2)
    rho = np.outer(state, state.conj())
    sectors = [np.diag([1, 1, 0]), np.diag([0, 0, 1])]
    pinched = sum(projector @ rho @ projector for projector in sectors)
    uniform = sum(
        projector * np.trace(projector @ rho) / np.trace(projector)
        for projector in sectors
    )
    intra, inter = pinched - uniform, rho - pinched
    # Match the fills and diagonal hatching of the original TikZ schematic.
    # Classify the sum by its surviving entries so a cancellation stays blank.
    blue, yellow, orange = "#008CF0", "#F5E682", "#FFA500"
    red, purple, green = "#D21E1E", "#A01EAA", "#87BE9C"
    sum_fills = np.where(inter != 0, orange, np.where(intra != 0, green, blue))
    sum_stripes = np.where(intra != 0, purple, "")
    panels = [
        (rho, r"$\rho_0$", sum_fills, sum_stripes),
        (uniform, r"$\mathcal{T}_F(\rho_0)$", blue, ""),
        (intra, r"$I_F(\rho_0)$", yellow, red),
        (inter, r"$C_F(\rho_0)$", orange, ""),
    ]
    style = {
        "font.family": "DejaVu Sans",
        "mathtext.fontset": "stix",
        "pdf.fonttype": 42,
        "hatch.linewidth": 0.95,
    }
    with plt.rc_context(style):
        fig, axes = plt.subplots(1, 4, figsize=(8, 2.07))
        fig.subplots_adjust(left=0.056, right=0.994, bottom=0.16, top=0.78, wspace=0.25)
        ticks = [r"$|0\rangle$", r"$|1\rangle$", r"$|2\rangle$"]
        for ax, (matrix, title, fills, stripes) in zip(axes, panels):
            fills = np.broadcast_to(fills, matrix.shape)
            stripes = np.broadcast_to(stripes, matrix.shape)
            ax.set(xlim=(-0.5, 2.5), ylim=(2.5, -0.5), aspect="equal")
            ax.set_title(title, fontsize=15, pad=6)
            ax.set_xticks(range(3), ticks)
            ax.set_yticks(range(3), ticks if ax is axes[0] else [""] * 3)
            ax.tick_params(length=0, pad=3)
            for row, col in np.ndindex(matrix.shape):
                value = matrix[row, col].round(12)
                fill = fills[row, col] if value else "white"
                stripe = stripes[row, col] if value else ""
                ax.add_patch(
                    Rectangle(
                        (col - 0.5, row - 0.5),
                        1,
                        1,
                        facecolor=fill,
                        edgecolor="#D9E0E3",
                        linewidth=0.6,
                    )
                )
                if stripe:
                    ax.add_patch(
                        Rectangle(
                            (col - 0.5, row - 0.5),
                            1,
                            1,
                            facecolor="none",
                            edgecolor=stripe,
                            linewidth=0,
                            hatch="///",
                        )
                    )
                ax.text(
                    col,
                    row,
                    ENTRY_LABELS[value],
                    ha="center",
                    va="center",
                    fontsize=13 if value else 10,
                    color="#10212D" if value else "#88969A",
                    path_effects=(
                        [patheffects.withStroke(linewidth=2.5, foreground=fill)]
                        if stripe
                        else []
                    ),
                )
            ax.axvline(1.5, color="#394B52", lw=1.35)
            ax.axhline(1.5, color="#394B52", lw=1.35)
            for spine in ax.spines.values():
                spine.set_color("#66757A")
        for left, right, symbol in zip(axes[:-1], axes[1:], ("=", "+", "+")):
            a, b = left.get_position(), right.get_position()
            fig.text(
                (a.x1 + b.x0) / 2,
                (a.y0 + a.y1) / 2,
                symbol,
                fontsize=14,
                ha="center",
                va="center",
                color="#5B666A",
            )
        fig.savefig(
            destination,
            bbox_inches="tight",
            pad_inches=0.055,
            metadata={"CreationDate": None},
        )
        plt.close(fig)


if __name__ == "__main__":
    generate(Path("figures/fig01_block_decomposition.pdf"))
