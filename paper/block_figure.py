"""Figure 1: a coherent ten-level preparation in two rank-five sectors."""

from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch, Rectangle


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


# RGB triplets and overlap fraction from the original schematic.
BLUE = np.array([0, 140, 240]) / 255
YELLOW = np.array([245, 230, 130]) / 255
ORANGE = np.array([255, 128, 0]) / 255
RED_HATCH = "#d21e1e"
PURPLE_HATCH = "#a01eaa"
INTRA_FRACTION = 0.55


def tint(operator, color, limit):
    """Color nonzero entries by modulus, with white reserved for zero."""
    magnitude = np.abs(operator)
    opacity = np.where(magnitude > 0, 0.18 + 0.82 * magnitude / limit, 0)
    return 1 - opacity[..., None] * (1 - color)


def generate(destination):
    rho, uniform, intra, inter = preparation_matrices()
    np.testing.assert_allclose(rho, uniform + intra + inter, atol=1e-15)
    terms = (uniform, intra, inter)
    limit = max(np.abs(term).max() for term in terms)
    uniform_rgb, intra_rgb, inter_rgb = [
        tint(term, color, limit) for term, color in zip(terms, (BLUE, YELLOW, ORANGE))
    ]

    # The inter-sector term occupies separate blocks. Only T and I overlap.
    has_uniform, has_intra, has_inter = (term != 0 for term in terms)
    overlap = has_uniform & has_intra
    composite = np.ones_like(uniform_rgb)
    composite[has_uniform] = uniform_rgb[has_uniform]
    composite[has_intra] = intra_rgb[has_intra]
    composite[has_inter] = inter_rgb[has_inter]
    composite[overlap] = (
        (1 - INTRA_FRACTION) * uniform_rgb[overlap] + INTRA_FRACTION * intra_rgb[overlap]
    )

    panels = (
        (r"$\rho_0$", composite, has_intra, overlap),
        (r"$\mathcal{T}_F(\rho_0)$", uniform_rgb, None, None),
        (r"$I_F(\rho_0)$", intra_rgb, has_intra, None),
        (r"$C_F(\rho_0)$", inter_rgb, None, None),
    )
    hatch = "///"
    with plt.rc_context({"mathtext.fontset": "stix", "pdf.fonttype": 42, "hatch.linewidth": 0.5}):
        fig, axes = plt.subplots(1, 4, figsize=(8.2, 2.45))
        fig.subplots_adjust(left=0.015, right=0.985, top=0.84, bottom=0.21, wspace=0.2)
        for ax, (title, colors, stripes, mixed) in zip(axes, panels):
            ax.imshow(colors, interpolation="nearest", origin="upper")
            if stripes is not None:
                for row, col in np.argwhere(stripes):
                    ink = PURPLE_HATCH if mixed is not None and mixed[row, col] else RED_HATCH
                    ax.add_patch(Rectangle(
                        (col - 0.5, row - 0.5), 1, 1, facecolor="none",
                        edgecolor=ink, hatch=hatch, linewidth=0,
                    ))
            ax.set(xticks=[], yticks=[])
            ax.set_title(title, fontsize=15, pad=5)
            ax.axhline(4.5, color="0.22", lw=0.85)
            ax.axvline(4.5, color="0.22", lw=0.85)

        for left, right, symbol in zip(axes[:-1], axes[1:], ("=", "+", "+")):
            a, b = left.get_position(), right.get_position()
            fig.text((a.x1 + b.x0) / 2, (a.y0 + a.y1) / 2, symbol,
                     fontsize=14, ha="center", va="center")
        overlap_color = (1 - INTRA_FRACTION) * BLUE + INTRA_FRACTION * YELLOW
        handles = [
            Patch(facecolor=BLUE, label="Block-uniform"),
            Patch(facecolor=YELLOW, edgecolor=RED_HATCH, linewidth=0, hatch=hatch, label="Intra-sector"),
            Patch(facecolor=ORANGE, label="Inter-sector"),
            Patch(facecolor=overlap_color, edgecolor=PURPLE_HATCH, linewidth=0,
                  hatch=hatch, label=r"Overlap $\mathcal{T}_F$ and $I_F$"),
        ]
        fig.legend(handles=handles, loc="lower center", ncol=4, frameon=False,
                   fontsize=9, handlelength=1.55, columnspacing=1.6)
        fig.savefig(destination, dpi=240, bbox_inches="tight", pad_inches=0.05,
                    metadata={"CreationDate": None})
        plt.close(fig)


if __name__ == "__main__":
    generate(Path("figures/fig01_block_decomposition.pdf"))
