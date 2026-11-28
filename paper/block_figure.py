"""Render the manuscript's block-decomposition schematic from its vector geometry."""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgb
from matplotlib.patches import Circle, Rectangle


BLUE = "#008cf0"
YELLOW = "#f5e682"
ORANGE = "#ff8000"
RED = "#d21e1e"
PURPLE = "#a01eaa"
# The original drawing overlays 55% yellow on blue in the diagonal blocks.
OVERLAP = tuple(0.45 * b + 0.55 * y for b, y in zip(to_rgb(BLUE), to_rgb(YELLOW)))


def draw_block(ax, x, fill, stripes=None):
    for offset in (-0.7, -0.5, 0.5, 0.7):
        ax.add_patch(Circle((x + offset, -offset), 0.04, color=fill, linewidth=0))
    block = Rectangle((x - 0.3, -0.3), 0.6, 0.6, facecolor=fill, linewidth=0)
    ax.add_patch(block)
    if stripes:
        for step in range(-3, 4):
            offset = 0.15 * step
            line, = ax.plot([x - 0.8, x + 0.8], [-0.8 + offset, 0.8 + offset],
                            color=stripes, linewidth=0.9)
            line.set_clip_path(block)


def draw_intersector_blocks(ax, x):
    for dx, dy in ((0.6, 0.4), (-1.0, -0.8)):
        ax.add_patch(Rectangle((x + dx, dy), 0.4, 0.4, facecolor=ORANGE, linewidth=0))


def generate(destination):
    # Coordinates are in cm, following the original bracketed schematic.
    with plt.rc_context({"mathtext.fontset": "cm", "pdf.fonttype": 42}):
        fig = plt.figure(figsize=(16.05 / 2.54, 4.15 / 2.54))
        ax = fig.add_axes([0, 0, 1, 1], xlim=(-2.76, 13.29), ylim=(-2.27, 1.88))
        ax.set_aspect("equal")
        ax.set_axis_off()
        centers = (0, 3.8, 7.6, 11.4)
        for x in centers:
            for side in (-1, 1):
                inner, outer = x + side * 1.25, x + side * 1.35
                ax.plot([inner, outer, outer, inner], [1.2, 1.2, -1.2, -1.2],
                        color="black", linewidth=0.8, solid_joinstyle="miter",
                        solid_capstyle="butt")

        draw_block(ax, centers[0], OVERLAP, PURPLE)
        draw_intersector_blocks(ax, centers[0])
        draw_block(ax, centers[1], BLUE)
        draw_block(ax, centers[2], YELLOW, RED)
        draw_intersector_blocks(ax, centers[3])

        titles = (r"$\mathcal{T}_F(\rho_0)$", r"$I_F(\rho_0)$", r"$C_F(\rho_0)$")
        for x, title in zip(centers[1:], titles):
            ax.text(x, 1.50, title, ha="center", va="center", fontsize=11)
        for x, symbol in ((-2.33, r"$\rho_0$"), (-1.75, "$=$"), (1.9, "$=$"),
                          (5.7, "$+$"), (9.5, "$+$")):
            ax.text(x, 0, symbol, ha="center", va="center", fontsize=11)
        labels = (
            (r"$F_\ell\rho_0 F_\ell$", r"$F_\ell\rho_0 F_m,\ \ell\ne m$"),
            (r"$p_\ell E_\ell$", r"$E_\ell=F_\ell/d_\ell$"),
            (r"$F_\ell\rho_0 F_\ell-p_\ell E_\ell$",),
            (r"$F_\ell\rho_0 F_m,\ \ell\ne m$",),
        )
        for x, lines in zip(centers, labels):
            for n, label in enumerate(lines):
                ax.text(x, -1.56 - 0.41 * n, label, ha="center", va="center", fontsize=9.5)
        fig.savefig(destination, metadata={"CreationDate": None})
        plt.close(fig)


if __name__ == "__main__":
    generate(Path("figures/fig01_block_decomposition.pdf"))
