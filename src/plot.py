"""Render Julia CSVs with Matplotlib. No numerical analysis runs here."""
import csv
import os
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import NullLocator

import block_figure

ROOT = Path(__file__).resolve().parents[1]
GALLERY = Path(os.environ.get("SCG_OUTPUT", ROOT / "gallery"))
DATA = GALLERY / "data"
MC = DATA / "montecarlo"
BLUE, RUST, GREEN, PLUM = "#145981", "#bd471c", "#137866", "#6b4c9a"
STATES = ("down", "up", "neel", "ghz", "w")
plt.rcParams.update({
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.labelsize": 12, "legend.frameon": False, "legend.fontsize": 9,
    "lines.linewidth": 1.1, "pdf.fonttype": 42, "font.size": 10,
})


def read(path):
    with path.open(newline="") as f:
        rows = csv.DictReader(f)
        columns = {field: [] for field in rows.fieldnames}
        for row in rows:
            for name, value in row.items():
                columns[name].append(float(value))
    return columns


def save(fig, dest, name):
    fig.savefig(dest / f"{name}.pdf", metadata={"CreationDate": None})
    fig.savefig(dest / f"{name}.png", dpi=220)
    plt.close(fig)


def frame(xlabel, ylabel, size=(5.8, 3.25)):
    fig, ax = plt.subplots(figsize=size, layout="constrained")
    ax.set(xlabel=xlabel, ylabel=ylabel)
    ax.grid(axis="y", alpha=0.14)
    ax.margins(x=0)
    return fig, ax


def legend(ax, n):
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1), ncol=n, columnspacing=1.4)


def small(dest):
    """N=8 figures. File names follow the manuscript numbering (Fig. 2a ... Fig. 9c)."""
    save(block_figure.draw(), dest, "fig01_block_decomposition")
    errors = iter("abc")
    for i, (panel, state) in enumerate(zip("abcde", STATES), 2):
        a = read(DATA / f"{state}.csv")
        fig, ax = frame(r"$t$", r"$\langle M_z\rangle$")
        ax.plot(a["t"], a["exact"], color="black", label="Exact")
        ax.plot(a["t"], a["stochastic"], "--", color=BLUE, label="Stochastic")
        if i >= 4:
            ax.plot(a["t"], a["corrected"], ":", color=RUST, label="Corrected")
        legend(ax, 3)
        save(fig, dest, f"fig02{panel}_{state}")
        if i >= 4:
            term = "inter" if state == "ghz" else "intra"
            fig, ax = frame(r"$t$", rf"$\sum_\ell\mu_\ell\varepsilon_\ell^{{\mathrm{{{term}}}}}(t)$")
            ax.plot(a["t"], a[term], color=BLUE)
            save(fig, dest, f"fig03{next(errors)}_{state}_{term}")

    a = read(DATA / "haar.csv")
    for prefix, ylabel, name in (
        ("F", r"$\|\widehat{S}^{(K)}-S\|_F/\|S\|_F$", "fig07_matrix_error"),
        ("TV", r"$D_{\rm TV}(\widehat{p}^{(K)},p^{\rm s})$", "fig08_column_error"),
    ):
        fig, ax = frame(r"$t$", ylabel, (6.3, 3.2))
        for k, color in zip((100, 1000, 10000), (BLUE, RUST, GREEN)):
            ax.plot(a["t"], a[f"{prefix}_{k}"], lw=0.9, color=color, label=f"K = {k:,}")
        ax.set_ylim(bottom=0)
        legend(ax, 3)
        save(fig, dest, name)

    for suffix, state in zip("abc", STATES[2:]):
        a = read(DATA / f"average_{state}.csv")
        refs = read(DATA / f"limit_{state}.csv")
        for num, key, ref, title, ylabel in (
            ("09", "mean_TV", "bound", "Initial-state bound", r"$\langle D_{\rm TV}(p,p^{\rm s})\rangle_T$"),
            ("04", "TV_mean", "plateau", "Infinite-time limit", r"$D_{\rm TV}(\langle p^{\rm s}\rangle_T,p^\omega)$"),
        ):
            fig, ax = frame(r"$T$", ylabel, (4.7, 3.15))
            ax.plot(a["T"], a[key], color=BLUE)
            y = refs[ref][0]
            ax.axhline(y, ls="--", color=RUST, label=f"{title} = {y:.4f}")
            ax.set_ylim(bottom=0)
            legend(ax, 1)
            save(fig, dest, f"fig{num}{suffix}_{state}")


def benchmark(dest, source, k, names=("fig05_central_column", "fig06_entrywise_rmse")):
    a = read(source)
    ell = a["ell"]
    ticks = ell[::2]
    fig, (ax, residual) = plt.subplots(
        2, 1, figsize=(5.8, 4.5), sharex=True, height_ratios=(2, 1), layout="constrained"
    )
    ax.plot(ell, a["reference"], color=BLUE, label=f"K = {k:,}")
    ax.plot(ell, a["selected_pair"], "s", color=RUST, ms=4, label="K = 2")
    ax.set_ylabel("Sector probability")
    ax.legend()
    residual.axhline(0, color="0.55", lw=0.7)
    residual.errorbar(ell, a["residual"], yerr=a["empirical_rmse"], fmt="o", ms=3,
                      capsize=2, color=BLUE)
    residual.set(ylabel="Residual", xlabel=r"Output sector $\ell$", xticks=ticks)
    residual.ticklabel_format(axis="y", style="sci", scilimits=(0, 0))
    save(fig, dest, names[0])
    fig, ax = frame(r"Output sector $\ell$", "RMSE")
    ax.plot(ell, a["empirical_rmse"], "o-", ms=4, color=BLUE, label="Empirical RMSE")
    ax.plot(ell, a["plugin"], "s-", ms=4, color=RUST, label="Sector plug-in")
    ax.plot(ell, a["uniform"], ":", color=GREEN, lw=1.4, label="Uniform bound")  # dotted, as in the caption
    ax.set_xticks(ticks)
    ax.ticklabel_format(axis="y", style="sci", scilimits=(0, 0))
    ax.margins(x=0.025)
    legend(ax, 3)
    save(fig, dest, names[1])


def stationary(dest, source):
    a = read(source / "size_dependence.csv")
    b = read(source / "reflection_parity.csv")
    powers = read(source / "power_laws.csv")
    for name in ("stationary_TV_scaling", "W_reflection_symmetry_comparison",
                 "W_reflection_symmetry_loglog"):
        fig, ax = frame("N", "Stationary TV distance")
        if name == "stationary_TV_scaling":
            for key, marker, label in (("Neel", "o", "Néel"), ("GHZ", "s", "GHZ"), ("W", "D", "W")):
                ax.plot(a["N"], a[key], marker=marker, label=label)
            for alpha in ("0.5", "1", "2"):
                ax.plot(a["N"], powers[f"power_{alpha}"], "--", label=rf"$N^{{-{alpha}}}$")
        else:
            ax.plot(b["N"], b["D_TV_tau1"], "o-", label="Original representative")
            ax.plot(b["N"], b["D_TV_tau1_plus"], "D-", label="Positive parity representative")
        if not name.endswith("comparison"):
            ax.set(xscale="log", yscale="log")
            ax.xaxis.set_minor_locator(NullLocator())
        ax.set_xticks(a["N"], [str(int(n)) for n in a["N"]])
        ax.margins(x=0.04)
        legend(ax, 3)
        save(fig, dest, name)


def graph(dest, name, a, x, ylabel, curves, log=False):
    fig, ax = frame("Number of spins N" if x == "N" else "Longitudinal field h", ylabel)
    for (key, label), marker, color in zip(curves, "os^D", (BLUE, RUST, GREEN, PLUM)):
        ax.plot(a[x], a[key], marker=marker, ms=4, color=color, label=label)
    if log:
        ax.set_yscale("log")
    if x == "N":
        ax.set_xticks(a[x], [str(int(n)) for n in a[x]])
    ax.margins(x=0.04)
    ax.legend()
    save(fig, dest, name)


def select(a, field, value, order):
    indices = sorted((i for i, x in enumerate(a[field]) if x == value), key=a[order].__getitem__)
    return {key: [col[i] for i in indices] for key, col in a.items()}


def extension(dest):
    """Finite-size study: exact N=6-16, field controls and Monte Carlo N=16-22."""
    dest.mkdir(parents=True, exist_ok=True)
    a = read(DATA / "exact_metrics.csv")
    graph(dest, "reflection", a, "N", "TV reduction (%)",
          [("reduction_percent", "Reflection"), ("mix_percent", "Matching mixture")])
    graph(dest, "ghz_bounds", a, "N", "GHZ distance and bounds",
          [("GHZ", "Observed"), ("overlap", "Overlap"), ("second", "Second moment"),
           ("fourth", "Fourth moment")], True)
    graph(dest, "effective_dimension", a, "N", "Effective dimension",
          [("deff_" + k, k) for k in ("Neel", "GHZ", "W")], True)
    graph(dest, "energy_vs_readout", a, "N", "Total variation",
          [("W_spectral_TV", "Energy (original)"), ("plus_spectral_TV", "Energy (even)"),
           ("W", "Readout (original)"), ("Wplus", "Readout (even)")], True)
    controls = read(DATA / "field_controls.csv")
    fields = select(controls, "edge", 1, "h")
    for size in sorted(set(fields["N"])):
        graph(dest, f"field_N{int(size)}", select(fields, "N", size, "h"), "h",
              "GHZ distance and overlap", [("GHZ", "Observed"), ("overlap", "Overlap")])
    c = select(controls, "edge", 0, "N")
    c["original"] = [a["W"][a["N"].index(n)] for n in c["N"]]
    graph(dest, "transverse_control", c, "N", "Stationary W distance",
          [("W", "Transverse only"), ("original", "Original fields")])
    mc = select(read(MC / "summary.csv"), "K", 2, "N")
    for n, k in zip(mc["N"], mc["samples"]):
        n = int(n)
        benchmark(dest, MC / f"N{n}" / "column.csv", int(k),
                  (f"central_column_N{n}", f"entrywise_rmse_N{n}"))
    graph(dest, "mc_scaling", mc, "N", "Pair SD and RMS bound",
          [("peak_sd", "Empirical SD"), ("entry_bound", "RMS bound")], True)


if __name__ == "__main__":
    dest = GALLERY
    dest.mkdir(parents=True, exist_ok=True)
    small(dest)
    # Same choice as PAPER_N in common.jl.
    paper = MC / ("N8" if os.environ.get("SCG_MODE") == "smoke" else "N20")
    samples = len(read(paper / "pairs.csv")["pair_id"]) * 2
    benchmark(dest, paper / "column.csv", samples)
    stationary(dest, DATA)
    extension(dest / "extension")
