"""Assemble the manuscript figures and their numerical sources."""

import csv
import hashlib
import json
import math
import platform
from importlib.metadata import version
from pathlib import Path
import shutil
import tempfile
from size_study import table_tex

# The right-hand names are the manuscript and repository paths.
FIGURES = (
    ("figura.pdf", "fig01_block_decomposition.pdf"),
    ("plot/magnetization_8-spins_down_state.pdf", "fig02_down.pdf"),
    ("plot/magnetization_8-spins_up_state.pdf", "fig03_up.pdf"),
    ("plot/magnetization_8-spins_neel_state.pdf", "fig04_neel.pdf"),
    ("plot/magnetization_8-spins_ghz_state.pdf", "fig05_ghz.pdf"),
    ("plot/magnetization_8-spins_w_state.pdf", "fig06_w.pdf"),
    ("plot/intra_magnetization_8-spins_neel_state.pdf", "fig07_neel_intra.pdf"),
    ("plot/inter_magnetization_8-spins_ghz_state.pdf", "fig08_ghz_inter.pdf"),
    ("plot/intra_magnetization_8-spins_w_state.pdf", "fig09_w_intra.pdf"),
    ("central_column.pdf", "fig10_central_column.pdf"),
    ("entrywise_rmse.pdf", "fig11_entrywise_rmse.pdf"),
    (
        "plot/relative_frobenius_error_SK_8-spins_w_state_new.pdf",
        "fig12_matrix_error.pdf",
    ),
    (
        "plot/corrected_half_l1_errors_Ks_8-spins_w_state_new.pdf",
        "fig13_column_error.pdf",
    ),
    ("plot/avg_intra_half_l1_8-spins_neel_state.pdf", "fig14a_neel.pdf"),
    ("plot/avg_inter_half_l1_8-spins_ghz_state.pdf", "fig14b_ghz.pdf"),
    ("plot/avg_intra_half_l1_8-spins_w_state.pdf", "fig14c_w.pdf"),
    ("plot/temporal_average_vs_equilibrium8-spins_neel_state.pdf", "fig15a_neel.pdf"),
    ("plot/temporal_average_vs_equilibrium8-spins_ghz_state.pdf", "fig15b_ghz.pdf"),
    ("plot/temporal_average_vs_equilibrium8-spins_w_state.pdf", "fig15c_w.pdf"),
)


def sci(x, decimal_places=2):
    mantissa, exponent = f"{x:.{decimal_places}e}".split("e")
    return rf"{mantissa}\times10^{{{int(exponent)}}}"


def tex_results(r):
    k = r["K"]
    dim = math.comb(r["N"], r["N"] // 2)
    checks = r["checked"]
    ids = ", ".join(str(c["sample_id"]) for c in checks)
    description = "pilot" if k == 32 else "production"
    macros = {
        "NReference": str(k),
        "NPairs": str(k // 2),
        "ReferenceBound": sci(1 / (2 * math.sqrt(k * (dim + 1)))),
        "PairMedian": sci(r["median_tv"], 4),
        "SelectedTV": sci(r["selected_tv"], 4),
        "PeakPairRMSE": sci(r["empirical_peak_rmse"]),
        "BenchmarkOrigin": rf"The {description} ensemble displayed here contains {k} trajectories. Pair {r['selected_pair']} comprises inputs {2*r['selected_pair']-1} and {2*r['selected_pair']} (one-based indices).",
        "BenchmarkChecks": rf"For the displayed {description} ensemble, propagation at $r=45$ and tolerance $10^{{-12}}$ on input IDs {ids} gave a maximum absolute entrywise change of approximately ${sci(max(c['check_max_entry'] for c in checks))}$ and a maximum total-variation change of approximately ${sci(max(c['check_tv'] for c in checks))}$. The largest empirical two-sample entrywise RMSE was ${sci(r['empirical_peak_rmse'])}$, and the largest absolute probability-sum defect over all {k} trajectories was ${sci(r['maximum_normalization_error'])}$.",
        "BenchmarkFiles": rf"The figure archive contains the {k} ordered readout vectors behind Figs.~\ref{{fig:Neel_K2_column_residual}} and~\ref{{fig:Neel_K2_RMSE}}, their seeds and solver diagnostics, all {k // 2} pair distances, and the selected-input comparisons. Both figures use the sample standard deviation with divisor $N_{{\mathrm{{pair}}}}-1$.",
        "FigurePreset": description,
    }
    return "".join(
        rf"\newcommand{{\{key}}}{{{value}}}" + "\n" for key, value in macros.items()
    )


def assemble(small, benchmark, stage):
    summary = json.loads((benchmark / "summary.json").read_text())
    for src, name in FIGURES:
        source = benchmark if name.startswith(("fig10_", "fig11_")) else small
        shutil.copy2(source / src, stage / name)
    data = stage / "data"
    shutil.copytree(small / "tables", data / "small")
    environment = {
        "python": platform.python_version(),
        "packages": {key: version(key) for key in ("numpy", "scipy", "matplotlib")},
        "platform": platform.system(),
        "machine": platform.machine(),
    }
    (data / "environment.json").write_text(json.dumps(environment, indent=2) + "\n")
    runs = data / "benchmark"
    runs.mkdir()
    for name in (
        "run.json",
        "trajectories.csv",
        "summary.json",
        "pairs.csv",
        "column.csv",
    ):
        shutil.copy2(benchmark / name, runs / name)
    (stage / "paper_results.tex").write_text(tex_results(summary))
    with (small / "tables" / "size_dependence.csv").open() as f:
        (stage / "size_table.tex").write_text(table_tex(list(csv.reader(f))[1:]))
    files = sorted(p for p in stage.rglob("*") if p.is_file())
    (stage / "SHA256SUMS").write_text(
        "".join(
            f"{hashlib.sha256(p.read_bytes()).hexdigest()}  {p.relative_to(stage)}\n"
            for p in files
        )
    )


def install(small, benchmark, dest):
    old = dest.with_name(".previous-figures")
    if old.exists() and not dest.exists():
        old.rename(dest)
    if old.exists():
        shutil.rmtree(old)
    with tempfile.TemporaryDirectory(dir=dest.parent, prefix=".figure-release-") as tmp:
        stage = Path(tmp) / "figures"
        stage.mkdir()
        assemble(small, benchmark, stage)
        if dest.exists():
            dest.rename(old)
        try:
            stage.rename(dest)
        except BaseException:
            if old.exists():
                old.rename(dest)
            raise
        if old.exists():
            shutil.rmtree(old)
