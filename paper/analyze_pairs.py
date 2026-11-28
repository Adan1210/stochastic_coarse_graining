"""Reconstruct the two-sample estimates from ordered trajectory probabilities."""

import csv
import json
import math

import matplotlib.pyplot as plt
import numpy as np


def checked_ids(k):
    return {1, (k + 3) // 4, (k + 1) // 2, (3 * k + 3) // 4, k}


def read_chunks(directory, n, k, seed, chunk):
    metadata = [
        "sample_id",
        "seed",
        "numops",
        "numiter",
        "solver_residual",
        "norm_error",
        "checked",
        "check_max_entry",
        "check_tv",
    ]
    fields = metadata + [f"p{i}" for i in range(n + 1)]
    records = []
    selected = checked_ids(k)
    if directory.is_file():
        chunk = k
    for start in range(1, k + 1, chunk):
        end = min(start + chunk - 1, k)
        file = (
            directory if directory.is_file() else directory / f"chunk_{start}_{end}.csv"
        )
        with file.open(newline="") as handle:
            reader = csv.DictReader(handle)
            if reader.fieldnames != fields:
                raise ValueError(f"Unexpected columns in {file}")
            rows = list(reader)
        if [int(row["sample_id"]) for row in rows] != list(range(start, end + 1)):
            raise ValueError(f"Incomplete or unordered IDs in {file}")
        for row in rows:
            i = int(row["sample_id"])
            probs = np.array([float(row[f"p{j}"]) for j in range(n + 1)])
            residual, norm_error = (
                float(row["solver_residual"]),
                float(row["norm_error"]),
            )
            if (
                int(row["seed"]) != seed + i
                or int(row["checked"]) != int(i in selected)
                or min(int(row["numops"]), int(row["numiter"])) < 1
                or not 0 <= residual < 1e-8
                or not 0 <= norm_error < 1e-8
                or not np.isfinite(probs).all()
                or min(probs) < 0
                or max(probs) > 1 + 1e-9
                or abs(probs.sum() - 1) >= 1e-8
                or abs(abs(probs.sum() - 1) - norm_error) > 1e-13
            ):
                raise ValueError(
                    f"Invalid solver diagnostics or probabilities in {file} at sample {i}"
                )
            if i in selected and not all(
                0 <= float(row[key]) < 1e-8 for key in ("check_max_entry", "check_tv")
            ):
                raise ValueError(
                    f"Failed tighter-solver comparison in {file} at sample {i}"
                )
        records.extend(rows)
    return fields, records


def analyze(directory, out, n, k, seed, chunk, historical=None):
    fields, rows = read_chunks(directory, n, k, seed, chunk)
    if (
        directory.is_file()
        and directory.resolve() == (out / "trajectories.csv").resolve()
    ):
        raise ValueError(
            "Choose a different output directory to protect the source table."
        )
    with (out / "trajectories.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)
    q = np.array([[float(row[f"p{ell}"]) for ell in range(n + 1)] for row in rows])
    pairs = (q[::2] + q[1::2]) / 2
    reference = q.mean(axis=0)
    np.testing.assert_allclose(pairs.mean(axis=0), reference, atol=5e-15, rtol=0)
    residuals = pairs - reference
    tv = np.sum(abs(residuals), axis=1) / 2
    median = np.median(tv)
    # Select the lower pair index on a floating-point tie.
    distance = abs(tv - median)
    chosen = np.flatnonzero(distance <= distance.min() + 4 * np.spacing(median))[0]
    sd = pairs.std(axis=0, ddof=1)
    dim = math.comb(n, n // 2)
    plugin = np.sqrt(reference * (1 - reference) / (2 * (dim + 1)))
    uniform = 1 / np.sqrt(8 * (dim + 1))
    ell = np.arange(n + 1)

    def table(name, header, columns):
        np.savetxt(
            out / name,
            np.column_stack(columns),
            delimiter=",",
            header=header,
            comments="",
            fmt="%.17g",
        )

    table(
        "pairs.csv",
        "pair_id,first_id,second_id,tv",
        (np.arange(k // 2) + 1, np.arange(1, k, 2), np.arange(2, k + 1, 2), tv),
    )
    table(
        "column.csv",
        "ell,reference,selected_pair,residual,empirical_rmse,plugin,uniform",
        (
            ell,
            reference,
            pairs[chosen],
            residuals[chosen],
            sd,
            plugin,
            np.full(n + 1, uniform),
        ),
    )
    tests = [
        {
            key: (int(row[key]) if key in ("sample_id", "seed") else float(row[key]))
            for key in ("sample_id", "seed", "check_max_entry", "check_tv")
        }
        for row in rows
        if row["checked"] == "1"
    ]
    result = dict(
        N=n,
        K=k,
        seed=seed,
        pair_count=k // 2,
        median_tv=float(median),
        selected_tv=float(tv[chosen]),
        selected_pair=int(chosen + 1),
        maximum_normalization_error=max(float(r["norm_error"]) for r in rows),
        empirical_peak_rmse=float(max(sd)),
        uniform_bound=float(uniform),
        checked=tests,
    )
    if n == 20 and historical:
        for run, filename in [
            (32, "neel_mc_N20_column.csv"),
            (8192, "neel_mc.N20_n_samples_8192_column.csv"),
        ]:
            old = np.genfromtxt(historical / filename, delimiter=",", names=True)[
                "S_hat"
            ]
            result[f"max_abs_vs_archived_K{run}_column"] = float(
                max(abs(reference - old))
            )
    (out / "summary.json").write_text(json.dumps(result, indent=2) + "\n")
    fig, (upper, lower) = plt.subplots(
        2,
        1,
        sharex=True,
        figsize=(4.3, 3.4),
        height_ratios=(2, 1),
        layout="constrained",
    )
    upper.plot(ell, reference, color="tab:blue", label=f"K = {k}")
    upper.plot(ell, pairs[chosen], "s", ms=3, color="tab:orange", label="K = 2")
    upper.set_ylabel("Sector probability")
    upper.legend(frameon=False)
    lower.axhline(0, color="0.55", lw=0.7)
    lower.errorbar(
        ell, residuals[chosen], yerr=sd, fmt="o", ms=2, capsize=2, color="tab:blue"
    )
    lower.set(
        ylabel="Residual", xlabel=r"Output sector $\ell$", xticks=np.arange(0, n + 1, 2)
    )
    fig.savefig(out / "central_column.pdf")
    plt.close(fig)
    fig, ax = plt.subplots(figsize=(4.3, 2.8), layout="constrained")
    ax.plot(ell, 1e4 * sd, "o-", ms=3, label="Empirical RMSE")
    ax.plot(ell, 1e4 * plugin, "s-", ms=3, label="Sector plug-in")
    ax.axhline(1e4 * uniform, ls=":", color="tab:blue", label="Uniform bound")
    ax.set(
        xlabel=r"Output sector $\ell$",
        ylabel=r"RMSE ($10^{-4}$)",
        xticks=np.arange(0, n + 1, 2),
    )
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.01), ncol=3,
              frameon=False, fontsize=7, handlelength=1.6, columnspacing=0.9)
    fig.savefig(out / "entrywise_rmse.pdf")
    plt.close(fig)
    return result
