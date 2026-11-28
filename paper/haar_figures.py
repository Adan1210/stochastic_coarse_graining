"""Generate Figs. 12–15 from shared Haar draws and exact spin dynamics."""

import json
import numpy as np
from scipy.linalg import eigh
from scipy.integrate import cumulative_trapezoid
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from spin_model import hamiltonian


def generate(plot, out):
    plot.mkdir(exist_ok=True, parents=True)
    H, labels = hamiltonian(8)
    E, V = eigh(H)
    assert np.min(np.diff(E)) > 1.0e-11
    sectors = [np.where(labels == m)[0] for m in range(9)]
    d = np.array([len(ids) for ids in sectors])
    agg = (labels == np.arange(9)[:, None]).astype(float)
    states = np.zeros((256, 3))
    states[85, 0] = 1.0
    states[[0, 255], 1] = 1 / np.sqrt(2)
    states[sectors[1], 2] = 1 / np.sqrt(8)
    p0 = agg @ (states**2)
    energy_readout = agg @ (V**2)
    p_omega = energy_readout @ ((V.T @ states) ** 2)
    p_s_omega = (energy_readout @ energy_readout.T / d) @ p0
    plateaus = abs(p_s_omega - p_omega).sum(axis=0) / 2
    bounds = np.array([69 / 70, 0.5, 7 / 8])
    times = np.linspace(0, 100, 10001)
    ks = [100, 1000, 10000]
    rng = np.random.default_rng(27112026)
    covariances = []
    for dm in d:
        X = rng.normal(size=(dm, ks[-1])) + 1j * rng.normal(size=(dm, ks[-1]))
        X /= np.linalg.norm(X, axis=0)
        covariances.append([X[:, :k] @ X[:, :k].conj().T / k for k in ks])
    tv = np.zeros((len(times), 3))
    pst = np.zeros((len(times), 9, 3))
    frob = np.zeros((1001, 3))
    mc = np.zeros_like(frob)
    maxerr = 0.0
    for i, t in enumerate(times):
        U = (V * np.exp(-1j * t * E)) @ V.T
        S = (agg @ (abs(U) ** 2) @ agg.T) / d
        pst[i] = S @ p0
        p = agg @ abs(U @ states) ** 2
        tv[i] = abs(p - pst[i]).sum(axis=0) / 2
        if i % 10:
            continue
        sh = np.zeros((3, 9, 9))
        for m, ids in enumerate(sectors):
            Um = U[:, ids]
            for j, C in enumerate(covariances[m]):
                sh[j, :, m] = agg @ np.sum((Um @ C) * Um.conj(), axis=1).real
        for j, est in enumerate(sh):
            frob[i // 10, j] = np.linalg.norm(est - S) / np.linalg.norm(S)
            ph = est @ p0[:, 2]
            corr = pst[i, :, 2] + p[:, 2] - ph
            mc[i // 10, j] = abs(ph - pst[i, :, 2]).sum() / 2
            maxerr = max(
                maxerr,
                abs(corr.sum() - 1),
                abs(est.sum(axis=0) - 1).max(),
                abs((p[:, 2] - corr) - (ph - pst[i, :, 2])).max(),
            )

    def avg(y, t):
        result = cumulative_trapezoid(y, t, axis=0, initial=0)
        result[1:] /= t[1:].reshape((-1,) + (1,) * (y.ndim - 1))
        result[0] = y[0]
        return result

    atv = avg(tv, times)
    atm = abs(avg(pst, times) - p_omega).sum(axis=1) / 2
    delta_grid = abs(atv[::2] - avg(tv[::2], times[::2])).max()
    delta_grid15 = abs(
        atm[::2] - (abs(avg(pst[::2], times[::2]) - p_omega).sum(axis=1) / 2)
    ).max()
    assert (
        np.max(atv - bounds) < 1e-10 and max(maxerr, mc[0].max(), frob[0].max()) < 1e-10
    )
    names = ["neel", "ghz", "w"]
    data = np.column_stack((times[::10], frob, mc, atv[::10], atm[::10]))
    cols = (
        ["t"]
        + [f"{v}_{k}" for v in ("relative_F", "tv_MC") for k in ks]
        + [f"{v}_{s}" for v in ("mean_TV", "TV_mean") for s in names]
    )
    np.savetxt(
        out / "figures12_15.csv",
        data,
        delimiter=",",
        header=",".join(cols),
        comments="",
    )
    colors = ["#124f82", "#a54b12", "#18736a"]

    def frame(w, h, x, y):
        fig, ax = plt.subplots(figsize=(w, h), layout="constrained")
        ax.set(xlabel=x, ylabel=y, xlim=(0, 100), ylim=(0, None))
        ax.spines[["top", "right"]].set_visible(False)
        return fig, ax

    for curve, ylabel, filename in [
        (
            frob,
            r"$\|\widehat{S}^{(K)}-S\|_F/\|S\|_F$",
            "relative_frobenius_error_SK_8-spins_w_state_new",
        ),
        (
            mc,
            r"$D_{\rm TV}(\widehat{p}^{(K)},p^{\rm s})$",
            "corrected_half_l1_errors_Ks_8-spins_w_state_new",
        ),
    ]:
        fig, ax = frame(6.2, 2.9, r"$Jt$", ylabel)
        for j, k in enumerate(ks):
            ax.plot(
                times[::10], curve[:, j], lw=0.85, color=colors[j], label=f"K = {k:,}"
            )
        ax.set_ylim(0, 1.22 * curve.max())
        ax.legend(ncol=3, frameon=False, fontsize=9)
        fig.savefig(plot / (filename + ".pdf"))
        plt.close(fig)
    for j, s in enumerate(names):
        for y, ref, ylabel, style, filename in [
            (
                atv[:, j],
                bounds[j],
                r"$\langle D_{\rm TV}(p,p^{\rm s})\rangle_T$",
                "initial-state bound",
                f"avg_{'inter' if j == 1 else 'intra'}_half_l1_8-spins_{s}_state",
            ),
            (
                atm[:, j],
                plateaus[j],
                r"$D_{\rm TV}(\langle p^{\rm s}\rangle_T,p^\omega)$",
                "infinite-time limit",
                f"temporal_average_vs_equilibrium8-spins_{s}_state",
            ),
        ]:
            fig, ax = frame(3.8, 2.6, r"$JT$", ylabel)
            ax.plot(times, y, lw=1.1, color=colors[0])
            ax.axhline(
                ref, color=colors[1], lw=1, ls="--", label=f"{style} = {ref:.4f}"
            )
            ax.set_ylim(0, 1.2 * max(np.max(y), ref))
            ax.legend(fontsize=8, frameon=False)
            fig.savefig(plot / (filename + ".pdf"))
            plt.close(fig)
    report = dict(
        seed=27112026,
        dimension=256,
        dt=0.01,
        eigenvalue_minimum_spacing=float(np.diff(E).min()),
        max_identity_or_normalization_error=float(maxerr),
        bounds=bounds.tolist(),
        plateaus=plateaus.tolist(),
        TV_at_zero=mc[0].tolist(),
        quadrature_step_doubling_max_fig14=float(delta_grid),
        quadrature_step_doubling_max_fig15=float(delta_grid15),
    )
    (out / "figures12_15_checks.json").write_text(json.dumps(report, indent=2))
    print(json.dumps(report))
