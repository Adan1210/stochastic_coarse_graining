# Stochastic coarse-graining of the Ising chain in Julia

**[Figures](gallery/)** · **[Raw data](gallery/data/)** · [Code](src/) · [Paper values](#paper-values)

Julia computes every number, with CUDA on the GPUs for the Monte Carlo trajectories. Python is used only to draw the CSV files with [Matplotlib](src/plot.py). Every published file is sealed in [gallery/SHA256SUMS](gallery/SHA256SUMS), and the software versions are recorded in [gallery/environment.txt](gallery/environment.txt).

The coupling is $J=1$. Time is $t$ and averaging windows have length $T$. The model has open ends, transverse field $g=(5+\sqrt{5})/8$, longitudinal field $h=(1+\sqrt{5})/4$ and an extra longitudinal field $-1$ on each end spin. A bit set to one is an up spin, and sector $\ell$ counts the up spins.

## Reproduce everything

Run one command from the repository root on Linux with Bash, `flock`, Julia 1.12 or newer and Python 3.11+ with `venv`. The NVIDIA driver is needed for the GPU backend.

```bash
bash reproduce.sh                                  # full study, on every visible GPU if there is one
GPU_IDS=0,1,2,3 CPU_THREADS=32 bash reproduce.sh   # choose GPUs and BLAS threads per CPU job
BACKEND=cpu bash reproduce.sh                      # CPU only (the N=22 Monte Carlo is very slow)
```

| Command | What it does |
|---|---|
| `bash reproduce.sh` | Computes everything, draws every figure, verifies the results and replaces `gallery/` |
| `bash reproduce.sh smoke` | Runs the whole pipeline at N=6 and 8 in a few minutes and leaves the result in `runs/` |
| `bash reproduce.sh plot` | Redraws the figures from the published CSV files |
| `bash reproduce.sh verify` | Checks the published data, tables, figures and the values below |
| `bash reproduce.sh test` | Independent CPU tests of the exact solver and the Chebyshev propagator |
| `(cd gallery && sha256sum -c SHA256SUMS)` | Checks every published file byte by byte |

A full run takes about two hours on four NVIDIA A16 GPUs; the exact N=16 diagonalization is the slowest step. For an unattended run use `nohup bash reproduce.sh > reproduce.log 2>&1 &`. If a run is interrupted, continue it with `RESUME=runs/full-<timestamp> bash reproduce.sh`; only checkpoints with a valid SHA-256 and identical sources are reused. The run directory in `runs/` is deleted once `gallery/` has been published.

The first run creates `.venv` with Matplotlib from [requirements.txt](requirements.txt). Set `PYTHON_BOOTSTRAP` to a Python that has `venv` if the system one does not, or `PYTHON` to a Python that already has Matplotlib. `JULIA` selects the Julia executable.

## Repository layout

| Path | Contents |
|---|---|
| [reproduce.sh](reproduce.sh) | The only entry point |
| [src/](src/) | All the code: Julia calculations, Matplotlib drawing and the generators of the gallery READMEs |
| [gallery/](gallery/) | Published figures (PDF and PNG), LaTeX tables, `SHA256SUMS` and `environment.txt` |
| [gallery/extension/](gallery/extension/) | Finite-size figures: Monte Carlo N=16–22, exact metrics N=6–16, field controls |
| [gallery/data/](gallery/data/) | Every CSV behind the figures and tables, unrounded |
| [gallery/data/montecarlo/](gallery/data/montecarlo/) | One folder per size with the 8192 trajectories, pairs, selected pair and diagnostics |

| Code | Role |
|---|---|
| [common.jl](src/common.jl) | Model, sizes and sample counts of the whole study |
| [exact.jl](src/exact.jl) | Exact diagonalization in the two reflection-parity sectors, N=6–16, and field controls |
| [mc.jl](src/mc.jl), [kernels.jl](src/kernels.jl), [propagate.jl](src/propagate.jl) | Matrix-free Chebyshev propagation on CPU or CUDA, one worker per GPU |
| [montecarlo.jl](src/montecarlo.jl), [statistics.jl](src/statistics.jl) | Pair statistics and group summaries of every Monte Carlo size |
| [small.jl](src/small.jl), [scaling.jl](src/scaling.jl), [controls.jl](src/controls.jl) | N=8 dynamics, Haar sampling and the paper tables |
| [tex.jl](src/tex.jl) | LaTeX tables and macros |
| [verify.jl](src/verify.jl), [tests.jl](src/tests.jl) | Consistency checks of the outputs and independent solver tests |
| [plot.py](src/plot.py), [block_figure.py](src/block_figure.py) | Matplotlib rendering only |
| [readme.jl](src/readme.jl), [provenance.jl](src/provenance.jl), [environment.jl](src/environment.jl) | Gallery READMEs, the values below and the environment record |

## Methods

| Result | Calculation | Data |
|---|---|---|
| Figures 2–9 | [Exact evolution](src/small.jl) of five preparations at N=8, step 0.1 up to t=100 | [Magnetization and errors](gallery/data/README.md#figures-29--n8) |
| Figures 10–11 | [Chebyshev propagation](src/mc.jl) at N=20 and [statistics of 4096 disjoint pairs](src/statistics.jl) | [8192 trajectories](gallery/data/montecarlo/N20/) |
| Figures 12–13 | Haar sampling with prefixes of 100, 1000 and 10000 vectors per sector | [Exact and estimated columns](gallery/data/README.md#figures-12-and-13--haar-sampling-at-n8) |
| Figures 14–15 | Trapezoidal running averages with step 0.01 | [Probabilities and averages](gallery/data/README.md#figures-14-and-15--time-averages-at-n8) |
| Tables III and IV | [Parity-block diagonalization](src/exact.jl) at N=6, 8, 10, 12, 14 and 16 | [Sizes](gallery/data/size_dependence.csv) · [Reflection](gallery/data/reflection_parity.csv) |
| Finite-size Monte Carlo | 8192 central-sector inputs at N=16, 18, 20 and 22, propagated to t=1 | [Summary](gallery/data/montecarlo/summary.csv) |
| Field controls | Field sweep 0 ≤ h ≤ 1 and the integrable transverse-field chain, N=6–14 | [Controls](gallery/data/field_controls.csv) |

- **Exact sizes.** Real reflection blocks are assembled directly and diagonalized once with 64-bit-integer BLAS (MKL). Energy levels closer than 32 machine epsilons times the largest absolute energy are merged, and the off-diagonal terms inside a degenerate block are kept. The 16-spin even block is 32896 × 32896. Each size also yields effective dimensions, GHZ bounds, energy variances, the energy-distribution distance and all perfect matchings of the W representative.
- **Monte Carlo.** Input $i$ is drawn with Xoshiro(1234 + i) as complex Gaussian coefficients on the central sector, so every size uses the same seed stream. The propagator is a matrix-free FP64 Chebyshev expansion of the exponential with omitted tail below $10^{-13}$. Every worker first checks a six-spin dense exponential; inputs 1, 2048, 4096, 6144 and 8192 (and 120, 2405, 2406 and 3433 at N=20) are repeated with two half steps. The reference column is the mean of all trajectories; error bars and RMSE use the sample standard deviation of the 4096 pairs.
- **N=8.** Haar sampling uses seed 27112026 for Figs. 12–13 and 27112027 for the 256 independent replicas of the Haar control.
- **Checks.** [verify.jl](src/verify.jl) checks that every probability vector is normalized, that the series, tables and diagnostics agree with each other and that the Haar statistics agree with their exact moments.

## Paper values

The [LaTeX generator](src/tex.jl) and [provenance.jl](src/provenance.jl) write the tables below from the same CSV files. Each Table III row comes from the stationary sector distributions of its size, with $D_{\mathrm{TV}}(p,q)=\frac{1}{2}\sum_{\ell=0}^N |p_\ell-q_\ell|$. Table III compares `Neel` with `central`, `GHZ` with `polarized` and `W` with `tau1`. Table IV compares `W` with `tau1` (distance $A$) and with `tau_plus` (distance $B$), with reduction $100(A-B)/A$. `bash reproduce.sh verify` recomputes these digits.

<!-- paper-values:start -->
<!-- paper-values:end -->

## Use in the manuscript

Copy the PDF files and the `.tex` files of [gallery/](gallery/) into the `figures/` folder of the LaTeX project: [paper_results.tex](gallery/paper_results.tex) holds the N=20 macros, [size_table.tex](gallery/size_table.tex) Table III and [Table_IV_Reflection.tex](gallery/Table_IV_Reflection.tex) Table IV. The method description should state Chebyshev propagation and Haar sampling in Julia.
