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
| [walls.jl](src/walls.jl) | Néel representatives with zero magnetization and a fixed number of domain walls, N=6–14 |
| [tex.jl](src/tex.jl) | LaTeX tables and macros |
| [numbers.jl](src/numbers.jl) | One LaTeX macro for every number the manuscript quotes in its text, read from the published CSV files |
| [verify.jl](src/verify.jl), [tests.jl](src/tests.jl) | Consistency checks of the outputs and independent solver tests |
| [plot.py](src/plot.py), [block_figure.py](src/block_figure.py) | Matplotlib rendering only |
| [readme.jl](src/readme.jl), [provenance.jl](src/provenance.jl), [environment.jl](src/environment.jl) | Gallery READMEs, the values below and the environment record |

## Methods

Figure numbers are those of the manuscript, and every file in [gallery/](gallery/) is named after its figure (for example `fig05_central_column.pdf` is Figure 5), exactly as in the `\includegraphics` of the LaTeX source. The [audit map](gallery/README.md#audit-map) lists, for every figure and table, its file, chain length, the code that computes it and the CSV files it is drawn from.

| Manuscript | Calculation | N | Data |
|---|---|---:|---|
| Figure 1 | [Schematic](src/block_figure.py) of the block decomposition | — | — |
| Figures 2 and 3 | [Exact evolution](src/small.jl) of five preparations, step 0.1 up to t=100, and the intra- and inter-block error terms | 8 | [Magnetization series](gallery/data/README.md#magnetization-series-at-n8-figures-2-and-3) |
| Figures 4 and 9 | Trapezoidal running averages with step 0.01 and their equilibrium limits; values at T=100 and step doubling quoted in the text | 8 | [Readouts and averages](gallery/data/README.md#time-averages-at-n8-figures-4-and-9) |
| Figures 5 and 6 | [Chebyshev propagation](src/mc.jl) on GPUs and [statistics of 4096 disjoint pairs](src/statistics.jl) | 20 | [8192 trajectories](gallery/data/montecarlo/N20/) |
| Figures 7 and 8 | Haar sampling with prefixes of 100, 1000 and 10000 vectors per sector | 8 | [Exact and estimated columns](gallery/data/README.md#haar-sampling-at-n8-figures-7-and-8) |
| Tables III and IV | [Parity-block diagonalization](src/exact.jl) and [tables](src/controls.jl) | 6–16 | [Sizes](gallery/data/size_dependence.csv) · [Reflection](gallery/data/reflection_parity.csv) |
| Finite-size Monte Carlo (additional) | Same propagator for 8192 central-sector inputs per size | 16–22 | [Summary](gallery/data/montecarlo/summary.csv) |
| Domain-wall refinement (text and appendix) | [Parity-block diagonalization](src/walls.jl) of uniform zero-magnetization mixtures with q walls | 6–14 | [Distances](gallery/data/domain_walls.csv) |
| Field controls (additional) | Field sweep 0 ≤ h ≤ 1 and the integrable transverse-field chain | 6–14 | [Controls](gallery/data/field_controls.csv) |

- **Exact sizes.** Real reflection blocks are assembled directly and diagonalized once with 64-bit-integer BLAS (MKL). Energy levels closer than 32 machine epsilons times the largest absolute energy are merged, and the off-diagonal terms inside a degenerate block are kept. The 16-spin even block is 32896 × 32896. Each size also yields effective dimensions, GHZ bounds, energy variances, the energy-distribution distance and all perfect matchings of the W representative.
- **Monte Carlo.** Input $i$ is drawn with Xoshiro(1234 + i) as complex Gaussian coefficients on the central sector, so every size uses the same seed stream. The propagator is a matrix-free FP64 Chebyshev expansion of the exponential with omitted tail below $10^{-13}$. Every worker first checks a six-spin dense exponential; inputs 1, 2048, 4096, 6144 and 8192 (and 120, 2405, 2406 and 3433 at N=20) are repeated with two half steps. The reference column is the mean of all trajectories; error bars and RMSE use the sample standard deviation of the 4096 pairs.
- **N=8.** Haar sampling uses seed 27112026 for Figs. 7–8 and 27112027 for the 256 independent replicas of the Haar control.
- **Checks.** [verify.jl](src/verify.jl) checks that every probability vector is normalized, that the series, tables and diagnostics agree with each other and that the Haar statistics agree with their exact moments.

## Paper values

The [LaTeX generator](src/tex.jl) and [provenance.jl](src/provenance.jl) write the tables below from the same CSV files. Each Table III row comes from the stationary sector distributions of its size, with $D_{\mathrm{TV}}(p,q)=\frac{1}{2}\sum_{\ell=0}^N |p_\ell-q_\ell|$. Table III compares `Neel` with `central`, `GHZ` with `polarized` and `W` with `tau1`. Table IV compares `W` with `tau1` (distance $A$) and with `tau_plus` (distance $B$), with reduction $100(A-B)/A$. `bash reproduce.sh verify` recomputes these digits.

<!-- paper-values:start -->
### Table III · Stationary distance per preparation

| N | Néel | GHZ | W | Sector probabilities |
|---:|---:|---:|---:|:---|
| 6 | 0.166365 | 0.018129 | 0.098897 | [N=6](gallery/data/stationary_N6.csv) |
| 8 | 0.205078 | 0.008730 | 0.068921 | [N=8](gallery/data/stationary_N8.csv) |
| 10 | 0.220843 | 0.000926 | 0.031153 | [N=10](gallery/data/stationary_N10.csv) |
| 12 | 0.237605 | 0.000554 | 0.043225 | [N=12](gallery/data/stationary_N12.csv) |
| 14 | 0.252329 | 0.000067 | 0.034333 | [N=14](gallery/data/stationary_N14.csv) |
| 16 | 0.266616 | 0.000012 | 0.040566 | [N=16](gallery/data/stationary_N16.csv) |

### Table IV · Keeping the reflection parity of W

| N | Original | Positive parity | Difference | Reduction (%) |
|---:|---:|---:|---:|---:|
| 6 | 0.09889736 | 0.06901289 | 0.02988447 | 30.22 |
| 8 | 0.06892056 | 0.04617419 | 0.02274637 | 33.00 |
| 10 | 0.03115321 | 0.02765804 | 0.00349517 | 11.22 |
| 12 | 0.04322477 | 0.03731528 | 0.00590949 | 13.67 |
| 14 | 0.03433317 | 0.03147146 | 0.00286171 | 8.34 |
| 16 | 0.04056632 | 0.03770358 | 0.00286275 | 7.06 |

### Domain-wall representatives of the Néel state

Uniform mixtures with zero magnetization and q domain walls, compared with the exact stationary readout of the Néel state. q=N/2 is the mean number of walls of the unrefined representative, and q=N-1 recovers the Néel readout exactly. [Julia code](src/walls.jl) · [Every q](gallery/data/domain_walls.csv).

| N | q=N/2 | Unrefined (Table III) | q=N-1 |
|---:|---:|---:|---:|
| 6 | 0.17573 | 0.16637 | 6.1e-16 |
| 8 | 0.20709 | 0.20508 | 2.1e-16 |
| 10 | 0.22102 | 0.22084 | 1.0e-15 |
| 12 | 0.23264 | 0.23760 | 7.7e-16 |
| 14 | 0.24400 | 0.25233 | 2.9e-15 |

### Time averages · N=8, T=100

Values at the end of the averaging window. The distance between the averaged distributions integrates the energy-basis phases exactly. The last two columns give the largest change of each diagnostic when the step is doubled from 0.01 to 0.02. [Julia code](src/small.jl).

| State | Averaged distance (Fig. 9) | Averaged prediction to equilibrium (Fig. 4) | Infinite-time limit (Fig. 4) | Between averaged distributions | Step change (Fig. 9) | Step change (Fig. 4) |
|:---|---:|---:|---:|---:|---:|---:|
| [Néel](gallery/data/limit_neel.csv) | 0.20624 | 0.20479 | 0.20508 | 0.20448 | 2.13e-05 | 3.26e-04 |
| [GHZ](gallery/data/limit_ghz.csv) | 0.04714 | 0.00924 | 0.00873 | 0.00886 | 2.44e-05 | 3.26e-04 |
| [W](gallery/data/limit_w.csv) | 0.10893 | 0.06983 | 0.06892 | 0.06969 | 5.69e-04 | 3.26e-04 |

### Haar control · N=8, t=1

Each row summarizes 256 [independent replicas](gallery/data/haar_replicas.csv). The empirical RMS is the root mean of the squared errors stored for each K. The exact RMS follows from the Haar moments. The standard error uses the delta method. [Julia code](src/controls.jl) · [Full results](gallery/data/haar_scaling.csv).

| K | Empirical RMS | Exact RMS | Standard error of the RMS |
|---:|---:|---:|---:|
| 100 | 0.00268139 | 0.00261564 | 7.89975e-05 |
| 1000 | 0.000852119 | 0.000827138 | 2.39636e-05 |
| 10000 | 0.00025083 | 0.000261564 | 6.73095e-06 |

### Central column · N=20, t=1 (Figures 5 and 6)

The 8192 trajectories form 4096 [disjoint pairs](gallery/data/montecarlo/N20/pairs.csv). The median TV is 0.00082613. [Pair 1203](gallery/data/montecarlo/N20/selection.csv) joins inputs 2405 and 2406, with TV 0.00082631. The largest entry of the [`empirical_rmse`](gallery/data/montecarlo/N20/column.csv) column is 0.000283.

Repeating 9 inputs with [two Chebyshev half steps](gallery/data/montecarlo/N20/half_steps.csv) changes the TV by at most 3.17e-16. The largest normalization error over the [512 blocks](gallery/data/montecarlo/N20/blocks.csv) is 8.88e-16. [Julia statistics](src/statistics.jl) · [LaTeX macros](gallery/paper_results.tex).

### Monte Carlo per size · t=1

Each size uses 8192 trajectories seeded with Xoshiro(1234 + i). The pair SD is the largest standard deviation between pairs over the sectors, and the bound is $1/\sqrt{8(d+1)}$, with $d$ the dimension of the central sector. The TV RMS compares disjoint groups of K trajectories with the reference column. [Summary](gallery/data/montecarlo/summary.csv) · [Figures](gallery/extension/).

| N | Largest pair SD | Bound | TV RMS (K=2) | TV RMS (K=28) | Data |
|---:|---:|---:|---:|---:|:---|
| 16 | 0.001151 | 0.003116 | 0.003215 | 0.0008797 | [N=16](gallery/data/montecarlo/N16/) |
| 18 | 0.0005664 | 0.001603 | 0.001678 | 0.0004449 | [N=18](gallery/data/montecarlo/N18/) |
| 20 | 0.0002829 | 0.0008225 | 0.0008688 | 0.0002322 | [N=20](gallery/data/montecarlo/N20/) |
| 22 | 0.0001392 | 0.0004209 | 0.0004477 | 0.0001207 | [N=22](gallery/data/montecarlo/N22/) |
<!-- paper-values:end -->

## Use in the manuscript

Copy the PDF files and the `.tex` files of [gallery/](gallery/) into the `figures/` folder of the LaTeX project; the file names already match the `\includegraphics` commands: [paper_results.tex](gallery/paper_results.tex) holds the N=20 macros, [size_table.tex](gallery/size_table.tex) Table III and [Table_IV_Reflection.tex](gallery/Table_IV_Reflection.tex) Table IV and [paper_numbers.tex](gallery/paper_numbers.tex) every number quoted in the text (load it with `\input{figures/paper_numbers.tex}`), so no value is typed by hand. The method description should state Chebyshev propagation and Haar sampling in Julia.
