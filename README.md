# Reproduce the coarse-grained spin-chain figures

From the repository root, run one command on your CPU server:

```bash
bash reproduce.sh
```

The launcher prepares its Python and Julia environments, regenerates all 15 manuscript figures (19 PDF panels), generates Table III from the finite-size study, and writes a self-contained **figures/** directory. The default production ensemble has 8192 trajectories for the N=20 central magnetization column. First use requires internet access, Python 3.11+ with venv, and Julia 1.12 (tested with 1.12.7). Set `JULIA` or `PYTHON_BOOTSTRAP` if the executables are outside PATH. TeX is only needed to compile the manuscript.

## The checked-in figures and the production edition

The checked-in figures use the **8192-trajectory production ensemble** at N=20. Run `bash reproduce.sh` for the manuscript edition or `bash reproduce.sh --pilot` for a 32-input test. The pilot and production presets use the same Hamiltonian, time grids, one-based seed schedule, estimators and filenames. The release records its actual K, pair count, selected pair and numerical checks. For Figs. 10 and 11, [trajectories.csv](figures/data/benchmark/trajectories.csv) records the 8192 ordered readout vectors, seeds and solver diagnostics, including the five higher-accuracy comparisons. [pairs.csv](figures/data/benchmark/pairs.csv) records the 4096 disjoint pair distances and their input IDs. `figures/SHA256SUMS` lists hashes of the released files. PDF metadata and floating-point roundoff may vary across machines.

Copy the **whole** directory to the manuscript project. From the repository root:

```bash
cp -R figures /path/to/manuscript/
cd /path/to/manuscript
latexmk -pdf main_arxiv.tex
```

All graphic paths are relative to `main_arxiv.tex`. The manuscript reads `figures/paper_results.tex` and `figures/size_table.tex` for its sampled quantities and size table. Copying the directory and recompiling updates the figures, captions and numerical text together. You can replace the same directory in Overleaf and select pdfLaTeX.

To regenerate **only Figure 1** using the latest generator on GitHub, run this from the repository root on the production server (with its existing Python environment).

```bash
git fetch origin main && git show FETCH_HEAD:paper/block_figure.py | .venv/bin/python -
```

The command writes `figures/fig01_block_decomposition.pdf`. To reproduce the exact edition in an already checked-out revision, use its local generator instead.

```bash
.venv/bin/python paper/block_figure.py
```

## Figure map

| Manuscript | Files in `figures/` | Calculation and numerical source |
|---|---|---|
| Fig. 1 | `fig01_block_decomposition.pdf` | Two rank-five sectors coupled by a π/4 preparation pulse. The state in level order 0–9 is (1, 2, 3, 4, 5, −5i, −4i, −3i, −2i, −i)/√110. Blue marks the block-uniform term, red hatching on yellow the intra-sector term, and orange the inter-sector term. The component fills deepen with the entrywise modulus. The first panel overlays these contributions, with a 45% blue / 55% yellow RGB blend and purple hatching at overlapping cells. The signed and complex entries are summed before rendering. For example, the level-0 population is 1/10 − 1/11 = 1/110. The decomposition uses the full complex operators in [paper/block_figure.py](paper/block_figure.py). |
| Figs. 2–6 | `fig02_down.pdf` to `fig06_w.pdf` | Dense N=8 unitary evolution for five preparations, Jt=0 to 100 with step 0.1. Source time series in `data/small/magnetization.csv` |
| Figs. 7–9 | `fig07_neel_intra.pdf` to `fig09_w_intra.pdf` | Magnetization-weighted structural error from the same series |
| Figs. 10–11 | `fig10_central_column.pdf`, `fig11_entrywise_rmse.pdf` | N=20, m=10, Jt=1. Ordered raw probabilities, reference column, disjoint pairs, standard deviations and validation results in `data/benchmark/` |
| Figs. 12–13 | `fig12_matrix_error.pdf`, `fig13_column_error.pdf` | Relative matrix error and W-column total variation for K=100, 1000, 10000. `data/small/figures12_15.csv` |
| Figs. 14–15 | `fig14a_neel.pdf` through `fig15c_w.pdf` | Running averages on a 0.01 grid, with step-doubling diagnostics. The time series and checks are in `data/small/` |
| Size table | `size_table.tex` | Exact energy dephasing at N=6, 8, 10, 12. Full-precision results in `data/small/size_dependence.csv` |

## Reproducibility details

Bits encode Pauli-z eigenvalues; one denotes spin up. The readout counts up spins and the magnetization per spin is 2ℓ/N−1. The open-chain couplings are J=1, g=(5+√5)/8 and h=(1+√5)/4, with an extra −J longitudinal field on each end. The dense and matrix-free implementations use these same parameters. The time average dephases both preparations within distinct-energy eigenspaces before comparison. The W-state time series are checked at all 1001 times against upstream CSVs. Three dense exponential evaluations independently check the small-chain propagator.

Each 20-spin input uses Julia Xoshiro(1234 + sample ID), with a normalized complex Gaussian vector on the central sector. KrylovKit 0.10.4 propagates in the full 2²⁰-dimensional Hilbert space with dimension 30 and tolerance 1e−9, monitoring convergence and the probability sum. Five inputs selected before computing the final statistics also use dimension 45 and tolerance 1e−12. Their IDs in production are 1, 2048, 4096, 6144 and 8192. The raw CSV records both the maximum entrywise difference and total-variation change for these inputs. Unchecked inputs have NaN in these two fields.

The reference is the mean of all trajectories. Disjoint pairs are (1,2), (3,4), and so on. The representative pair has TV distance closest to the median, with numerical ties resolved by the earlier ID. The error bars in Fig. 10 and the empirical RMSE in Fig. 11 use the entrywise sample standard deviation over the 4096 pairs, with divisor N_pair − 1 = 4095 in production. The comparison curves are the reference-column plug-in estimate and the Haar uniform bound 1/√[8(d+1)]. This is an internal comparison because all pairs contribute to the pooled reference.

For Figs. 12–13 the NumPy seed is 27112026 with nested prefixes of the same Haar draws. The separate fixed-time scaling test uses seed 27112027 across 256 replicates. The N=8 running averages and exact infinite-time levels use independent numerical constructions. The finite-size CSV records the minimum adjacent level spacing and distinct-energy block count.

## Server settings and restart

The default uses one Julia worker with four threads and saves complete chunks of 16 trajectories atomically under `runs/production/benchmark/chunks/`. For example, `PAPER_JOBS=2 PAPER_THREADS=4 bash reproduce.sh` uses two workers with four threads each. Each worker stores several dozen 16 MiB complex vectors; reserve memory for all concurrent workers. N=12 dense diagonalization also requires memory for several 4096-square matrices. Work on a filesystem supporting POSIX locks and atomic renames. Running the identical command again reuses completed compatible chunks. A mismatched seed, thread count, Julia version, chunk size or propagation source prevents incompatible resumption. If a chunk fails validation, move the named file aside and retry. New figures are installed together after all outputs are ready. The script performs no remote writes.

To redraw Figs. 10 and 11 from the archived trajectory table, run the following command from the repository root after setting up Python.

```bash
.venv/bin/python paper/reproduce.py replot --input figures/data/benchmark --out runs/replot
```

It writes `runs/replot/central_column.pdf` (Fig. 10) and `runs/replot/entrywise_rmse.pdf` (Fig. 11). This step reads the existing trajectories and requires only Python.

The original spin-chain implementation is revision `aad79b5`. Its full commit ID is recorded in [run.json](figures/data/benchmark/run.json). This repository retains the W-state reference time series and original aggregate batch and column tables. See [LICENSE](LICENSE).
