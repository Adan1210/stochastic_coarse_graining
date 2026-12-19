# Figures computed in Julia

Julia (with CUDA on the GPUs) computes all the data and Matplotlib ([plot.py](../src/plot.py)) only draws it. Each file is named after its figure in the manuscript, exactly as in its `\includegraphics`. With $J=1$, $t$ is the time and $T$ the length of the averaging window.

[Raw data](data/) · [Code](../src/) · [Instructions](../README.md) · [SHA-256 seal](SHA256SUMS) · [Environment](environment.txt)

Check every file byte by byte with `sha256sum -c SHA256SUMS` inside this folder.

## Audit map

| Manuscript | File | N | Computed by | Data |
|---|---|---:|---|---|
| Fig. 1 | [fig01_block_decomposition.pdf](fig01_block_decomposition.pdf) | — | [block_figure.py](../src/block_figure.py) | [Geometry](../src/block_figure.py) |
| Fig. 2a | [fig02a_down.pdf](fig02a_down.pdf) | 8 | [small.jl](../src/small.jl) | [Series](data/down.csv) |
| Fig. 2b | [fig02b_up.pdf](fig02b_up.pdf) | 8 | [small.jl](../src/small.jl) | [Series](data/up.csv) |
| Fig. 2c | [fig02c_neel.pdf](fig02c_neel.pdf) | 8 | [small.jl](../src/small.jl) | [Series](data/neel.csv) |
| Fig. 2d | [fig02d_ghz.pdf](fig02d_ghz.pdf) | 8 | [small.jl](../src/small.jl) | [Series](data/ghz.csv) |
| Fig. 2e | [fig02e_w.pdf](fig02e_w.pdf) | 8 | [small.jl](../src/small.jl) | [Series](data/w.csv) |
| Fig. 3a | [fig03a_neel_intra.pdf](fig03a_neel_intra.pdf) | 8 | [small.jl](../src/small.jl) | [Series](data/neel.csv) |
| Fig. 3b | [fig03b_ghz_inter.pdf](fig03b_ghz_inter.pdf) | 8 | [small.jl](../src/small.jl) | [Series](data/ghz.csv) |
| Fig. 3c | [fig03c_w_intra.pdf](fig03c_w_intra.pdf) | 8 | [small.jl](../src/small.jl) | [Series](data/w.csv) |
| Fig. 4a | [fig04a_neel.pdf](fig04a_neel.pdf) | 8 | [small.jl](../src/small.jl) | [Averages](data/average_neel.csv) · [Bound, limit and T=100 values](data/limit_neel.csv) |
| Fig. 4b | [fig04b_ghz.pdf](fig04b_ghz.pdf) | 8 | [small.jl](../src/small.jl) | [Averages](data/average_ghz.csv) · [Bound, limit and T=100 values](data/limit_ghz.csv) |
| Fig. 4c | [fig04c_w.pdf](fig04c_w.pdf) | 8 | [small.jl](../src/small.jl) | [Averages](data/average_w.csv) · [Bound, limit and T=100 values](data/limit_w.csv) |
| Fig. 5 | [fig05_central_column.pdf](fig05_central_column.pdf) | 20 | [mc.jl](../src/mc.jl), [propagate.jl](../src/propagate.jl), [statistics.jl](../src/statistics.jl) | [Column](data/montecarlo/N20/column.csv) · [Pairs](data/montecarlo/N20/pairs.csv) · [Selected pair](data/montecarlo/N20/selection.csv) · [Trajectories](data/montecarlo/N20/) |
| Fig. 6 | [fig06_entrywise_rmse.pdf](fig06_entrywise_rmse.pdf) | 20 | [mc.jl](../src/mc.jl), [propagate.jl](../src/propagate.jl), [statistics.jl](../src/statistics.jl) | [Column](data/montecarlo/N20/column.csv) · [Pairs](data/montecarlo/N20/pairs.csv) |
| Fig. 7 | [fig07_matrix_error.pdf](fig07_matrix_error.pdf) | 8 | [small.jl](../src/small.jl) | [Errors](data/haar.csv) · [Matrices](data/README.md#haar-sampling-at-n8-figures-7-and-8) |
| Fig. 8 | [fig08_column_error.pdf](fig08_column_error.pdf) | 8 | [small.jl](../src/small.jl) | [Errors](data/haar.csv) |
| Fig. 9a | [fig09a_neel.pdf](fig09a_neel.pdf) | 8 | [small.jl](../src/small.jl) | [Averages](data/average_neel.csv) · [Bound, limit and T=100 values](data/limit_neel.csv) |
| Fig. 9b | [fig09b_ghz.pdf](fig09b_ghz.pdf) | 8 | [small.jl](../src/small.jl) | [Averages](data/average_ghz.csv) · [Bound, limit and T=100 values](data/limit_ghz.csv) |
| Fig. 9c | [fig09c_w.pdf](fig09c_w.pdf) | 8 | [small.jl](../src/small.jl) | [Averages](data/average_w.csv) · [Bound, limit and T=100 values](data/limit_w.csv) |
| Table III | [size_table.tex](size_table.tex) | 6, 8, 10, 12, 14, 16 | [exact.jl](../src/exact.jl), [controls.jl](../src/controls.jl), [tex.jl](../src/tex.jl) | [Distances](data/size_dependence.csv) · [Sector distributions](data/README.md#exact-diagonalization) |
| Table IV | [Table_IV_Reflection.tex](Table_IV_Reflection.tex) | 6, 8, 10, 12, 14, 16 | [exact.jl](../src/exact.jl), [controls.jl](../src/controls.jl), [tex.jl](../src/tex.jl) | [Reflection](data/reflection_parity.csv) |
| N=20 macros | [paper_results.tex](paper_results.tex) | 20 | [statistics.jl](../src/statistics.jl), [tex.jl](../src/tex.jl) | [Pairs](data/montecarlo/N20/pairs.csv) · [Half steps](data/montecarlo/N20/half_steps.csv) |
| Every number quoted in the text | [paper_numbers.tex](paper_numbers.tex) | 6, 8, 10, 12, 14, 16; 20 | [numbers.jl](../src/numbers.jl) | [Data](data/) |
| Text, Sec. *Static mismatch under temporal averaging*: distances at T=100 and step doubling | — | 8 | [small.jl](../src/small.jl) | [Néel](data/limit_neel.csv) · [GHZ](data/limit_ghz.csv) · [W](data/limit_w.csv) |
| Text and App. *Domain-wall refinement for the Néel state*: representatives with q walls | — | 6, 8, 10, 12, 14 | [walls.jl](../src/walls.jl) | [Distances](data/domain_walls.csv) |

Every figure is drawn by [plot.py](../src/plot.py) from the CSV files listed, and [verify.jl](../src/verify.jl) checks them before publication.

## Manuscript figures

### Figure 1 · Block decomposition of the readout

N = — · computed by [block_figure.py](../src/block_figure.py)

[![Figure 1](fig01_block_decomposition.png)](fig01_block_decomposition.png)

[PDF](fig01_block_decomposition.pdf) · [Geometry](../src/block_figure.py)

### Figure 2 · Magnetization dynamics: exact, stochastic and corrected

N = 8 · computed by [small.jl](../src/small.jl)

| Panel | Figure | Files |
|---|---|---|
| (a) all spins down | [![Figure 2a](fig02a_down.png)](fig02a_down.png) | [PDF](fig02a_down.pdf) · [Series](data/down.csv) |
| (b) all spins up | [![Figure 2b](fig02b_up.png)](fig02b_up.png) | [PDF](fig02b_up.pdf) · [Series](data/up.csv) |
| (c) Néel | [![Figure 2c](fig02c_neel.png)](fig02c_neel.png) | [PDF](fig02c_neel.pdf) · [Series](data/neel.csv) |
| (d) GHZ | [![Figure 2d](fig02d_ghz.png)](fig02d_ghz.png) | [PDF](fig02d_ghz.pdf) · [Series](data/ghz.csv) |
| (e) W | [![Figure 2e](fig02e_w.png)](fig02e_w.png) | [PDF](fig02e_w.pdf) · [Series](data/w.csv) |

### Figure 3 · Structural contributions to the magnetization error

N = 8 · computed by [small.jl](../src/small.jl)

| Panel | Figure | Files |
|---|---|---|
| (a) Néel, intra-block | [![Figure 3a](fig03a_neel_intra.png)](fig03a_neel_intra.png) | [PDF](fig03a_neel_intra.pdf) · [Series](data/neel.csv) |
| (b) GHZ, inter-block | [![Figure 3b](fig03b_ghz_inter.png)](fig03b_ghz_inter.png) | [PDF](fig03b_ghz_inter.pdf) · [Series](data/ghz.csv) |
| (c) W, intra-block | [![Figure 3c](fig03c_w_intra.png)](fig03c_w_intra.png) | [PDF](fig03c_w_intra.pdf) · [Series](data/w.csv) |

### Figure 4 · Distance of the time-averaged prediction to equilibrium

N = 8 · computed by [small.jl](../src/small.jl)

| Panel | Figure | Files |
|---|---|---|
| (a) Néel | [![Figure 4a](fig04a_neel.png)](fig04a_neel.png) | [PDF](fig04a_neel.pdf) · [Averages](data/average_neel.csv) · [Bound, limit and T=100 values](data/limit_neel.csv) |
| (b) GHZ | [![Figure 4b](fig04b_ghz.png)](fig04b_ghz.png) | [PDF](fig04b_ghz.pdf) · [Averages](data/average_ghz.csv) · [Bound, limit and T=100 values](data/limit_ghz.csv) |
| (c) W | [![Figure 4c](fig04c_w.png)](fig04c_w.png) | [PDF](fig04c_w.pdf) · [Averages](data/average_w.csv) · [Bound, limit and T=100 values](data/limit_w.csv) |

### Figure 5 · Central column and residuals of two trajectories

N = 20 · computed by [mc.jl](../src/mc.jl), [propagate.jl](../src/propagate.jl), [statistics.jl](../src/statistics.jl)

[![Figure 5](fig05_central_column.png)](fig05_central_column.png)

[PDF](fig05_central_column.pdf) · [Column](data/montecarlo/N20/column.csv) · [Pairs](data/montecarlo/N20/pairs.csv) · [Selected pair](data/montecarlo/N20/selection.csv) · [Trajectories](data/montecarlo/N20/)

### Figure 6 · Entrywise RMS error of two trajectories

N = 20 · computed by [mc.jl](../src/mc.jl), [propagate.jl](../src/propagate.jl), [statistics.jl](../src/statistics.jl)

[![Figure 6](fig06_entrywise_rmse.png)](fig06_entrywise_rmse.png)

[PDF](fig06_entrywise_rmse.pdf) · [Column](data/montecarlo/N20/column.csv) · [Pairs](data/montecarlo/N20/pairs.csv)

### Figure 7 · Relative Frobenius error of the sampled transition matrix

N = 8 · computed by [small.jl](../src/small.jl)

[![Figure 7](fig07_matrix_error.png)](fig07_matrix_error.png)

[PDF](fig07_matrix_error.pdf) · [Errors](data/haar.csv) · [Matrices](data/README.md#haar-sampling-at-n8-figures-7-and-8)

### Figure 8 · TV error of the sampled W column

N = 8 · computed by [small.jl](../src/small.jl)

[![Figure 8](fig08_column_error.png)](fig08_column_error.png)

[PDF](fig08_column_error.pdf) · [Errors](data/haar.csv)

### Figure 9 · Time-averaged distance between exact and stochastic readouts

N = 8 · computed by [small.jl](../src/small.jl)

| Panel | Figure | Files |
|---|---|---|
| (a) Néel | [![Figure 9a](fig09a_neel.png)](fig09a_neel.png) | [PDF](fig09a_neel.pdf) · [Averages](data/average_neel.csv) · [Bound, limit and T=100 values](data/limit_neel.csv) |
| (b) GHZ | [![Figure 9b](fig09b_ghz.png)](fig09b_ghz.png) | [PDF](fig09b_ghz.pdf) · [Averages](data/average_ghz.csv) · [Bound, limit and T=100 values](data/limit_ghz.csv) |
| (c) W | [![Figure 9c](fig09c_w.png)](fig09c_w.png) | [PDF](fig09c_w.pdf) · [Averages](data/average_w.csv) · [Bound, limit and T=100 values](data/limit_w.csv) |

## Additional figures (not in the manuscript)

### Chain length · exact N=6, 8, 10, 12, 14, 16

[![Stationary distance versus N](stationary_TV_scaling.png)](stationary_TV_scaling.pdf)

[PDF](stationary_TV_scaling.pdf) · [Distances](data/size_dependence.csv) · [Power laws](data/power_laws.csv)

### Reflection symmetry of the W state

| Linear scale | Logarithmic scale |
|---|---|
| [![Linear](W_reflection_symmetry_comparison.png)](W_reflection_symmetry_comparison.pdf) | [![Logarithmic](W_reflection_symmetry_loglog.png)](W_reflection_symmetry_loglog.pdf) |

[Reflection data](data/reflection_parity.csv) · [Table IV](Table_IV_Reflection.tex)

### Reflection reduction and matching mixture

[![Reflection reduction and matching mixture](extension/reflection.png)](extension/reflection.png)

[PDF](extension/reflection.pdf) · [CSV](data/exact_metrics.csv)

### GHZ distance and its bounds

[![GHZ distance and its bounds](extension/ghz_bounds.png)](extension/ghz_bounds.png)

[PDF](extension/ghz_bounds.pdf) · [CSV](data/exact_metrics.csv)

### Effective dimension

[![Effective dimension](extension/effective_dimension.png)](extension/effective_dimension.png)

[PDF](extension/effective_dimension.pdf) · [CSV](data/exact_metrics.csv)

### Energy distance versus readout distance

[![Energy distance versus readout distance](extension/energy_vs_readout.png)](extension/energy_vs_readout.png)

[PDF](extension/energy_vs_readout.pdf) · [CSV](data/exact_metrics.csv)

### Integrable control without longitudinal field

[![Integrable control without longitudinal field](extension/transverse_control.png)](extension/transverse_control.png)

[PDF](extension/transverse_control.pdf) · [CSV](data/field_controls.csv)

### Longitudinal field sweep

| N | Figure |
|---:|---|
| 6 | [![N=6](extension/field_N6.png)](extension/field_N6.pdf) |
| 8 | [![N=8](extension/field_N8.png)](extension/field_N8.pdf) |
| 10 | [![N=10](extension/field_N10.png)](extension/field_N10.pdf) |
| 12 | [![N=12](extension/field_N12.png)](extension/field_N12.pdf) |
| 14 | [![N=14](extension/field_N14.png)](extension/field_N14.pdf) |

[CSV](data/field_controls.csv)

### GPU Monte Carlo · N=16, 18, 20, 22 · 8192 trajectories per size

[![Pair standard deviation and bound versus N](extension/mc_scaling.png)](extension/mc_scaling.png)

[PDF](extension/mc_scaling.pdf) · [Summary](data/montecarlo/summary.csv)

| N | Central column | Sector RMSE | Data |
|---:|---|---|---|
| 16 | [![Column N=16](extension/central_column_N16.png)](extension/central_column_N16.pdf) | [![RMSE N=16](extension/entrywise_rmse_N16.png)](extension/entrywise_rmse_N16.pdf) | [CSV](data/montecarlo/N16/) |
| 18 | [![Column N=18](extension/central_column_N18.png)](extension/central_column_N18.pdf) | [![RMSE N=18](extension/entrywise_rmse_N18.png)](extension/entrywise_rmse_N18.pdf) | [CSV](data/montecarlo/N18/) |
| 20 | [![Column N=20](extension/central_column_N20.png)](extension/central_column_N20.pdf) | [![RMSE N=20](extension/entrywise_rmse_N20.png)](extension/entrywise_rmse_N20.pdf) | [CSV](data/montecarlo/N20/) |
| 22 | [![Column N=22](extension/central_column_N22.png)](extension/central_column_N22.pdf) | [![RMSE N=22](extension/entrywise_rmse_N22.png)](extension/entrywise_rmse_N22.pdf) | [CSV](data/montecarlo/N22/) |
