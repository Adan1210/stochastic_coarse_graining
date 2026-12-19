# Raw data behind the figures

Every CSV has a header and unrounded values. To rebuild a series split over several files, concatenate them in numerical order and keep a single header. Probabilities are given in the basis of magnetization sectors, where ℓ counts the up spins. Figure numbers are those of the manuscript.

## Magnetization series at N=8 (Figures 2 and 3)

Each row holds the time, the exact magnetization, the stochastic prediction, the corrected prediction and the intra- and inter-sector contributions, at 1001 points between 0 and 100.

[All down](down.csv) · [All up](up.csv) · [Néel](neel.csv) · [GHZ](ghz.csv) · [W](w.csv)

## Time averages at N=8 (Figures 4 and 9)

Each readout row holds t, the exact probabilities p0 to p8 and the stochastic predictions s0 to s8, at 10001 points with step 0.01. Figure 9 averages the instantaneous distances and Figure 4 compares the averaged prediction with the [equilibrium distribution](equilibrium.csv).

Each `limit` file holds the initial-state bound of Figure 9 and the infinite-time plateau of Figure 4. At T=100 it also gives the averaged distance (`mean_TV_T`), the distance of the averaged prediction to equilibrium (`TV_mean_T`) and the distance between the averaged exact and predicted distributions (`TV_of_means_T`). The last one integrates the energy-basis phases over [0,T] exactly. The two `step_change` columns give the largest change of each diagnostic when the step is doubled from 0.01 to 0.02.

**Néel** · [Averages](average_neel.csv) · [Bound, limit and T=100 values](limit_neel.csv)

[01](./readout_neel_01.csv) · [02](./readout_neel_02.csv) · [03](./readout_neel_03.csv) · [04](./readout_neel_04.csv) · [05](./readout_neel_05.csv) · [06](./readout_neel_06.csv) · [07](./readout_neel_07.csv) · [08](./readout_neel_08.csv) · [09](./readout_neel_09.csv) · [10](./readout_neel_10.csv)

**GHZ** · [Averages](average_ghz.csv) · [Bound, limit and T=100 values](limit_ghz.csv)

[01](./readout_ghz_01.csv) · [02](./readout_ghz_02.csv) · [03](./readout_ghz_03.csv) · [04](./readout_ghz_04.csv) · [05](./readout_ghz_05.csv) · [06](./readout_ghz_06.csv) · [07](./readout_ghz_07.csv) · [08](./readout_ghz_08.csv) · [09](./readout_ghz_09.csv) · [10](./readout_ghz_10.csv)

**W** · [Averages](average_w.csv) · [Bound, limit and T=100 values](limit_w.csv)

[01](./readout_w_01.csv) · [02](./readout_w_02.csv) · [03](./readout_w_03.csv) · [04](./readout_w_04.csv) · [05](./readout_w_05.csv) · [06](./readout_w_06.csv) · [07](./readout_w_07.csv) · [08](./readout_w_08.csv) · [09](./readout_w_09.csv) · [10](./readout_w_10.csv)

## Haar sampling at N=8 (Figures 7 and 8)

Each file holds one column m of the transition matrix, with the time and the output probabilities p0 to p8. Column m=1 is the stochastic distribution for W. [Frobenius and TV errors](haar.csv).

| Input | Exact | K=100 | K=1000 | K=10000 |
|---|---|---|---|---|
| m=0 | [CSV](S_exact_m0.csv) | [CSV](S_100_m0.csv) | [CSV](S_1000_m0.csv) | [CSV](S_10000_m0.csv) |
| m=1 | [CSV](S_exact_m1.csv) | [CSV](S_100_m1.csv) | [CSV](S_1000_m1.csv) | [CSV](S_10000_m1.csv) |
| m=2 | [CSV](S_exact_m2.csv) | [CSV](S_100_m2.csv) | [CSV](S_1000_m2.csv) | [CSV](S_10000_m2.csv) |
| m=3 | [CSV](S_exact_m3.csv) | [CSV](S_100_m3.csv) | [CSV](S_1000_m3.csv) | [CSV](S_10000_m3.csv) |
| m=4 | [CSV](S_exact_m4.csv) | [CSV](S_100_m4.csv) | [CSV](S_1000_m4.csv) | [CSV](S_10000_m4.csv) |
| m=5 | [CSV](S_exact_m5.csv) | [CSV](S_100_m5.csv) | [CSV](S_1000_m5.csv) | [CSV](S_10000_m5.csv) |
| m=6 | [CSV](S_exact_m6.csv) | [CSV](S_100_m6.csv) | [CSV](S_1000_m6.csv) | [CSV](S_10000_m6.csv) |
| m=7 | [CSV](S_exact_m7.csv) | [CSV](S_100_m7.csv) | [CSV](S_1000_m7.csv) | [CSV](S_10000_m7.csv) |
| m=8 | [CSV](S_exact_m8.csv) | [CSV](S_100_m8.csv) | [CSV](S_1000_m8.csv) | [CSV](S_10000_m8.csv) |
## Exact diagonalization

Sizes N=6, 8, 10, 12, 14, 16, each diagonalized in the two reflection-parity sectors. The stationary distributions give, for every preparation, the probability of each sector ℓ; Tables III and IV are computed from them.

| Calculation | Files |
|---|---|
| Stationary sector distributions | [N=6](stationary_N6.csv) · [N=8](stationary_N8.csv) · [N=10](stationary_N10.csv) · [N=12](stationary_N12.csv) · [N=14](stationary_N14.csv) · [N=16](stationary_N16.csv) |
| Every metric per size | [exact_metrics.csv](exact_metrics.csv) |
| Size comparison (Table III) | [TV distances](size_dependence.csv) · [Reference curves](power_laws.csv) |
| Positive-parity representative (Table IV) | [Reduction](reflection_parity.csv) · [Alternative matchings](matching_control.csv) |
| GHZ bounds and W variances | [Moments and bounds](revision_checks.csv) |
| Field sweep and integrable control, N=6, 8, 10, 12, 14 | [field_controls.csv](field_controls.csv) |
| Néel representatives with zero magnetization and q domain walls, N=6, 8, 10, 12, 14 | [domain_walls.csv](domain_walls.csv) |
| Equilibration estimate at T=100 | [400 windows](gap_windows.csv) · [Minimum](equilibration_N8.csv) · [Effective dimensions](effective_dimensions.csv) |
| Haar control at t=1 | [256 replicas](haar_replicas.csv) · [RMS and standard error](haar_scaling.csv) |

## GPU Monte Carlo (Figures 5 and 6 use N=20)

Sizes N=16, 18, 20, 22, each with 8192 initial states of the central sector propagated to t=1 with double-precision Chebyshev. Each trajectory row holds the identifier, the seed, the degree and truncation bound, the normalization error, the two-half-step diagnostics (NaN when not repeated) and the probabilities p0 to pN. [Summary of every size](montecarlo/summary.csv).

### N=16

[Column, residuals and RMSE](montecarlo/N16/column.csv) · [Pairs](montecarlo/N16/pairs.csv) · [Selected pair](montecarlo/N16/selection.csv) · [Blocks](montecarlo/N16/blocks.csv) · [Two half steps](montecarlo/N16/half_steps.csv)

Trajectories: [01](montecarlo/N16/trajectories_01.csv) · [02](montecarlo/N16/trajectories_02.csv) · [03](montecarlo/N16/trajectories_03.csv) · [04](montecarlo/N16/trajectories_04.csv) · [05](montecarlo/N16/trajectories_05.csv) · [06](montecarlo/N16/trajectories_06.csv) · [07](montecarlo/N16/trajectories_07.csv) · [08](montecarlo/N16/trajectories_08.csv) · [09](montecarlo/N16/trajectories_09.csv) · [10](montecarlo/N16/trajectories_10.csv) · [11](montecarlo/N16/trajectories_11.csv) · [12](montecarlo/N16/trajectories_12.csv) · [13](montecarlo/N16/trajectories_13.csv) · [14](montecarlo/N16/trajectories_14.csv) · [15](montecarlo/N16/trajectories_15.csv) · [16](montecarlo/N16/trajectories_16.csv)

### N=18

[Column, residuals and RMSE](montecarlo/N18/column.csv) · [Pairs](montecarlo/N18/pairs.csv) · [Selected pair](montecarlo/N18/selection.csv) · [Blocks](montecarlo/N18/blocks.csv) · [Two half steps](montecarlo/N18/half_steps.csv)

Trajectories: [01](montecarlo/N18/trajectories_01.csv) · [02](montecarlo/N18/trajectories_02.csv) · [03](montecarlo/N18/trajectories_03.csv) · [04](montecarlo/N18/trajectories_04.csv) · [05](montecarlo/N18/trajectories_05.csv) · [06](montecarlo/N18/trajectories_06.csv) · [07](montecarlo/N18/trajectories_07.csv) · [08](montecarlo/N18/trajectories_08.csv) · [09](montecarlo/N18/trajectories_09.csv) · [10](montecarlo/N18/trajectories_10.csv) · [11](montecarlo/N18/trajectories_11.csv) · [12](montecarlo/N18/trajectories_12.csv) · [13](montecarlo/N18/trajectories_13.csv) · [14](montecarlo/N18/trajectories_14.csv) · [15](montecarlo/N18/trajectories_15.csv) · [16](montecarlo/N18/trajectories_16.csv)

### N=20

[Column, residuals and RMSE](montecarlo/N20/column.csv) · [Pairs](montecarlo/N20/pairs.csv) · [Selected pair](montecarlo/N20/selection.csv) · [Blocks](montecarlo/N20/blocks.csv) · [Two half steps](montecarlo/N20/half_steps.csv)

Trajectories: [01](montecarlo/N20/trajectories_01.csv) · [02](montecarlo/N20/trajectories_02.csv) · [03](montecarlo/N20/trajectories_03.csv) · [04](montecarlo/N20/trajectories_04.csv) · [05](montecarlo/N20/trajectories_05.csv) · [06](montecarlo/N20/trajectories_06.csv) · [07](montecarlo/N20/trajectories_07.csv) · [08](montecarlo/N20/trajectories_08.csv) · [09](montecarlo/N20/trajectories_09.csv) · [10](montecarlo/N20/trajectories_10.csv) · [11](montecarlo/N20/trajectories_11.csv) · [12](montecarlo/N20/trajectories_12.csv) · [13](montecarlo/N20/trajectories_13.csv) · [14](montecarlo/N20/trajectories_14.csv) · [15](montecarlo/N20/trajectories_15.csv) · [16](montecarlo/N20/trajectories_16.csv)

### N=22

[Column, residuals and RMSE](montecarlo/N22/column.csv) · [Pairs](montecarlo/N22/pairs.csv) · [Selected pair](montecarlo/N22/selection.csv) · [Blocks](montecarlo/N22/blocks.csv) · [Two half steps](montecarlo/N22/half_steps.csv)

Trajectories: [01](montecarlo/N22/trajectories_01.csv) · [02](montecarlo/N22/trajectories_02.csv) · [03](montecarlo/N22/trajectories_03.csv) · [04](montecarlo/N22/trajectories_04.csv) · [05](montecarlo/N22/trajectories_05.csv) · [06](montecarlo/N22/trajectories_06.csv) · [07](montecarlo/N22/trajectories_07.csv) · [08](montecarlo/N22/trajectories_08.csv) · [09](montecarlo/N22/trajectories_09.csv) · [10](montecarlo/N22/trajectories_10.csv) · [11](montecarlo/N22/trajectories_11.csv) · [12](montecarlo/N22/trajectories_12.csv) · [13](montecarlo/N22/trajectories_13.csv) · [14](montecarlo/N22/trajectories_14.csv) · [15](montecarlo/N22/trajectories_15.csv) · [16](montecarlo/N22/trajectories_16.csv)

