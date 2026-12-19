# Write gallery/README.md and gallery/data/README.md from the files actually produced.
# Figure files follow the manuscript numbering, so each name matches its \includegraphics.
include("io.jl")
include("walls.jl")

links(pairs) = join(["[$t]($p)" for (t,p) in pairs]," · ")
files(dir,prefix) = sort(filter(f->startswith(f,prefix),readdir(joinpath(DATA,dir))))
numbered(dir,prefix) = join(["[$(f[length(prefix)+1:end-4])]($dir/$f)" for f in files(dir,prefix)]," · ")
sizes(list) = join(list,", ")
code(names...) = join(["[$n](../src/$n)" for n in names],", ")

const MCDIR = "data/montecarlo/N$PAPER_N"
const STATE = Dict("down"=>"all spins down","up"=>"all spins up","neel"=>"Néel","ghz"=>"GHZ","w"=>"W")
averages(s) = [("Averages","data/average_$s.csv"),("Bound, limit and T=100 values","data/limit_$s.csv")]

# (number, title, N, computed by, panels). A panel is (letter, caption, file, data links).
const FIGURES = [
    (1,"Block decomposition of the readout","—",code("block_figure.py"),
     [("","Schematic","fig01_block_decomposition",[("Geometry","../src/block_figure.py")])]),
    (2,"Magnetization dynamics: exact, stochastic and corrected","8",code("small.jl"),
     [(l,STATE[s],"fig02$(l)_$s",[("Series","data/$s.csv")]) for (l,s) in zip("abcde",STATES)]),
    (3,"Structural contributions to the magnetization error","8",code("small.jl"),
     [("a","Néel, intra-block","fig03a_neel_intra",[("Series","data/neel.csv")]),
      ("b","GHZ, inter-block","fig03b_ghz_inter",[("Series","data/ghz.csv")]),
      ("c","W, intra-block","fig03c_w_intra",[("Series","data/w.csv")])]),
    (4,"Distance of the time-averaged prediction to equilibrium","8",code("small.jl"),
     [(l,STATE[s],"fig04$(l)_$s",averages(s)) for (l,s) in zip("abc",("neel","ghz","w"))]),
    (5,"Central column and residuals of two trajectories","$PAPER_N",code("mc.jl","propagate.jl","statistics.jl"),
     [("","K = 2 against the pooled column","fig05_central_column",
       [("Column","$MCDIR/column.csv"),("Pairs","$MCDIR/pairs.csv"),("Selected pair","$MCDIR/selection.csv"),("Trajectories","$MCDIR/")])]),
    (6,"Entrywise RMS error of two trajectories","$PAPER_N",code("mc.jl","propagate.jl","statistics.jl"),
     [("","Empirical, plug-in and uniform bound","fig06_entrywise_rmse",[("Column","$MCDIR/column.csv"),("Pairs","$MCDIR/pairs.csv")])]),
    (7,"Relative Frobenius error of the sampled transition matrix","8",code("small.jl"),
     [("","K = 100, 1000, 10000","fig07_matrix_error",[("Errors","data/haar.csv"),("Matrices","data/README.md#haar-sampling-at-n8-figures-7-and-8")])]),
    (8,"TV error of the sampled W column","8",code("small.jl"),
     [("","K = 100, 1000, 10000","fig08_column_error",[("Errors","data/haar.csv")])]),
    (9,"Time-averaged distance between exact and stochastic readouts","8",code("small.jl"),
     [(l,STATE[s],"fig09$(l)_$s",averages(s)) for (l,s) in zip("abc",("neel","ghz","w"))]),
]

function gallery(io)
    println(io,"""# Figures computed in Julia

Julia (with CUDA on the GPUs) computes all the data and Matplotlib ([plot.py](../src/plot.py)) only draws it. Each file is named after its figure in the manuscript, exactly as in its `\\includegraphics`. With \$J=1\$, \$t\$ is the time and \$T\$ the length of the averaging window.

$(links([("Raw data","data/"),("Code","../src/"),("Instructions","../README.md"),("SHA-256 seal","SHA256SUMS"),("Environment","environment.txt")]))

Check every file byte by byte with `sha256sum -c SHA256SUMS` inside this folder.

## Audit map

| Manuscript | File | N | Computed by | Data |
|---|---|---:|---|---|""")
    for (num,title,n,calc,panels) in FIGURES, (letter,caption,name,data) in panels
        println(io,"| Fig. $num$letter | [$name.pdf]($name.pdf) | $n | $calc | ",links(data)," |")
    end
    println(io,"| Table III | [size_table.tex](size_table.tex) | $(sizes(EXACT_SIZES)) | $(code("exact.jl","controls.jl","tex.jl")) | ",
            links([("Distances","data/size_dependence.csv"),("Sector distributions","data/README.md#exact-diagonalization")])," |")
    println(io,"| Table IV | [Table_IV_Reflection.tex](Table_IV_Reflection.tex) | $(sizes(EXACT_SIZES)) | $(code("exact.jl","controls.jl","tex.jl")) | ",
            links([("Reflection","data/reflection_parity.csv")])," |")
    println(io,"| N=$PAPER_N macros | [paper_results.tex](paper_results.tex) | $PAPER_N | $(code("statistics.jl","tex.jl")) | ",
            links([("Pairs","$MCDIR/pairs.csv"),("Half steps","$MCDIR/half_steps.csv")])," |")
    println(io,"| Every number quoted in the text | [paper_numbers.tex](paper_numbers.tex) | $(sizes(EXACT_SIZES)); $PAPER_N | $(code("numbers.jl")) | ",
            links([("Data","data/")])," |")
    println(io,"| Text, Sec. *Static mismatch under temporal averaging*: distances at T=100 and step doubling | — | 8 | $(code("small.jl")) | ",
            links([(STATE[s],"data/limit_$s.csv") for s in ("neel","ghz","w")])," |")
    println(io,"| Text and App. *Domain-wall refinement for the Néel state*: representatives with q walls | — | $(sizes(WALL_SIZES)) | $(code("walls.jl")) | ",
            links([("Distances","data/domain_walls.csv")])," |")
    println(io,"\nEvery figure is drawn by [plot.py](../src/plot.py) from the CSV files listed, and [verify.jl](../src/verify.jl) checks them before publication.\n\n## Manuscript figures\n")
    for (num,title,n,calc,panels) in FIGURES
        println(io,"### Figure $num · $title\n\nN = $n · computed by $calc\n")
        if length(panels)==1
            (_,_,name,data) = only(panels)
            println(io,"[![Figure $num]($name.png)]($name.png)\n\n",links([("PDF","$name.pdf");data]),"\n")
        else
            println(io,"| Panel | Figure | Files |\n|---|---|---|")
            for (letter,caption,name,data) in panels
                println(io,"| ($letter) $caption | [![Figure $num$letter]($name.png)]($name.png) | ",links([("PDF","$name.pdf");data])," |")
            end
            println(io)
        end
    end
    println(io,"## Additional figures (not in the manuscript)\n\n### Chain length · exact N=$(sizes(EXACT_SIZES))\n")
    println(io,"[![Stationary distance versus N](stationary_TV_scaling.png)](stationary_TV_scaling.pdf)\n")
    println(io,links([("PDF","stationary_TV_scaling.pdf"),("Distances","data/size_dependence.csv"),("Power laws","data/power_laws.csv")]),"\n")
    println(io,"### Reflection symmetry of the W state\n\n| Linear scale | Logarithmic scale |\n|---|---|")
    println(io,"| [![Linear](W_reflection_symmetry_comparison.png)](W_reflection_symmetry_comparison.pdf) | [![Logarithmic](W_reflection_symmetry_loglog.png)](W_reflection_symmetry_loglog.pdf) |\n")
    println(io,links([("Reflection data","data/reflection_parity.csv"),("Table IV","Table_IV_Reflection.tex")]),"\n")
    for (title,name,csv) in (("Reflection reduction and matching mixture","reflection","exact_metrics"),
                             ("GHZ distance and its bounds","ghz_bounds","exact_metrics"),
                             ("Effective dimension","effective_dimension","exact_metrics"),
                             ("Energy distance versus readout distance","energy_vs_readout","exact_metrics"),
                             ("Integrable control without longitudinal field","transverse_control","field_controls"))
        println(io,"### $title\n\n[![$title](extension/$name.png)](extension/$name.png)\n\n",
                links([("PDF","extension/$name.pdf"),("CSV","data/$csv.csv")]),"\n")
    end
    println(io,"### Longitudinal field sweep\n\n| N | Figure |\n|---:|---|")
    for n in CONTROL_SIZES
        println(io,"| $n | [![N=$n](extension/field_N$n.png)](extension/field_N$n.pdf) |")
    end
    println(io,"\n[CSV](data/field_controls.csv)\n")
    println(io,"### GPU Monte Carlo · N=$(sizes(MC_SIZES)) · $MC_SAMPLES trajectories per size\n")
    println(io,"[![Pair standard deviation and bound versus N](extension/mc_scaling.png)](extension/mc_scaling.png)\n")
    println(io,links([("PDF","extension/mc_scaling.pdf"),("Summary","data/montecarlo/summary.csv")]),"\n")
    println(io,"| N | Central column | Sector RMSE | Data |\n|---:|---|---|---|")
    for n in MC_SIZES
        c,r = "extension/central_column_N$n","extension/entrywise_rmse_N$n"
        println(io,"| $n | [![Column N=$n]($c.png)]($c.pdf) | [![RMSE N=$n]($r.png)]($r.pdf) | [CSV](data/montecarlo/N$n/) |")
    end
end

function data_readme(io)
    println(io,"""# Raw data behind the figures

Every CSV has a header and unrounded values. To rebuild a series split over several files, concatenate them in numerical order and keep a single header. Probabilities are given in the basis of magnetization sectors, where ℓ counts the up spins. Figure numbers are those of the manuscript.

## Magnetization series at N=8 (Figures 2 and 3)

Each row holds the time, the exact magnetization, the stochastic prediction, the corrected prediction and the intra- and inter-sector contributions, at 1001 points between 0 and 100.

$(links([("All down","down.csv"),("All up","up.csv"),("Néel","neel.csv"),("GHZ","ghz.csv"),("W","w.csv")]))

## Time averages at N=8 (Figures 4 and 9)

Each readout row holds t, the exact probabilities p0 to p8 and the stochastic predictions s0 to s8, at 10001 points with step 0.01. Figure 9 averages the instantaneous distances and Figure 4 compares the averaged prediction with the [equilibrium distribution](equilibrium.csv).

Each `limit` file holds the initial-state bound of Figure 9 and the infinite-time plateau of Figure 4. At T=100 it also gives the averaged distance (`mean_TV_T`), the distance of the averaged prediction to equilibrium (`TV_mean_T`) and the distance between the averaged exact and predicted distributions (`TV_of_means_T`). The last one integrates the energy-basis phases over [0,T] exactly. The two `step_change` columns give the largest change of each diagnostic when the step is doubled from 0.01 to 0.02.
""")
    for (state,label) in (("neel","Néel"),("ghz","GHZ"),("w","W"))
        println(io,"**$label** · ",links([("Averages","average_$state.csv"),("Bound, limit and T=100 values","limit_$state.csv")]),
                "\n\n",numbered(".","readout_$(state)_"),"\n")
    end
    println(io,"""## Haar sampling at N=8 (Figures 7 and 8)

Each file holds one column m of the transition matrix, with the time and the output probabilities p0 to p8. Column m=1 is the stochastic distribution for W. [Frobenius and TV errors](haar.csv).

| Input | Exact | K=100 | K=1000 | K=10000 |
|---|---|---|---|---|""")
    for m in 0:8
        println(io,"| m=$m | ",join(["[CSV](S_$(k)_m$m.csv)" for k in ("exact",KS...)]," | ")," |")
    end
    println(io,"""
## Exact diagonalization

Sizes N=$(sizes(EXACT_SIZES)), each diagonalized in the two reflection-parity sectors. The stationary distributions give, for every preparation, the probability of each sector ℓ; Tables III and IV are computed from them.

| Calculation | Files |
|---|---|
| Stationary sector distributions | $(join(["[N=$n](stationary_N$n.csv)" for n in EXACT_SIZES]," · ")) |
| Every metric per size | [exact_metrics.csv](exact_metrics.csv) |
| Size comparison (Table III) | [TV distances](size_dependence.csv) · [Reference curves](power_laws.csv) |
| Positive-parity representative (Table IV) | [Reduction](reflection_parity.csv) · [Alternative matchings](matching_control.csv) |
| GHZ bounds and W variances | [Moments and bounds](revision_checks.csv) |
| Field sweep and integrable control, N=$(sizes(CONTROL_SIZES)) | [field_controls.csv](field_controls.csv) |
| Néel representatives with zero magnetization and q domain walls, N=$(sizes(WALL_SIZES)) | [domain_walls.csv](domain_walls.csv) |
| Equilibration estimate at T=100 | [400 windows](gap_windows.csv) · [Minimum](equilibration_N8.csv) · [Effective dimensions](effective_dimensions.csv) |
| Haar control at t=1 | [256 replicas](haar_replicas.csv) · [RMS and standard error](haar_scaling.csv) |

## GPU Monte Carlo (Figures 5 and 6 use N=$PAPER_N)

Sizes N=$(sizes(MC_SIZES)), each with $MC_SAMPLES initial states of the central sector propagated to t=1 with double-precision Chebyshev. Each trajectory row holds the identifier, the seed, the degree and truncation bound, the normalization error, the two-half-step diagnostics (NaN when not repeated) and the probabilities p0 to pN. [Summary of every size](montecarlo/summary.csv).
""")
    for n in MC_SIZES
        dir = "montecarlo/N$n"
        println(io,"### N=$n\n\n",links([("Column, residuals and RMSE","$dir/column.csv"),("Pairs","$dir/pairs.csv"),
                ("Selected pair","$dir/selection.csv"),("Blocks","$dir/blocks.csv"),
                ("Two half steps","$dir/half_steps.csv")]),"\n\nTrajectories: ",numbered(dir,"trajectories_"),"\n")
    end
end

atomic_write(io->gallery(io),joinpath(OUT,"README.md"))
atomic_write(io->data_readme(io),joinpath(DATA,"README.md"))
