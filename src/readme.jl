# Write gallery/README.md and gallery/data/README.md from the files actually produced.
include("io.jl")

links(pairs) = join(["[$t]($p)" for (t,p) in pairs]," · ")
files(dir,prefix) = sort(filter(f->startswith(f,prefix),readdir(joinpath(DATA,dir))))
numbered(dir,prefix) = join(["[$(f[length(prefix)+1:end-4])]($dir/$f)" for f in files(dir,prefix)]," · ")
sizes(list) = join(list,", ")

function figure(io,title,name,extra)
    println(io,"### $title\n\n[![$title]($name.png)]($name.png)\n\n",links([("PDF","$name.pdf");extra]),"\n")
end

const MCDIR = "data/montecarlo/N$PAPER_N"
const PANELS = [
    ("01 · Block decomposition","fig01_block_decomposition",[("Schematic geometry","../src/block_figure.py")]),
    ("02 · All spins down","fig02_down",[("CSV","data/down.csv")]),
    ("03 · All spins up","fig03_up",[("CSV","data/up.csv")]),
    ("04 · Néel","fig04_neel",[("CSV","data/neel.csv")]),
    ("05 · GHZ","fig05_ghz",[("CSV","data/ghz.csv")]),
    ("06 · W","fig06_w",[("CSV","data/w.csv")]),
    ("07 · Intra-sector error · Néel","fig07_neel_intra",[("CSV","data/neel.csv")]),
    ("08 · Inter-sector error · GHZ","fig08_ghz_inter",[("CSV","data/ghz.csv")]),
    ("09 · Intra-sector error · W","fig09_w_intra",[("CSV","data/w.csv")]),
    ("10 · Central column and residuals · N=$PAPER_N","fig10_central_column",
     [("CSV","$MCDIR/column.csv"),("Pairs","$MCDIR/pairs.csv"),("Selected pair","$MCDIR/selection.csv")]),
    ("11 · Sector RMSE · N=$PAPER_N","fig11_entrywise_rmse",[("CSV","$MCDIR/column.csv"),("Pairs","$MCDIR/pairs.csv")]),
    ("12 · Relative matrix error","fig12_matrix_error",[("CSV","data/haar.csv")]),
    ("13 · TV distance of the W column","fig13_column_error",[("CSV","data/haar.csv")]),
]
const LABELS = (("neel","Néel"),("ghz","GHZ"),("w","W"))

function gallery(io)
    println(io,"""# Figures computed in Julia

Julia (with CUDA on the GPUs) computes all the data and Matplotlib only draws it. With \$J=1\$, \$t\$ is the time and \$T\$ the length of the averaging window. Open any PNG to enlarge it.

$(links([("Raw data","data/"),("Code","../src/"),("Instructions","../README.md"),("SHA-256 seal","SHA256SUMS"),("Environment","environment.txt")]))

Check every file byte by byte with `sha256sum -c SHA256SUMS` inside this folder.

## Manuscript figures
""")
    for (title,name,extra) in PANELS
        figure(io,title,name,extra)
    end
    for (num,kind) in ((14,"Time-averaged TV"),(15,"Distance to equilibrium")), (letter,(state,label)) in zip("abc",LABELS)
        figure(io,"$num$letter · $kind · $label","fig$num$(letter)_$state",
               [("CSV","data/average_$state.csv"),("Reference","data/limit_$state.csv")])
    end
    println(io,"## Chain length · exact N=$(sizes(EXACT_SIZES))\n")
    figure(io,"Stationary distance versus N","stationary_TV_scaling",
           [("Distances","data/size_dependence.csv"),("Power laws","data/power_laws.csv"),("Table III","size_table.tex")])
    println(io,"### Reflection symmetry of the W state\n\n| Linear scale | Logarithmic scale |\n|---|---|")
    println(io,"| [![Linear](W_reflection_symmetry_comparison.png)](W_reflection_symmetry_comparison.pdf) | [![Logarithmic](W_reflection_symmetry_loglog.png)](W_reflection_symmetry_loglog.pdf) |\n")
    println(io,links([("Reflection data","data/reflection_parity.csv"),("Table IV","Table_IV_Reflection.tex")]),"\n")
    for (title,name,csv) in (("Reflection reduction and matching mixture","reflection","exact_metrics"),
                             ("GHZ distance and its bounds","ghz_bounds","exact_metrics"),
                             ("Effective dimension","effective_dimension","exact_metrics"),
                             ("Energy distance versus readout distance","energy_vs_readout","exact_metrics"),
                             ("Integrable control without longitudinal field","transverse_control","field_controls"))
        figure(io,title,"extension/$name",[("CSV","data/$csv.csv")])
    end
    println(io,"### Longitudinal field sweep\n\n| N | Figure |\n|---:|---|")
    for n in CONTROL_SIZES
        println(io,"| $n | [![N=$n](extension/field_N$n.png)](extension/field_N$n.pdf) |")
    end
    println(io,"\n[CSV](data/field_controls.csv)\n")
    println(io,"## GPU Monte Carlo · N=$(sizes(MC_SIZES)) · $MC_SAMPLES trajectories per size\n")
    figure(io,"Pair standard deviation and bound versus N","extension/mc_scaling",[("Summary","data/montecarlo/summary.csv")])
    println(io,"| N | Central column | Sector RMSE | Data |\n|---:|---|---|---|")
    for n in MC_SIZES
        c,r = "extension/central_column_N$n","extension/entrywise_rmse_N$n"
        println(io,"| $n | [![Column N=$n]($c.png)]($c.pdf) | [![RMSE N=$n]($r.png)]($r.pdf) | [CSV](data/montecarlo/N$n/) |")
    end
end

function data_readme(io)
    println(io,"""# Raw data behind the figures

Every CSV has a header and unrounded values. To rebuild a series split over several files, concatenate them in numerical order and keep a single header. Probabilities are given in the basis of magnetization sectors, where ℓ counts the up spins.

## Figures 2–9 · N=8

Each row holds the time, the exact magnetization, the stochastic prediction, the corrected prediction and the intra- and inter-sector contributions, at 1001 points between 0 and 100.

$(links([("All down","down.csv"),("All up","up.csv"),("Néel","neel.csv"),("GHZ","ghz.csv"),("W","w.csv")]))

## Figures 12 and 13 · Haar sampling at N=8

Each file holds one column m of the transition matrix, with the time and the output probabilities p0 to p8. Column m=1 is the stochastic distribution for W. [Frobenius and TV errors](haar.csv).

| Input | Exact | K=100 | K=1000 | K=10000 |
|---|---|---|---|---|""")
    for m in 0:8
        println(io,"| m=$m | ",join(["[CSV](S_$(k)_m$m.csv)" for k in ("exact",KS...)]," | ")," |")
    end
    println(io,"""
## Figures 14 and 15 · Time averages at N=8

Each row holds t, the exact probabilities p0 to p8 and the stochastic predictions s0 to s8, at 10001 points with step 0.01. Figure 14 averages the instantaneous distances and Figure 15 compares the averaged prediction with the [equilibrium distribution](equilibrium.csv).
""")
    for (state,label) in LABELS
        println(io,"**$label** · ",links([("Averages","average_$state.csv"),("Bound and limit","limit_$state.csv")]),
                "\n\n",numbered(".","readout_$(state)_"),"\n")
    end
    println(io,"""## Exact diagonalization · N=$(sizes(EXACT_SIZES))

Each size is diagonalized in the two reflection-parity sectors. The stationary distributions give, for every preparation, the probability of each sector ℓ.

| Calculation | Files |
|---|---|
| Stationary sector distributions | $(join(["[N=$n](stationary_N$n.csv)" for n in EXACT_SIZES]," · ")) |
| Every metric per size | [exact_metrics.csv](exact_metrics.csv) |
| Size comparison (Table III) | [TV distances](size_dependence.csv) · [Reference curves](power_laws.csv) |
| Positive-parity representative (Table IV) | [Reduction](reflection_parity.csv) · [Alternative matchings](matching_control.csv) |
| GHZ bounds and W variances | [Moments and bounds](revision_checks.csv) |
| Field sweep and integrable control, N=$(sizes(CONTROL_SIZES)) | [field_controls.csv](field_controls.csv) |
| Equilibration estimate at T=100 | [400 windows](gap_windows.csv) · [Minimum](equilibration_N8.csv) · [Effective dimensions](effective_dimensions.csv) |
| Haar control at t=1 | [256 replicas](haar_replicas.csv) · [RMS and standard error](haar_scaling.csv) |

## GPU Monte Carlo · N=$(sizes(MC_SIZES))

Each size uses $MC_SAMPLES initial states of the central sector, propagated to t=1 with double-precision Chebyshev. Each trajectory row holds the identifier, the seed, the degree and truncation bound, the normalization error, the two-half-step diagnostics (NaN when not repeated) and the probabilities p0 to pN. [Summary of every size](montecarlo/summary.csv).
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
