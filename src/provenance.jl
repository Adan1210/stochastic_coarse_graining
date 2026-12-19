# Rebuild the numerical section of README from Julia outputs only.
include("io.jl")
const START = "<!-- paper-values:start -->"
const STOP = "<!-- paper-values:end -->"
data(name) = table(joinpath(DATA,name*".csv"))

function row!(io,fields,tex,extra="")
    # Check the actual printed digits, not just the binary input.
    line = join(fields," & ") * " " * repeat("\\",2)
    line in tex || error("LaTeX row differs from CSV: $line")
    println(io,"| ",join(fields," | "),extra," |")
end

function results(io)
    sizes = data("size_dependence")
    parity = data("reflection_parity")
    @assert sizes[:,1]==parity[:,1]==collect(EXACT_SIZES)
    size_tex = readlines(joinpath(OUT,"size_table.tex"))
    parity_tex = readlines(joinpath(OUT,"Table_IV_Reflection.tex"))
    println(io,raw"""### Table III · Stationary distance per preparation

| N | Néel | GHZ | W | Sector probabilities |
|---:|---:|---:|---:|:---|""")
    for (i,row) in enumerate(eachrow(sizes))
        n = Int(row[1])
        p = data("stationary_N$n")
        @assert p[:,1]==0:n
        tv(a,b) = sum(abs,p[:,a]-p[:,b])/2
        a,b = tv(4,7),tv(4,8)
        @assert maximum(abs,row[2:4]-[tv(2,5),tv(3,6),a])<1e-12
        @assert maximum(abs,parity[i,2:end]-[a,b,a-b,100*(a-b)/a])<1e-10
        fields = [string(n); [@sprintf("%.6f",x) for x in row[2:4]]]
        row!(io,fields,size_tex," | [N=$n](gallery/data/stationary_N$n.csv)")
    end
    println(io,raw"""

### Table IV · Keeping the reflection parity of W

| N | Original | Positive parity | Difference | Reduction (%) |
|---:|---:|---:|---:|---:|""")
    for row in eachrow(parity)
        fields = [string(Int(row[1])); [@sprintf("%.8f",x) for x in row[2:4]]; @sprintf("%.2f",row[5])]
        row!(io,fields,parity_tex)
    end
    println(io,raw"""

### Domain-wall representatives of the Néel state

Uniform mixtures with zero magnetization and q domain walls, compared with the exact stationary readout of the Néel state. q=N/2 is the mean number of walls of the unrefined representative, and q=N-1 recovers the Néel readout exactly. [Julia code](src/walls.jl) · [Every q](gallery/data/domain_walls.csv).

| N | q=N/2 | Unrefined (Table III) | q=N-1 |
|---:|---:|---:|---:|""")
    walls = data("domain_walls")
    for n in unique(Int.(walls[:,1]))
        r = walls[walls[:,1].==n,:]
        @assert r[:,2]==1:n-1
        @printf(io,"| %d | %.5f | %.5f | %.1e |\n",n,r[n÷2,4],r[1,5],r[end,4])
    end
    println(io,raw"""

### Time averages · N=8, T=100

Values at the end of the averaging window. The distance between the averaged distributions integrates the energy-basis phases exactly. The last two columns give the largest change of each diagnostic when the step is doubled from 0.01 to 0.02. [Julia code](src/small.jl).

| State | Averaged distance (Fig. 9) | Averaged prediction to equilibrium (Fig. 4) | Infinite-time limit (Fig. 4) | Between averaged distributions | Step change (Fig. 9) | Step change (Fig. 4) |
|:---|---:|---:|---:|---:|---:|---:|""")
    for (state,label) in (("neel","Néel"),("ghz","GHZ"),("w","W"))
        l = data("limit_$state")
        @printf(io,"| [%s](gallery/data/limit_%s.csv) | %.5f | %.5f | %.5f | %.5f | %.2e | %.2e |\n",
                label,state,l[4],l[6],l[2],l[5],l[7],l[8])
    end
    println(io,raw"""

### Haar control · N=8, t=1

Each row summarizes 256 [independent replicas](gallery/data/haar_replicas.csv). The empirical RMS is the root mean of the squared errors stored for each K. The exact RMS follows from the Haar moments. The standard error uses the delta method. [Julia code](src/controls.jl) · [Full results](gallery/data/haar_scaling.csv).

| K | Empirical RMS | Exact RMS | Standard error of the RMS |
|---:|---:|---:|---:|""")
    for row in eachrow(data("haar_scaling"))
        @printf(io,"| %d | %.6g | %.6g | %.6g |\n",row[1],row[3:5]...)
    end
    mc(name) = data("montecarlo/N20/$name")
    chosen,mid,tv = mc("selection")
    checks = mc("half_steps")
    blocks = mc("blocks")
    println(io,"\n### Central column · N=20, t=1 (Figures 5 and 6)\n")
    @printf(io,"The %d trajectories form %d [disjoint pairs](gallery/data/montecarlo/N20/pairs.csv). The median TV is %.5g. [Pair %d](gallery/data/montecarlo/N20/selection.csv) joins inputs %d and %d, with TV %.5g. The largest entry of the [`empirical_rmse`](gallery/data/montecarlo/N20/column.csv) column is %.3g.\n\n",
            blocks[end,3],size(mc("pairs"),1),mid,chosen,2chosen-1,2chosen,tv,maximum(mc("column")[:,5]))
    @printf(io,"Repeating %d inputs with [two Chebyshev half steps](gallery/data/montecarlo/N20/half_steps.csv) changes the TV by at most %.3g. The largest normalization error over the [512 blocks](gallery/data/montecarlo/N20/blocks.csv) is %.3g. [Julia statistics](src/statistics.jl) · [LaTeX macros](gallery/paper_results.tex).\n",
            size(checks,1),maximum(checks[:,4]),maximum(blocks[:,4]))
    println(io,raw"""

### Monte Carlo per size · t=1

Each size uses 8192 trajectories seeded with Xoshiro(1234 + i). The pair SD is the largest standard deviation between pairs over the sectors, and the bound is $1/\sqrt{8(d+1)}$, with $d$ the dimension of the central sector. The TV RMS compares disjoint groups of K trajectories with the reference column. [Summary](gallery/data/montecarlo/summary.csv) · [Figures](gallery/extension/).

| N | Largest pair SD | Bound | TV RMS (K=2) | TV RMS (K=28) | Data |
|---:|---:|---:|---:|---:|:---|""")
    summary = data("montecarlo/summary")
    for n in MC_SIZES
        a,b = (summary[(summary[:,1].==n) .& (summary[:,6].==k),:] for k in (2,28))
        @printf(io,"| %d | %.4g | %.4g | %.4g | %.4g | [N=%d](gallery/data/montecarlo/N%d/) |\n",
                n,a[4],a[5],a[8],b[8],n,n)
    end
end

function update(check)
    file = joinpath(ROOT,"README.md")
    old = read(file,String)
    prefix,rest = split(old,START;limit=2)
    _,suffix = split(rest,STOP;limit=2)
    new = prefix * START * "\n" * sprint(results) * STOP * suffix
    if check
        new==old || error("README differs from numerical results. Run julia --project=src src/provenance.jl")
    elseif new!=old
        write(file,new)
    end
end
update(ARGS==["--check"])
