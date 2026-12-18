include("io.jl")
readcsv(name) = table(joinpath(DATA,name*".csv"))
const TIMES = collect(0:0.1:100)
for (j,state) in enumerate(STATES)
    series = readcsv(state)
    @assert size(series)==(1001,6) && series[:,1]≈TIMES && all(isfinite,series)
    j<=2 && continue
    raw = reduce(vcat,[readcsv(@sprintf("readout_%s_%02d",state,i)) for i in 1:10])
    @assert raw[:,1]==collect(0:0.01:100)
    for cols in (2:10,11:19)
        foreach(probcheck,eachrow(raw[:,cols]))
    end
    a = readcsv("average_$state")
    @assert a[:,1]==raw[:,1]
    @assert all(isfinite,a) && minimum(a[:,2:3])>=0 && maximum(a[:,2:3])<=1
end
haar = readcsv("haar")
@assert size(haar)==(1001,7) && maximum(abs,haar[:,1]-TIMES)<1e-12
@assert all(isfinite,haar) && minimum(haar)>=0 && maximum(haar[1,:])<1e-10
for j in (2,5)
    @assert mean(haar[:,j])>mean(haar[:,j+1])>mean(haar[:,j+2])
end
function transitions(key)
    cols = [readcsv("S_$(key)_m$m") for m in 0:8]
    @assert all(col->col[:,1]==haar[:,1],cols)
    A = cat((col[:,2:end] for col in cols)...,dims=3)
    @assert minimum(A)>=-1e-12 && maximum(abs,sum(A,dims=2).-1)<1e-10
    A
end
S = transitions("exact")
for (j,k) in enumerate(KS)
    delta = transitions(k)-S
    relative = sqrt.(sum(abs2,delta,dims=(2,3))./sum(abs2,S,dims=(2,3)))
    tv = sum(abs,delta[:,:,2],dims=2)/2
    @assert maximum(abs,vec(relative)-haar[:,j+1])<1e-12
    @assert maximum(abs,vec(tv)-haar[:,j+4])<1e-12
end
# Monte Carlo: every size, trajectory, pair and diagnostic.
summary = table(joinpath(MC,"summary.csv"))
@assert summary[:,1]==repeat(collect(MC_SIZES),inner=2) && summary[:,6]==repeat([2,28],length(MC_SIZES))
for n in MC_SIZES
    dir = joinpath(MC,"N$n")
    rd(name) = table(joinpath(dir,name*".csv"))
    parts = sort(filter(f->startswith(f,"trajectories_"),readdir(dir)))
    rows = reduce(vcat,[rd(first(splitext(f))) for f in parts])
    @assert rows[:,1]==1:MC_SAMPLES && rows[:,2]==(SEED+1):(SEED+MC_SAMPLES)
    foreach(probcheck,eachrow(rows[:,9:end]))
    pairs = rd("pairs")
    @assert size(pairs,1)==MC_SAMPLES÷2 && size(rd("column"),1)==n+1
    selection = rd("selection")
    @assert selection[3]==pairs[Int(selection[1]),4] && selection[5]==maximum(rows[:,5])
    blocks = rd("blocks")
    @assert blocks[:,2]==1:MC_CHUNK:MC_SAMPLES && blocks[:,3]==MC_CHUNK:MC_CHUNK:MC_SAMPLES
    @assert maximum(blocks[:,4])==maximum(rows[:,5])
    @assert rd("half_steps")==rows[rows[:,6].==1,[1,2,7,8]]
    @assert sum(blocks[:,5])==(n==20 ? 9 : 5)
end
# Exact sizes: control tables, stationary distributions and merged metrics.
for name in ("size_dependence","reflection_parity","revision_checks","matching_control","exact_metrics")
    @assert readcsv(name)[:,1]==collect(EXACT_SIZES)
end
for n in EXACT_SIZES
    foreach(probcheck,eachcol(readcsv("stationary_N$n")[:,2:end]))
end
@assert sort(unique(readcsv("field_controls")[:,1]))==collect(CONTROL_SIZES)
for name in ("Table_IV_Reflection.tex","size_table.tex")
    @assert filesize(joinpath(OUT,name))>100
end
@assert occursin("Chebyshev",read(joinpath(OUT,"paper_results.tex"),String))
estimate = readcsv("equilibration_N8")
windows = readcsv("gap_windows")
@assert estimate[7:9]==windows[argmin(windows[:,3]),:]
dims = readcsv("effective_dimensions")
@assert dims[2,:] ≈ 0.5 .* sqrt.(9estimate[9] ./ dims[1,:])
scaling = readcsv("haar_scaling")
@assert vec(sqrt.(mean(readcsv("haar_replicas")[:,2:4],dims=1))) ≈ scaling[:,3]
@assert all(abs.(scaling[:,3]-scaling[:,4]) .< 6 .* scaling[:,5])
panels = ["fig01_block_decomposition","fig02_down","fig03_up","fig04_neel","fig05_ghz","fig06_w",
          "fig07_neel_intra","fig08_ghz_inter","fig09_w_intra","fig10_central_column",
          "fig11_entrywise_rmse","fig12_matrix_error","fig13_column_error",
          "fig14a_neel","fig14b_ghz","fig14c_w","fig15a_neel","fig15b_ghz","fig15c_w"] .* ".pdf"
append!(panels,["W_reflection_symmetry_comparison.pdf","W_reflection_symmetry_loglog.pdf","stationary_TV_scaling.pdf"])
ext = ["mc_scaling","reflection","ghz_bounds","effective_dimension","energy_vs_readout","transverse_control"]
append!(ext,["central_column_N$n" for n in MC_SIZES],["entrywise_rmse_N$n" for n in MC_SIZES],
        ["field_N$n" for n in CONTROL_SIZES])
append!(panels,joinpath.("extension",ext.*".pdf"))
for (dir,_,files) in walkdir(OUT), f in files
    endswith(f,".pdf") && @assert relpath(joinpath(dir,f),OUT) in panels "unexpected figure $f"
end
for pdf in panels
    for (ext,magic) in ((".png",UInt8[0x89,0x50,0x4e,0x47]),(".pdf",codeunits("%PDF")))
        path = joinpath(OUT,first(splitext(pdf))*ext)
        @assert filesize(path)>1000
        @assert open(io->read(io,4),path)==magic
    end
end
println("Verified ",length(panels)," figures, ",length(MC_SIZES)," Monte Carlo sizes, ",
        length(EXACT_SIZES)," exact sizes, tables and controls.")
