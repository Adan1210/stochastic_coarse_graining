# Paper tables and controls built from the exact parity-block results of exact.jl.
include("scaling.jl")

# Column names of the four control tables, in the order controls() fills them.
const HEADERS = (
    size_dependence = "N,Neel,GHZ,W,minimum_adjacent_energy_spacing,distinct_energy_blocks",
    reflection_parity = "N,D_TV_tau1,D_TV_tau1_plus,difference,reduction_percent",
    matching_control = "N,unrefined_TV,reflection_TV,alternatives,alternatives_min_TV,alternatives_median_TV,alternatives_max_TV,alternatives_below_reflection,alternatives_below_unrefined,reflection_rank,total_matchings",
    revision_checks = "N,GHZ_overlap_bound_eq88,GHZ_analytic_bound_eq89,GHZ_fourth_moment_bound,GHZ_mu4_up,GHZ_mu4_down,GHZ_mean_up,GHZ_mean_down,GHZ_variance_up,W_mean_energy,tau1_mean_energy,tau1_even_mean_energy,W_energy_variance,tau1_energy_variance,tau1_even_energy_variance,variance_gap_tau1,variance_gap_tau1_even,predicted_gap_tau1,predicted_gap_tau1_even",
)

# Maximum occupancy of a half-open gap window, using two monotone pointers.
function occupancy(gaps,width)
    stop = 1
    best = 0
    for i in eachindex(gaps)
        while stop<=length(gaps) && gaps[stop]<gaps[i]+width
            stop += 1
        end
        best = max(best,stop-i)
    end
    best
end

function equilibration(r)
    E = r.en
    d = length(E)
    gaps = sort!([x-y for x in E for y in E if x!=y])
    span = last(E)-first(E)
    widths = exp.(range(log(1e-6),log(2span),length=400))
    counts = [occupancy(gaps,w) for w in widths]
    f = counts .* (1 .+ 8log2(d) ./ (100 .* widths))
    i = argmin(f)
    floor_f = count(>(0),gaps)*8log2(d)/(100span)
    @assert f[i]>=floor_f
    save("gap_windows","epsilon,count,f",hcat(widths,counts,f))
    save("equilibration_N8","T,levels,positive_gaps,bandwidth,f_floor,rhs_floor,epsilon,count,f_min",
         [100 d count(>(0),gaps) span floor_f 0.5sqrt(9floor_f/d) widths[i] counts[i] f[i]])
    eff = vec(1 ./ sum(abs2,r.weights[:,1:6],dims=1))
    save("effective_dimensions","Neel,GHZ,W,Neel_representative,GHZ_representative,W_representative",
         hcat(eff,0.5 .* sqrt.(9f[i] ./ eff))')
end

function scaling(H,ids)
    U = exp(-im*H)[:,ids[2]]
    effects = [U[g,:]'*U[g,:] for g in ids]
    truth = real.(tr.(effects))/8
    variance = (sum(A->sum(abs2,A),effects)/8-sum(abs2,truth))/9
    rng = Xoshiro(REPLICA_SEED)
    errors = zeros(256,3)
    for i in axes(errors,1)
        for (j,C) in enumerate(covariances(rng,8))
            estimate = [real(dot(A,C)) for A in effects]
            errors[i,j] = sum(abs2,estimate-truth)
        end
    end
    rms = sqrt.(vec(mean(errors,dims=1)))
    se = vec(std(errors,dims=1))./(32 .* rms)
    exact = sqrt.(variance ./ collect(KS))
    @assert all(abs.(rms-exact) .< 6 .* se)
    save("haar_replicas","replica,squared_l2_100,squared_l2_1000,squared_l2_10000",hcat(1:256,errors))
    save("haar_scaling","K,replicas,RMS_l2_empirical,RMS_l2_exact,SE_RMS_delta_method",
         hcat(collect(KS),fill(256,3),rms,exact,se))
end

# One exact size: distinct energies with their weights, sector readouts and metrics.
function load_exact(run,n)
    dir = joinpath(run,"exact","N$n")
    for f in ("energy.csv","readout.csv","metrics.csv")
        complete(joinpath(dir,f)) || error("Invalid or missing result: $dir/$f")
    end
    e = table(joinpath(dir,"energy.csv"))
    p = table(joinpath(dir,"readout.csv"))
    @assert p[:,1]==0:n && size(e,2)==10
    (;en=e[:,1],weights=e[:,2:end],p=p[:,2:end],m=record(joinpath(dir,"metrics.csv")))
end

function record(path)
    header = split(readline(path),',')
    values = vec(table(path))
    @assert length(values)==length(header)
    Dict(zip(header,values))
end

# Merge single-row metrics files into one table, sorted by size, edge field and h.
function merge_metrics(paths)
    header = readline(first(paths))
    @assert all(p->readline(p)==header,paths)
    rows = reduce(vcat,table.(paths))
    header,rows[sortperm(collect(eachrow(rows[:,[1,3,2]]))),:]
end

function controls(run)
    sizes,reflection,matches,checks = [Vector{Float64}[] for _ in 1:4]
    for n in EXACT_SIZES
        r = load_exact(run,n)
        m = r.m
        tv(i,j) = sum(abs,r.p[:,i]-r.p[:,j])/2
        err = [tv(1,4),tv(2,5),tv(3,6),tv(3,7)]
        @assert maximum(abs,err-[m["Neel"],m["GHZ"],m["W"],m["Wplus"]])<1e-12
        foreach(probcheck,eachcol(r.weights))
        n==8 && equilibration(r)
        save("stationary_N$n","ell,Neel,GHZ,W,central,polarized,tau1,tau_plus,up,down",hcat(0:n,r.p))
        a,b = err[3:4]
        push!(sizes,[n,err[1:3]...,m["min_gap"],m["blocks"]])
        push!(reflection,[n,a,b,a-b,100*(a-b)/a])
        total,rank = m["matchings"],m["rank"]
        @assert total==prod(1:2:n-1)
        push!(matches,[n,a,b,total-1,m["min_alt"],m["median_alt"],m["max_alt"],rank-1,
                       m["below_unrefined"],rank,total])
        means = r.weights'*r.en
        moment(j,k) = dot(r.weights[:,j],(r.en.-means[j]).^k)
        fourth = [moment(j,4) for j in (8,9)]
        for (s,mu) in zip((1,-1),fourth)
            expected = G^4*(3n^2-2n)+G^2*(2*(-2s*(H0-1)-2)^2+(n-2)*(-2s*H0-4)^2)
            @assert isapprox(mu,expected,rtol=1e-8)
        end
        gap = abs(n*H0-2)
        second_bound = min(0.5,G*sqrt(n)/gap)
        fourth_bound = min(0.5,sum(sqrt,fourth)/(2gap^2))
        overlap = m["overlap"]
        @assert err[2]<=overlap+1e-10 && overlap<=second_bound+1e-10
        vars = [moment(j,2) for j in (3,6,7)]
        push!(checks,[n,overlap,second_bound,fourth_bound,fourth...,means[8],means[9],moment(8,2),
                      means[[3,6,7]]...,vars...,vars[1]-vars[2],vars[1]-vars[3],2G^2*(n-1),2G^2*(n-2)])
    end
    for (name,rows) in zip(keys(HEADERS),(sizes,reflection,matches,checks))
        save(string(name),HEADERS[name],permutedims(reduce(hcat,rows)))
    end
    # Every metric of the exact study and of the field controls, unrounded.
    save("exact_metrics",merge_metrics([joinpath(run,"exact","N$n","metrics.csv") for n in EXACT_SIZES])...)
    paths = String[]
    for (dir,_,files) in walkdir(joinpath(run,"controls"))
        "metrics.csv" in files && push!(paths,joinpath(dir,"metrics.csv"))
    end
    save("field_controls",merge_metrics(paths)...)
    reference_curves(joinpath(DATA,"power_laws.csv"),first.(sizes),sizes[1][4])
    write_tables(OUT,sizes,reflection)
end
