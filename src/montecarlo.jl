# Analyze the GPU trajectories of every Monte Carlo size into data/montecarlo/N*/.
include("io.jl")
include("tex.jl")
include("statistics.jl")

function trajectories(run,n)
    paths = [joinpath(run,"mc","N$n","chunk_$i.csv") for i in 1:cld(MC_SAMPLES,MC_CHUNK)]
    for p in paths
        complete(p) || error("Invalid or missing checkpoint: $p")
    end
    rows = reduce(vcat,table.(paths))
    @assert size(rows)==(MC_SAMPLES,n+9)
    rows,paths
end

# Keep each CSV small enough for the GitHub table viewer.
function split_trajectories(paths,dir)
    parts = min(16,length(paths))
    per = cld(length(paths),parts)
    for part in 1:parts
        atomic_write(joinpath(dir,@sprintf("trajectories_%02d.csv",part))) do io
            for (j,p) in enumerate(paths[(part-1)*per+1:min(part*per,end)])
                lines = readlines(p)
                @assert length(lines)==MC_CHUNK+1
                j==1 && println(io,lines[1])
                foreach(line->println(io,line),lines[2:end])
            end
        end
    end
end

function analyze(run)
    k = MC_SAMPLES
    summary = Vector{Float64}[]
    for n in MC_SIZES
        rows,paths = trajectories(run,n)
        dir = joinpath(MC,"N$n")
        (;chosen,mid,tv,sd) = pair_statistics(rows,n,dir,OUT)
        save("selection","pair_id,median_tv,selected_tv,peak_sd,max_norm_error",
             [chosen mid tv[chosen] maximum(sd) maximum(rows[:,5])];dest=dir)
        # Per-block diagnostics of the Chebyshev propagation.
        blocks = [[i,first(ids),last(ids),maximum(rows[ids,5]),sum(rows[ids,6])]
                  for (i,ids) in enumerate(Iterators.partition(1:k,MC_CHUNK))]
        save("blocks","block,first_id,last_id,max_norm_error,half_step_checks",
             permutedims(reduce(hcat,blocks));dest=dir)
        save("half_steps","sample_id,seed,check_max_entry,check_tv",rows[rows[:,6].==1,[1,2,7,8]];dest=dir)
        split_trajectories(paths,dir)
        # Consecutive disjoint groups of 2 and 28 inputs against the pooled column.
        P = permutedims(rows[:,9:end])
        pooled = mean(P,dims=2)
        bound = 1/sqrt(8*(binomial(n,n÷2)+1))
        for group in (2,28)
            m = k÷group
            means = dropdims(mean(reshape(P[:,1:group*m],n+1,group,m),dims=2),dims=2)
            gtv = vec(sum(abs,means.-pooled,dims=1))/2
            push!(summary,[n,k,k÷2,maximum(sd),bound,group,m,sqrt(mean(abs2,gtv)),
                           quantile(gtv,0.95),maximum(gtv),count(>(1e-3),gtv)])
            @printf("N=%d K=%d groups=%d peak pair SD=%.3e RMS TV=%.3e\n",n,group,m,maximum(sd),summary[end][8])
        end
    end
    save("summary","N,samples,pairs,peak_sd,entry_bound,K,groups,rms_tv_pooled,q95_tv,max_tv,above_1e3_inverse",
         permutedims(reduce(hcat,summary));dest=MC)
end
analyze(ARGS[1])
