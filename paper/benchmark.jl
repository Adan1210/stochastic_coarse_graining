# Run deterministic chunks of the central-sector benchmark using the upstream
# matrix-free Hamiltonian. The Python controller manages configuration and locks.
include(joinpath(@__DIR__, "julia", "ising.jl"))

function write_chunk(path, indices, config, H, basis, selected)
    (; n, seed, time, dim, tol) = config
    total = 1 << n
    state = zeros(ComplexF64, total)
    coefficients = zeros(ComplexF64, length(basis))
    mktemp(dirname(path)) do tmp, io
        header = ["sample_id","seed","numops","numiter","solver_residual","norm_error",
                  "checked","check_max_entry","check_tv"]
        println(io, join(vcat(header, ["p$i" for i in 0:n]), ","))
        for id in indices
            sample_seed = seed + id
            # Matches the Xoshiro(seed + sample_id) schedule of the original v1 script.
            haar_sector_state!(state, coefficients, Xoshiro(sample_seed), basis; clear=false)
            evolved, info = evolve_state(H, state, time; krylovdim=dim, tol=tol)
            probs = magnetization_probabilities(evolved, H)
            norm_error = abs(sum(probs)-1)
            @assert all(isfinite,probs) && minimum(probs)>=0 && norm_error<1e-8
            checked = id in selected
            check_max, check_tv = NaN, NaN
            if checked
                tight, _ = evolve_state(H, state, time; krylovdim=45,tol=1e-12)
                tight_probs = magnetization_probabilities(tight,H)
                diff = probs-tight_probs
                check_max, check_tv = maximum(abs,diff), sum(abs,diff)/2
                @assert check_max<1e-8 && check_tv<1e-8
                if n<=8
                    dense = hcat([H(x) for x in eachcol(Matrix{ComplexF64}(I,total,total))]...)
                    exact_probs = magnetization_probabilities(exp(-im*time*dense)*state,H)
                    @assert sum(abs,probs-exact_probs)/2 < 1e-9
                end
            end
            row=(id,sample_seed,info.numops,info.numiter,info.normres,norm_error,Int(checked),check_max,check_tv)
            println(io, join(row,","), ",", join(probs,","))
        end
        flush(io)
        close(io)
        mv(tmp,path)
    end
end

function main(args)
    out, ntext, ktext, seedtext, chunktext, ranktext, jobstext = args[1:7]
    n,k,seed,chunk,rank,jobs=parse.(Int,(ntext,ktext,seedtext,chunktext,ranktext,jobstext))
    config=(n=n,seed=seed,time=1.0,dim=30,tol=1e-9)
    BLAS.set_num_threads(1)
    H=build_ising_map(n;J=1.,g=(5+sqrt(5))/8,h=(1+sqrt(5))/4,workers=nthreads())
    basis=sector_basis(n,n÷2)
    selected=Set([1,cld(k,4),cld(k,2),cld(3*k,4),k])
    if length(args) == 8 && args[8] == "validation"
        ids = sort!(collect(selected))
        path = joinpath(out, "validation_inputs.csv")
        isfile(path) || write_chunk(path, ids, config, H, basis, selected)
        return
    end
    for index in rank:jobs:cld(k,chunk)
        first_id=(index-1)*chunk+1
        last_id=min(index*chunk,k)
        path=joinpath(out,"chunk_$(first_id)_$(last_id).csv")
        isfile(path) && continue
        write_chunk(path,first_id:last_id,config,H,basis,selected)
        println("Completed samples ", first_id, "-", last_id, " of ",k);flush(stdout)
    end
end
main(ARGS)
