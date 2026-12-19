# Zero-magnetization representatives with a fixed number q of domain walls (Neel refinement).
# exact.jl keeps no eigenvectors, so each reflection-parity block is diagonalized again here.
# Both the representatives and the readout are reflection invariant: the two blocks never mix.

const WALL_SIZES = filter(<=(14),EXACT_SIZES)

reflect(x,n) = Int(bitreverse(UInt(x)) >> (8sizeof(Int)-n))
walls(x,n) = count_ones((x ⊻ (x >> 1)) & ((1 << (n-1))-1))

# Dephased readout of every representative, restricted to one parity block.
function wall_block(n,parity,counts)
    dim = 1 << n
    reps = [x for x in 0:dim-1 if x < reflect(x,n) || (x == reflect(x,n) && parity == 1)]
    m = length(reps)
    loc, coeff = zeros(Int,dim), zeros(dim)
    for (i,x) in enumerate(reps)
        y = reflect(x,n)
        loc[x+1] = loc[y+1] = i
        coeff[x+1] = x==y ? 1.0 : inv(sqrt(2.0))
        coeff[y+1] = parity*coeff[x+1]
    end
    H = zeros(m,m)
    for (j,x) in enumerate(reps)
        H[j,j] = diagonal(x,n,H0,1.0)
        for k in 0:n-1
            y = (x ⊻ (1<<k))+1
            loc[y]==0 && continue
            H[loc[y],j] += G*coeff[y]/coeff[x+1]
        end
    end
    @assert H ≈ H'
    E,V = eigen!(Symmetric(H), alg=LinearAlgebra.DivideAndConquer())
    # Dephasing keeps only the diagonal when no two levels of the block coincide.
    @assert minimum(diff(E)) > 32eps(Float64)*max(1,maximum(abs,E))
    V .= abs2.(V)
    # A basis vector of the block carries the common value of its two configurations.
    tau = zeros(m,n-1)
    for (i,x) in enumerate(reps)
        count_ones(x) == n÷2 && (tau[i,walls(x,n)] = 1/counts[walls(x,n)])
    end
    labels = Float64.(count_ones.(reps)' .== (0:n))
    labels*V*(V'*tau)
end

function domain_walls(run)
    BLAS.set_num_threads(Threads.nthreads())
    rows = Vector{Float64}[]
    for n in WALL_SIZES
        counts = zeros(Int,n-1)
        for x in 0:(1<<n)-1
            count_ones(x) == n÷2 && (counts[walls(x,n)] += 1)
        end
        @assert sum(counts) == binomial(n,n÷2) && all(>(0),counts)
        p = wall_block(n,1,counts) + wall_block(n,-1,counts)
        foreach(probcheck,eachcol(p))
        exact = table(joinpath(run,"exact","N$n","readout.csv"))
        neel, central = exact[:,2], exact[:,5]
        # The representatives decompose the unrefined central mixture ...
        @assert maximum(abs,p*counts/binomial(n,n÷2)-central) < 1e-9
        # ... and q=N-1 holds only the Neel state and its reflection: exact closure.
        @assert maximum(abs,p[:,n-1]-neel) < 1e-9
        d = [sum(abs,p[:,q]-neel)/2 for q in 1:n-1]
        @assert issorted(d,rev=true)   # the discrepancy decreases with q
        for q in 1:n-1
            push!(rows,[n,q,counts[q],d[q],sum(abs,central-neel)/2])
        end
        println("N=$n D_TV to Neel for q=1..$(n-1): ",round.(d,digits=5))
    end
    save("domain_walls","N,q,configurations,D_TV_Neel,D_TV_Neel_unrefined",permutedims(reduce(hcat,rows)))
end
