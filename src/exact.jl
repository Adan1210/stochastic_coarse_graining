# Two independent reflection subspaces. No full Hilbert-space density matrices.
if get(ENV,"USE_MKL","1") == "1"
    using MKL
end
include("common.jl")
using Serialization

mirror(x,n) = Int(bitreverse(UInt(x)) >> (8sizeof(Int)-n))

function solve_sector(n, parity, h, edge)
    dim = 1 << n
    reps = [x for x in 0:dim-1 if x < mirror(x,n) || (x == mirror(x,n) && parity == 1)]
    m = length(reps)
    @assert 2m == dim + parity*(1 << (n÷2))
    loc, coeff = zeros(Int,dim), zeros(dim)
    for (i,x) in enumerate(reps)
        y = mirror(x,n)
        loc[x+1] = loc[y+1] = i
        coeff[x+1] = x==y ? 1.0 : inv(sqrt(2.0))
        coeff[y+1] = parity*coeff[x+1]
    end
    # Invariant H: recover each column from H|rep> divided by its orbit amplitude.
    H = zeros(m,m)
    for (j,x) in enumerate(reps)
        H[j,j] = diagonal(x,n,h,edge)
        for k in 0:n-1
            y = (x ⊻ (1<<k))+1
            loc[y]==0 && continue
            H[loc[y],j] += G*coeff[y]/coeff[x+1]
        end
    end
    for j in 1:m, i in 1:j-1
        @inbounds abs(H[i,j]-H[j,i]) < 1e-13 || error("asymmetric parity block")
    end
    println("N=$n parity=$parity dimension=$m h=$h edge=$edge")
    flush(stdout)
    E,V = eigen!(Symmetric(H), alg=LinearAlgebra.DivideAndConquer())
    labels = count_ones.(reps) .+ 1
    # Rows of V expressed in the original basis for the required configurations.
    function rows(xs)
        U = zeros(length(xs),m)
        for (k,x) in enumerate(xs)
            i = loc[x+1]
            i==0 || (@views U[k,:] .= coeff[x+1] .* V[i,:])
        end
        U
    end
    sites = rows([1<<k for k in 0:n-1])
    neel = sum(1<<k for k in 0:2:n-1)
    amps = rows([neel,0,dim-1])
    A = zeros(n+1,m)
    for j in 1:m, i in 1:m
        @inbounds A[labels[i],j] += V[i,j]^2
    end
    @assert maximum(abs,sum(A,dims=1).-1) < 1e-9
    # Keep off-diagonal readout effects for numerically degenerate eigenvalues.
    # A loose prefilter covers the final global 32-eps threshold.
    cross = Dict{Tuple{Int,Int},Vector{Float64}}()
    limit = dim * 32eps(Float64) * (n*G + n*abs(h) + 2abs(edge) + n)
    for j in 1:m
      for k in j+1:m
        E[k]-E[j] <= limit || break
        a=zeros(n+1)
        for i in 1:m
            @inbounds a[labels[i]] += V[i,j]*V[i,k]
        end
        cross[(j,k)]=a
      end
    end
    (;E,A,amps,sites,cross)
end

# Merge energy levels across both parities. The readout commutes with reflection,
# so cross-parity matrix elements vanish even for identical energies.
function measure(n, blocks, out)
    e = vcat(blocks[1].E,blocks[2].E)
    order = sortperm(e)
    gaps = diff(e[order])
    tol = 32eps(Float64)*max(1,maximum(abs,e))
    b = zeros(Int,length(e))
    b[order] = cumsum(vcat(1,Int.(gaps .> tol)))
    nb = maximum(b)
    # Columns: Neel, GHZ, W, central mixture, polarized mixture, tau1, tau+,
    # polarized up and down. Weights also determine the effective dimensions.
    weights = zeros(nb,9)
    p = zeros(n+1,9)
    response = zeros(n+1,n,n)
    offset = 0
    for (idx,block) in enumerate(blocks)
        (;E,A,amps,sites,cross) = block
        m=length(E)
        W = vec(sum(sites,dims=1))/sqrt(n)
        ghz = (amps[2,:]+amps[3,:])/sqrt(2)
        for j in 1:m
            g=b[offset+j]
            t = A[2,j]/n
            values = (amps[1,j]^2,ghz[j]^2,W[j]^2,A[n÷2+1,j]/binomial(n,n÷2),
                      (amps[2,j]^2+amps[3,j]^2)/2,t,idx==1 ? 2t : 0.0,amps[3,j]^2,amps[2,j]^2)
            for s in 1:9
                weights[g,s]+=values[s]
                @views p[:,s] .+= A[:,j].*values[s]
            end
        end
        # Coefficients of each matched pair in the dephased one-excitation readout.
        for i in 1:n, k in i+1:n
            @views response[:,i,k] .+= (2/n).*(A*(sites[i,:].*sites[k,:]))
        end
        for ((j,k),a) in cross
            b[offset+j]==b[offset+k] || continue
            t=a[2]/n
            vals=(amps[1,j]*amps[1,k],ghz[j]*ghz[k],W[j]*W[k],a[n÷2+1]/binomial(n,n÷2),
                  (amps[2,j]*amps[2,k]+amps[3,j]*amps[3,k])/2,t,idx==1 ? 2t : 0.0,
                  amps[3,j]*amps[3,k],amps[2,j]*amps[2,k])
            for s in 1:9
                @views p[:,s] .+= (2vals[s]).*a
            end
            for i in 1:n, l in i+1:n
                @views response[:,i,l] .+= (2/n*(sites[i,j]*sites[l,k]+sites[i,k]*sites[l,j])).*a
            end
        end
        offset+=m
    end
    foreach(probcheck,eachcol(weights))
    foreach(probcheck,eachcol(p))
    tv(i,j)=sum(abs,p[:,i]-p[:,j])/2
    err=[tv(1,4),tv(2,5),tv(3,6),tv(3,7)]
    en=e[order[vcat(true,gaps .> tol)]]
    overlap = sum(sqrt.(weights[:,8].*weights[:,9]))/2
    @assert err[2] <= overlap+1e-9
    if !isnothing(out)
        atomic_write(joinpath(out,"energy.csv")) do io
            csv(io,"energy","Neel","GHZ","W","central","polarized","tau1","tau_plus","up","down")
            for j in 1:nb
                csv(io,en[j],weights[j,:]...)
            end
        end
        atomic_write(joinpath(out,"readout.csv")) do io
            csv(io,"ell","Neel","GHZ","W","central","polarized","tau1","tau_plus","up","down")
            for j in 1:n+1
                csv(io,j-1,p[j,:]...)
            end
        end
    end
    (;p,err,response,overlap,en,weights,nb,gap=minimum(gaps),tol)
end

# Depth-first enumeration stores only the distances, never millions of matchings.
function distances!(vals, residual, pair, mask, depth)
    if iszero(mask)
        v=0.0
        for ell in axes(residual,1)
            v+=abs(residual[ell,depth])
        end
        push!(vals,v/2)
        return
    end
    i=trailing_zeros(mask)+1
    rest=mask & (mask-1)
    choices=rest
    while choices!=0
        j=trailing_zeros(choices)+1
        choices &= choices-1
        for ell in axes(residual,1)
            @inbounds residual[ell,depth+1]=residual[ell,depth]-pair[ell,i,j]
        end
        distances!(vals,residual,pair,rest ⊻ (1<<(j-1)),depth+1)
    end
end

function matching(n,r)
    base=r.p[:,3]-r.p[:,6]
    refl=sum(r.response[:,i,n+1-i] for i in 1:n÷2)
    @assert norm(base-sum(r.response,dims=(2,3))[:])<1e-9
    @assert norm(refl-(r.p[:,7]-r.p[:,6]))<1e-9
    vals=Float64[]
    sizehint!(vals,prod(1:2:n-1))
    scratch=zeros(n+1,n÷2+1)
    scratch[:,1]=base
    distances!(vals,scratch,r.response,(1<<n)-1,1)
    total=length(vals)
    @assert total==prod(1:2:n-1)
    ref=r.err[4]
    i=argmin(abs.(vals.-ref))
    @assert abs(vals[i]-ref)<1e-9
    deleteat!(vals,i)
    (total,count(<(ref-1e-12),vals)+1,minimum(vals),median!(vals),maximum(vals),count(<(r.err[3]),vals))
end

function study(n,h,edge,out,full)
    mkpath(out)
    file=joinpath(out,"metrics.csv")
    if all(complete(joinpath(out,f)) for f in ("metrics.csv","energy.csv","readout.csv"))
        println("Verified checkpoint ",out)
        return
    end
    blocks = map((1,-1)) do parity
        path=joinpath(out,"parity_$parity.bin")
        if complete(path)
            deserialize(path)
        else
            block=@time solve_sector(n,parity,h,edge)
            atomic_write(io->serialize(io,block),path)
            seal(path)
            GC.gc()
            block
        end
    end
    r=measure(n,blocks,out)
    if r.nb < (1<<n)
        println("Energy clustering: ",r.nb," distinct blocks at tolerance ",r.tol," for ",out)
    end
    total,rank,lo,med,hi,better=full ? matching(n,r) : (0,0,NaN,NaN,NaN,0)
    gap=abs(n*h-2edge)
    mu(s)=G^4*(3n^2-2n)+G^2*(2*(-2s*(h-edge)-2)^2+(n-2)*(-2s*h-4)^2)
    for (i,s) in ((8,1),(9,-1))
        delta=r.en.-(n-1+s*(n*h-2edge))
        @assert isapprox(dot(r.weights[:,i],delta.^4),mu(s),rtol=1e-8)
    end
    second=gap==0 ? 0.5 : min(0.5,G*sqrt(n)/gap)
    fourth=gap==0 ? 0.5 : min(0.5,(sqrt(mu(1))+sqrt(mu(-1)))/(2gap^2))
    @assert r.err[2]<=min(second,fourth)+1e-9
    variances=[dot(w,r.en.^2)-dot(w,r.en)^2 for w in eachcol(r.weights)]
    @assert isapprox(variances[3]-variances[6],2G^2*(n-1),rtol=1e-8)
    @assert isapprox(variances[3]-variances[7],2G^2*(n-2),rtol=1e-8)
    spec(i,j)=sum(abs,r.weights[:,i]-r.weights[:,j])/2
    d0,d1=r.err[3:4]
    atomic_write(file) do io
        csv(io,"N,h,edge,Neel,GHZ,W,Wplus,difference,reduction_percent,mix_percent,min_gap,blocks,merge_tol,overlap,second,fourth,mu4_up,mu4_down,matchings,rank,min_alt,median_alt,max_alt,below_unrefined,W_spectral_TV,plus_spectral_TV,var_W,var_tau,var_plus,deff_Neel,deff_GHZ,deff_W,deff_central,deff_polarized,deff_tau,deff_plus")
        csv(io,n,h,edge,r.err...,d0-d1,100*(d0-d1)/d0,100/(n-1),r.gap,r.nb,r.tol,
            r.overlap,second,fourth,mu(1),mu(-1),total,rank,lo,med,hi,better,
            spec(3,6),spec(3,7),variances[[3,6,7]]...,
            [inv(sum(abs2,r.weights[:,j])) for j in 1:7]...)
    end
    for f in ("energy.csv","readout.csv","metrics.csv")
        seal(joinpath(out,f))
    end
    println("stationary errors ",r.err," reflection rank ",rank,"/",total)
    flush(stdout)
end

function main()
    root,task=ARGS
    BLAS.set_num_threads(parse(Int,get(ENV,"CPU_THREADS","32")))
    BLAS.BlasInt==Int64 || error("ILP64 BLAS required")
    println("BLAS ",BLAS.get_config()," threads=",BLAS.get_num_threads())
    if task=="exact"
      for n in EXACT_SIZES
        study(n,H0,1.0,joinpath(root,"exact","N$n"),true)
      end
      return
    end
    @assert task=="controls"
    for n in CONTROL_SIZES
        # Remove edge fields as well for the transverse-field integrable control.
        study(n,0.0,0.0,joinpath(root,"controls","N$n","integrable"),false)
        for (i,h) in enumerate(SMOKE ? [2/n] : sort(unique(round.(vcat(collect(0:20)./20,[2/n-0.1,2/n,2/n+0.1]),digits=14))))
            study(n,h,1.0,joinpath(root,"controls","N$n","field_$i"),false)
        end
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && main()
