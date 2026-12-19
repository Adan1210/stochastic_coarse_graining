# Matrix-free Chebyshev propagation at Jt=1. Each process owns one device.
include("common.jl")
const GPU = get(ENV,"BACKEND","cuda") == "cuda"

# Bound the omitted Chebyshev tail using |J_k(x)| <= (x/2)^k/k!.
# This is a truncation bound, not a floating-point residual.
function series(x, tol)
    b = 1.0
    coeff = ComplexF64[ccall((:jn,Base.Math.libm), Cdouble,(Cint,Cdouble),0,x)]
    for k in 1:512
        b *= x/(2k)
        ratio = x/(2(k+1))
        if ratio<1 && 2b/(1-ratio)<tol
            return coeff,2b/(1-ratio)
        end
        bk = ccall((:jn,Base.Math.libm), Cdouble,(Cint,Cdouble),k,x)
        push!(coeff, 2*(-im)^k*bk)
    end
    error("Chebyshev tail failed to converge")
end

@inline function step_at!(i,prev,cur,result,diag,n,scale,c)
    @inbounds begin
        v = diag[i]*cur[i]
        for j in 0:n-1
            v += G*cur[((i-1) ⊻ (1<<j))+1]
        end
        # Overwrite T_(k-2) only after reading its local element.
        y = scale*v-prev[i]
        prev[i] = y
        result[i] += c*y
    end
    return nothing
end
function step!(prev::Vector,cur,result,diag,n,scale,c)
    for i in eachindex(cur)
        step_at!(i,prev,cur,result,diag,n,scale,c)
    end
end
function readout(y::Vector,n)
    p=zeros(n+1)
    for i in eachindex(y)
        @inbounds p[count_ones(i-1)+1]+=abs2(y[i])
    end
    p
end
if GPU
    using CUDA
    include("kernels.jl")
end

function propagate!(buf,psi,t,tol)
    (;prev,cur,result,diag,n,radius)=buf
    coeff,tail=series(t*radius,tol)
    fill!(prev,zero(ComplexF64))
    copyto!(cur,psi)
    result .= coeff[1].*cur
    for k in 1:length(coeff)-1
        step!(prev,cur,result,diag,n,(k==1 ? 1.0 : 2.0)/radius,coeff[k+1])
        prev,cur=cur,prev
    end
    result,length(coeff)-1,tail
end

function workspace(n)
    d = [diagonal(x,n,H0,1.0) for x in 0:(1<<n)-1]
    radius = maximum(abs,d)+n*G
    diag = GPU ? CUDA.CuArray(d) : d
    z()=similar(diag,ComplexF64)
    (;diag,radius,n,prev=z(),cur=z(),result=z())
end

function sample!(buf,host,sites,coeff,id,check)
    n=buf.n
    randn!(Xoshiro(SEED+id),coeff)
    coeff .*= inv(norm(coeff))
    host[sites] = coeff
    psi=GPU ? CUDA.CuArray(host) : host
    y,degree,tail=propagate!(buf,psi,1.0,CHEB_TOL)
    p=readout(y,n)
    probcheck(p)
    entry,dist=NaN,NaN
    if check
        half,_,_=propagate!(buf,psi,0.5,1e-15)
        tight,_,_=propagate!(buf,copy(half),0.5,1e-15)
        q=readout(tight,n)
        probcheck(q)
        entry=maximum(abs,p-q)
        dist=sum(abs,p-q)/2
        @assert entry<1e-9 && dist<1e-9
        if n<=8
            H=Matrix(Diagonal(Array(buf.diag)))
            for x in 0:length(host)-1, j in 0:n-1
                H[(x ⊻ (1<<j))+1,x+1]=G
            end
            gold=readout(exp(-im*H)*host,n)
            @assert sum(abs,gold-p)/2<1e-10
        end
    end
    (id,SEED+id,degree,tail,abs(sum(p)-1),Int(check),entry,dist,p...)
end

function chunks(out,n,K,rank,jobs,chunk)
    mkpath(out)
    indices=collect(rank:jobs:cld(K,chunk))
    path(i)=joinpath(out,"chunk_$i.csv")
    filter!(i->!complete(path(i)),indices)
    isempty(indices) && return
    buf=workspace(n)
    host=zeros(ComplexF64,1<<n)
    sites=findall(i->count_ones(i-1)==n÷2,eachindex(host))
    @assert length(sites)==binomial(n,n÷2)
    coeff=zeros(ComplexF64,length(sites))
    selected=Set([1,cld(K,4),cld(K,2),cld(3K,4),K])
    n==20 && union!(selected,[120,2405,2406,3433])
    for i in indices
        ids=((i-1)*chunk+1):min(i*chunk,K)
        seconds=@elapsed atomic_write(path(i)) do io
            csv(io,"sample_id","seed","degree","tail_bound","norm_error","checked",
                "check_max_entry","check_tv",["p$l" for l in 0:n]...)
            for id in ids
                csv(io,sample!(buf,host,sites,coeff,id,id in selected)...)
            end
        end
        seal(path(i))
        @printf("worker=%d N=%d samples=%d-%d/%d seconds=%.3f\n",rank,n,first(ids),last(ids),K,seconds)
        flush(stdout)
    end
end
