# Independent CPU tests, no external packages or NVIDIA driver required.
using Test
ENV["USE_MKL"]="0"
ENV["BACKEND"]="cpu"
module Exact
include("exact.jl")
end
module MonteCarlo
include("mc.jl")
end
using LinearAlgebra
BLAS.set_num_threads(2)

@testset "Reflection against a full-space eigensystem" begin
    n=6
    for (h,edge) in ((Exact.H0,1.0),(0.0,0.0),(2/n,1.0))
        data=map(s->Exact.solve_sector(n,s,h,edge),(1,-1))
        r=Exact.measure(n,data,nothing)
        D=1<<n
        labels=count_ones.(0:D-1)
        H=zeros(D,D)
        for x in 0:D-1
            z=[isodd(x>>i) ? 1 : -1 for i in 0:n-1]
            H[x+1,x+1]=dot(z[1:end-1],z[2:end])+h*sum(z)-edge*(z[1]+z[end])
            for i in 0:n-1
                H[x+1,(x ⊻ (1<<i))+1]=Exact.G
            end
        end
        E,U=eigen(Symmetric(H))
        ix=findall(==(1),labels)
        for (s,rho) in ((3,ones(n,n)/n),(6,Matrix(I,n,n)/n),(7,(I+reverse(Matrix(I,n,n),dims=1))/n))
            x=U[ix,:]'*rho*U[ix,:]
            groups=cumsum(vcat(1,diff(E).>r.tol))
            x .*= groups .== groups'
            y=diag(U*x*U')
            p=[sum(y[labels.==i]) for i in 0:n]
            @test p≈r.p[:,s] atol=1e-10
        end
    end
end
@testset "Chebyshev propagation and seeded inputs" begin
    for n in (6,8)
        x=MonteCarlo.workspace(n)
        sites=findall(i->count_ones(i-1)==n÷2,1:(1<<n))
        f()=MonteCarlo.sample!(x,zeros(ComplexF64,1<<n),sites,zeros(ComplexF64,length(sites)),1,true)
        a=f()
        @test a==f()
        @test a[4]<1e-13 && a[5]<1e-10 && a[8]<1e-10
    end
end
