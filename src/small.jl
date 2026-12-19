# Exact N=8 dynamics (manuscript Figs. 2-4 and 7-9), the paper tables from the exact run
# and the domain-wall representatives of the Neel state.
include("io.jl")
include("controls.jl")
include("tex.jl")
include("walls.jl")

function covariances(rng,d)
    X = randn(rng,ComplexF64,d,last(KS))
    foreach(normalize!,eachcol(X))
    map(KS) do k
        A = view(X,:,1:k)
        A*A'/k
    end
end

# Uniform trapezoid rule. At T=0 use the continuous right limit.
function running(y)
    a = copy(y)
    for i in 2:size(y,1)
        @views a[i,:] .= ((i-2).*a[i-1,:] .+ (y[i-1,:].+y[i,:])./2)./(i-1)
    end
    a
end

function small()
    BLAS.set_num_threads(1)
    labels = count_ones.(0:255)
    ids = [findall(==(m),labels) for m in 0:8]
    d = length.(ids)
    A = Float64.(labels' .== 0:8)
    H = Matrix(Diagonal([diagonal(x,8,H0,1.0) for x in 0:255]))
    for x in 0:255, j in 0:7
        H[x+1,(x ⊻ (1<<j))+1] = G
    end
    scaling(H,ids)
    E,V = eigen(Symmetric(H))
    @assert minimum(diff(E)) > 1e-11
    B = zeros(256,5)
    B[1,1] = B[end,2] = B[86,3] = 1
    B[[1,256],4] .= 1/sqrt(2)
    B[ids[2],5] .= 1/sqrt(8)
    weights = A*abs2.(B)
    R = A*abs2.(V)
    omega = R*abs2.(V'*B)
    limit = (R*R' ./ d')*weights
    # Averages over [0,T] from the energy-basis phases, (1-exp(-iwT))/(iwT), with no time step.
    T = 100.0
    w = E .- E'
    phases = cis.(-w.*(T/2)) .* sinc.(w.*(T/(2π)))
    P = [V[g,:]'*V[g,:] for g in ids]
    c = V'*B
    S_T = [real(sum(phases.*P[l].*P[m]))/d[m] for l in 1:9, m in 1:9]
    p_T = [real(sum(phases.*P[l].*(c[:,k]*c[:,k]'))) for l in 1:9, k in 1:5]
    s_T = S_T*weights
    foreach(probcheck,eachcol(p_T))
    foreach(probcheck,eachcol(s_T))
    rng = Xoshiro(HAAR_SEED)
    C = [covariances(rng,m) for m in d]
    times = collect(0:0.01:100)
    sample = 1:10:length(times)
    p = zeros(length(times),9,5)
    s = similar(p)
    errors = zeros(length(sample),6)
    transitions = zeros(length(sample),9,9,4)
    μ = collect(-1:0.25:1)
    signals = zeros(length(sample),5,5)
    Vc = complex.(V)
    Threads.@threads for i in eachindex(times)
        U = (Vc .* transpose(cis.(-times[i].*E))) * Vc'
        S = (A*abs2.(U)*A') ./ d'
        exact = A*abs2.(U*B)
        pred = S*weights
        @assert maximum(abs,sum(S,dims=1).-1)<1e-10
        p[i,:,:] = exact
        s[i,:,:] = pred
        (i-1)%10 == 0 || continue
        r = (i-1)÷10+1
        transitions[r,:,:,1] = S
        if i in (1,101,701)
            @assert maximum(abs,exact-A*abs2.(exp(-im*times[i]*H)*B)) < 1e-10
        end
        # Only GHZ spans multiple input sectors.
        pinched = copy(exact)
        pinched[:,4] = (exact[:,1]+exact[:,2])/2
        intra = μ'*(pinched-pred)
        inter = μ'*(exact-pinched)
        signals[r,:,:] = hcat(vec(μ'*exact),vec(μ'*pred),vec(μ'*pred+intra+inter),vec(intra),vec(inter))
        for j in eachindex(KS)
            est = similar(S)
            for m in eachindex(ids)
                block = U[:,ids[m]]
                est[:,m] = A*vec(real.(sum((block*C[m][j]).*conj.(block),dims=2)))
            end
            @assert maximum(abs,sum(est,dims=1).-1)<1e-10
            transitions[r,:,:,j+1] = est
            errors[r,j] = norm(est-S)/norm(S)
            errors[r,j+3] = sum(abs,est[:,2]-S[:,2])/2
        end
    end
    @assert maximum(abs,errors[1,:])<1e-10
    @assert maximum(abs,signals[:,:,1]-signals[:,:,3])<1e-10
    save("haar","t,F_100,F_1000,F_10000,TV_100,TV_1000,TV_10000",hcat(times[sample],errors))
    for (j,key) in enumerate(("exact",KS...)), m in 0:8
        save("S_$(key)_m$m","t,p0,p1,p2,p3,p4,p5,p6,p7,p8",
             hcat(times[sample],transitions[:,:,m+1,j]))
    end
    save("equilibrium","ell,neel,ghz,w",hcat(0:8,omega[:,3:5]))
    for (j,state) in enumerate(STATES)
        save(state,"t,exact,stochastic,corrected,intra,inter",hcat(times[sample],signals[:,j,:]))
        j<=2 && continue
        tv = sum(abs,p[:,:,j]-s[:,:,j],dims=2)/2
        distance(y) = sum(abs,running(y).-omega[:,j]',dims=2)/2
        a,b = running(tv),distance(s[:,:,j])
        bound = (69/70,0.5,7/8)[j-2]
        plateau = sum(abs,limit[:,j]-omega[:,j])/2
        @assert maximum(a)<=bound+1e-10
        # Largest change of each diagnostic when the step is doubled from 0.01 to 0.02.
        step = (maximum(abs,a[1:2:end,:]-running(tv[1:2:end,:])),
                maximum(abs,b[1:2:end,:]-distance(s[1:2:end,:,j])))
        @assert step[1]<6e-4 && step[2]<4e-4
        # Distance between the averaged distributions; the trapezoid rule must agree.
        means = sum(abs,p_T[:,j]-s_T[:,j])/2
        @assert times[end]==T && abs(means-sum(abs,running(p[:,:,j])[end,:]-running(s[:,:,j])[end,:])/2)<1e-5
        @assert abs(b[end]-sum(abs,s_T[:,j]-omega[:,j])/2)<1e-5
        save("average_$state","T,mean_TV,TV_mean",hcat(times,a,b))
        save("limit_$state","bound,plateau,T,mean_TV_T,TV_of_means_T,TV_mean_T,step_change_mean_TV,step_change_TV_mean",
             [bound plateau T a[end] means b[end] step...])
        header = join(["t";["$(v)$m" for v in ("p","s") for m in 0:8]],",")
        for (part,rows) in enumerate(Iterators.partition(eachindex(times),1001))
            name = @sprintf("readout_%s_%02d",state,part)
            save(name,header,hcat(times[rows],p[rows,:,j],s[rows,:,j]))
        end
    end
end
small()
controls(ARGS[1])
domain_walls(ARGS[1])
