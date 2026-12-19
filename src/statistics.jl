# Shared by the paper and the extended finite-size run.
function pair_statistics(rows,n,dest,texdir)
    k = size(rows,1)
    @assert iseven(k) && k>=4 && size(rows,2)==n+9
    @assert rows[:,1]==1:k && rows[:,2]==(SEED+1):(SEED+k)
    @assert all(x->0<=x<CHEB_TOL,rows[:,4])
    @assert all(x->0<=x<1e-9,rows[:,5])
    @assert all(==(1),rows[[1,cld(k,4),cld(k,2),cld(3k,4),k],6])
    @assert all(x->0<=x<1e-9,rows[rows[:,6].==1,7:8])
    P = rows[:,9:end]
    foreach(probcheck,eachrow(P))
    pairs = (P[1:2:end,:]+P[2:2:end,:])/2
    ref = mean(P,dims=1)
    tv = vec(sum(abs,pairs.-ref,dims=2))/2
    mid = median(tv)
    distances = abs.(tv.-mid)
    chosen = findfirst(<=(minimum(distances)+4eps(mid)),distances)
    sd = std(pairs,dims=1)
    n==PAPER_N && benchmark_tex(texdir,rows,chosen,tv,sd)
    d = binomial(n,n÷2)
    plugin = sqrt.(ref.*(1 .- ref)/(2(d+1)))
    uniform = fill(1/sqrt(8(d+1)),1,n+1)
    selected = pairs[chosen:chosen,:]
    save("column","ell,reference,selected_pair,residual,empirical_rmse,plugin,uniform",
         hcat(0:n,vcat(ref,selected,selected-ref,sd,plugin,uniform)');dest)
    save("pairs","pair_id,first_id,second_id,tv",hcat(1:k÷2,1:2:k,2:2:k,tv);dest)
    (;chosen,mid,tv,sd)
end
