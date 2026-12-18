# The XOR pattern flips each spin without storing the Hamiltonian.
function cheb_kernel!(prev,cur,result,diag,n,scale,c)
    i = (blockIdx().x-1)*blockDim().x+threadIdx().x
    if i<=length(cur)
        step_at!(i,prev,cur,result,diag,n,scale,c)
    end
    return nothing
end
function step!(prev::CuArray,cur,result,diag,n,scale,c)
    @cuda threads=256 blocks=cld(length(cur),256) cheb_kernel!(prev,cur,result,diag,n,scale,c)
end

# Private, strided partial histograms avoid contended atomics. Only N+1 totals
# cross the PCIe link. The CPU and GPU use the same increasing bit-string order.
function histogram!(partial,y)
    i=(blockIdx().x-1)*blockDim().x+threadIdx().x
    stride=size(partial,1)
    if i<=stride
        for j in i:stride:length(y)
            @inbounds partial[i,count_ones(j-1)+1]+=abs2(y[j])
        end
    end
    return nothing
end
function readout(y::CuArray,n)
    lanes=min(16384,length(y))
    partial=CUDA.zeros(Float64,lanes,n+1)
    @cuda threads=256 blocks=cld(lanes,256) histogram!(partial,y)
    vec(Array(sum(partial,dims=1)))
end
