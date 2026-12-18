# GPU worker: one process per visible device, taking 16-sample chunks round-robin.
include("mc.jl")
run,rank,jobs = ARGS[1],parse(Int,ARGS[2]),parse(Int,ARGS[3])
BLAS.set_num_threads(1)
if GPU
    CUDA.functional(true) || error("CUDA unavailable")
    CUDA.allowscalar(false)
    CUDA.device!(0)   # Each worker sees one device through CUDA_VISIBLE_DEVICES.
    println("worker=$rank ",CUDA.name(CUDA.device())," visible=",get(ENV,"CUDA_VISIBLE_DEVICES",""))
end
# Validate this worker against a dense six-spin exponential, also when resuming.
probe = sample!(workspace(6),zeros(ComplexF64,64),findall(i->count_ones(i-1)==3,1:64),
                zeros(ComplexF64,20),rank,true)
println("worker=$rank passed dense check. TV versus two half steps = ",probe[8])
flush(stdout)
for n in MC_SIZES
    chunks(joinpath(run,"mc","N$n"),n,MC_SAMPLES,rank,jobs,MC_CHUNK)
    GC.gc()
end
