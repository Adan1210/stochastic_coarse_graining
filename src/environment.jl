# Check the Julia environment and record it (versions, BLAS, GPUs) for the gallery.
using Pkg, InteractiveUtils
VERSION >= v"1.12" || error("Use Julia 1.12 or newer")
Pkg.instantiate()
dest = ARGS[1]
gpu = get(ENV,"BACKEND","cuda") == "cuda"
mkl = get(ENV,"USE_MKL","1") == "1"
mkl && @eval using MKL
using LinearAlgebra
BLAS.BlasInt == Int64 || error("A 64-bit BLAS integer interface is required")
gpu && @eval using CUDA
open(dest,"w") do io
    println(io,"mode=",get(ENV,"SCG_MODE","full")," backend=",gpu ? "cuda" : "cpu"," BLAS=",mkl ? "MKL" : "OpenBLAS")
    versioninfo(io)
    println(io,"\nBLAS: ",BLAS.get_config())
    println(io)
    Pkg.status(; io)
    if gpu
        CUDA.functional(true) || error("Check the NVIDIA driver and CUDA.jl runtime")
        println(io)
        CUDA.versioninfo(io)
    end
end
print(read(dest,String))
