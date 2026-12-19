using LinearAlgebra, Random, SHA, Printf, Statistics
const G = (5 + sqrt(5.0))/8
const H0 = (1 + sqrt(5.0))/4
const SEED = 1234            # Monte Carlo trajectory i uses Xoshiro(SEED + i)
const HAAR_SEED = 27112026   # nested Haar ensembles at N=8 (Figs. 7 and 8)
const REPLICA_SEED = 27112027  # 256 independent Haar replicas at N=8, t=1
const CHEB_TOL = 1e-13       # bound on the omitted Chebyshev tail

# Every size and sample count of the study. SCG_MODE=smoke runs a quick check.
const MODE = get(ENV,"SCG_MODE","full")
const SMOKE = MODE == "smoke"
const EXACT_SIZES = SMOKE ? (6,8) : (6,8,10,12,14,16)   # parity-block diagonalization
const CONTROL_SIZES = SMOKE ? (6,) : (6,8,10,12,14)     # field sweeps and integrable control
const MC_SIZES = SMOKE ? (6,8) : (16,18,20,22)          # Chebyshev trajectories on the GPUs
const MC_SAMPLES = SMOKE ? 32 : 8192
const MC_CHUNK = SMOKE ? 4 : 16
const PAPER_N = SMOKE ? 8 : 20                          # Monte Carlo size of Figs. 10 and 11

function diagonal(x, n, h, edge)
    walls = count_ones((x ⊻ (x >> 1)) & ((1 << (n-1))-1))
    ends = 2*((x & 1) + (x >> (n-1))) - 2
    n-1 - 2walls + h*(2count_ones(x)-n) - edge*ends
end

function atomic_write(body, path)
    mkpath(dirname(path))
    mktemp(dirname(path)) do tmp, io
        body(io)
        close(io)
        mv(tmp, path; force=true)
    end
end
csv(io, values...) = println(io, join(values, ','))
digest(path) = open(io -> bytes2hex(sha256(io)), path)
function seal(path)
    atomic_write(path*".sha256") do f
        println(f, digest(path))
    end
end
function complete(path)
    isfile(path) && isfile(path*".sha256") && strip(read(path*".sha256",String)) == digest(path)
end
function probcheck(p)
    @assert all(isfinite,p) && minimum(p) >= -1e-10 && abs(sum(p)-1)<1e-9
end
