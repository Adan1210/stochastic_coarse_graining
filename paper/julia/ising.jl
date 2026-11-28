# Matrix-free central-sector Monte Carlo for the open Ising chain.



using LinearAlgebra
using Random
using Printf
using KrylovKit
using Base.Threads

const MIN_PARALLEL_CHUNK = 1 << 14

# Thread scheduling
function validate_worker_count(workers::Int)
    1 <= workers <= nthreads() || throw(ArgumentError(
        "workers must be between 1 and Threads.nthreads()=$(nthreads()). " *
        "Start Julia with --threads=X to enable X threads."
    ))
    return workers
end

@inline function chunk_bounds(n::Int, worker::Int, workers::Int)
    first = fld((worker - 1) * n, workers) + 1
    last = fld(worker * n, workers)
    return first, last
end

@inline function effective_worker_count(
    n::Int,
    requested::Int;
    min_chunk::Int = MIN_PARALLEL_CHUNK,
)
    n <= 0 && return 1
    return min(requested, max(1, cld(n, min_chunk)), n)
end

# Index reductions by worker, independently of the Julia thread pool.

function run_workers(f::F, workers::Int) where {F}
    if workers == 1
        f(1)
        return nothing
    end

    @sync begin
        for worker in 1:workers
            Threads.@spawn f(worker)
        end
    end
    return nothing
end

# Open-chain Hamiltonian
# H = g sum_i sigma_x(i)
#   + h sum_{i=2}^{N-1} sigma_z(i)
#   + J sum_{i=1}^{N-1} sigma_z(i)sigma_z(i+1)
#   + (h-J)[sigma_z(1)+sigma_z(N)]
struct IsingMap{T<:AbstractFloat}
    N::Int
    g::T
    diag::Vector{T}
    flipmasks::Vector{Int}
    sectors::Vector{UInt8}
    workers::Int
end

function build_ising_map(
    N::Int;
    J::Real = 1.0,
    g::Real = (5 + sqrt(5)) / 8,
    h::Real = (1 + sqrt(5)) / 4,
    workers::Int = nthreads(),
)
    2 <= N <= 62 || throw(ArgumentError("Use 2 <= N <= 62."))
    validate_worker_count(workers)

    T = promote_type(typeof(float(J)), typeof(float(g)), typeof(float(h)))
    J_T, g_T, h_T = T(J), T(g), T(h)
    D = Int(1) << N
    diag = Vector{T}(undef, D)
    sectors = Vector{UInt8}(undef, D)
    flipmasks = [Int(1) << (i - 1) for i in 1:N]
    adjacent_mask = (Int(1) << (N - 1)) - 1
    active_workers = effective_worker_count(D, workers)

    run_workers(active_workers) do worker
        first, last = chunk_bounds(D, worker, active_workers)
        @inbounds for idx in first:last
            s = idx - 1
            nup = count_ones(UInt(s))
            ndomain = count_ones(UInt((s ⊻ (s >> 1)) & adjacent_mask))

            z1 = isodd(s) ? 1 : -1
            zN = ((s >> (N - 1)) & 1) == 1 ? 1 : -1
            sumz = 2 * nup - N
            sumzz = (N - 1) - 2 * ndomain

            diag[idx] = h_T * sumz + J_T * sumzz - J_T * (z1 + zN)
            sectors[idx] = UInt8(nup)
        end
    end

    return IsingMap{T}(N, g_T, diag, flipmasks, sectors, workers)
end

function apply_H_range!(
    y::AbstractVector,
    x::AbstractVector,
    diag::AbstractVector,
    flipmasks::AbstractVector{Int},
    g,
    first::Int,
    last::Int,
)
    @inbounds for idx in first:last
        s = idx - 1
        acc = diag[idx] * x[idx]
        for mask in flipmasks
            acc += g * x[(s ⊻ mask) + 1]
        end
        y[idx] = acc
    end
    return nothing
end

# Apply y = Hx without storing the matrix.
function apply_H!(y::AbstractVector, H::IsingMap, x::AbstractVector)
    length(y) == length(x) == length(H.diag) || throw(DimensionMismatch(
        "Incompatible dimensions in apply_H!."
    ))
    Base.mightalias(y, x) && throw(ArgumentError(
        "Input and output must have disjoint storage."
    ))

    D = length(x)
    active_workers = effective_worker_count(D, H.workers)
    diag, flipmasks, g = H.diag, H.flipmasks, H.g

    run_workers(active_workers) do worker
        first, last = chunk_bounds(D, worker, active_workers)
        apply_H_range!(y, x, diag, flipmasks, g, first, last)
    end
    return y
end

# KrylovKit uses an out-of-place matrix action for callable objects.
function (H::IsingMap)(x::AbstractVector)
    y = similar(x)
    return apply_H!(y, H, x)
end

# Computational basis with m up spins
# Gosper's iteration visits each configuration in the sector once.
function sector_basis(N::Int, m::Int)
    0 <= m <= N <= 62 || throw(ArgumentError(
        "Require 0 <= m <= N <= 62."
    ))

    d = Int(binomial(N, m))
    basis = Vector{UInt64}(undef, d)
    if m == 0
        basis[1] = 0
        return basis
    end

    state = (UInt64(1) << m) - UInt64(1)
    @inbounds for k in 1:d
        basis[k] = state
        k == d && break

        smallest = state & (-state)
        ripple = state + smallest
        state = ripple | (((state ⊻ ripple) >> 2) ÷ smallest)
    end
    return basis
end

# Complex Haar state in the range of F_m
function haar_sector_state!(
    psi::AbstractVector{CT},
    coeff::AbstractVector{CT},
    rng::AbstractRNG,
    basis::AbstractVector{<:Unsigned};
    clear::Bool = true,
) where {CT<:Complex}
    length(coeff) == length(basis) || throw(DimensionMismatch(
        "Coefficients and basis must have equal lengths."
    ))
    clear && fill!(psi, zero(CT))

    randn!(rng, coeff)
    invnorm = inv(norm(coeff))
    @inbounds for a in eachindex(basis, coeff)
        psi[Int(basis[a]) + 1] = coeff[a] * invnorm
    end
    return psi
end
# p_l = sum_{s: n_up(s)=l} |psi_s|^2
function magnetization_probabilities!(
    p::AbstractVector,
    psi::AbstractVector,
    sectors::AbstractVector{UInt8};
    workers::Int = 1,
    scratch = nothing,
)
    length(psi) == length(sectors) || throw(DimensionMismatch(
        "State and sector labels must have equal lengths."
    ))
    validate_worker_count(workers)

    active_workers = effective_worker_count(length(psi), workers)
    RT = typeof(real(zero(eltype(psi))))
    local_p = if scratch === nothing
        zeros(RT, length(p), active_workers)
    else
        size(scratch, 1) == length(p) && size(scratch, 2) >= active_workers ||
            throw(DimensionMismatch("Incompatible workspace for sector probabilities."))
        fill!(scratch, zero(eltype(scratch)))
        scratch
    end

    run_workers(active_workers) do worker
        first, last = chunk_bounds(length(psi), worker, active_workers)
        @inbounds for idx in first:last
            ell = Int(sectors[idx]) + 1
            local_p[ell, worker] += abs2(psi[idx])
        end
    end

    fill!(p, zero(eltype(p)))
    @inbounds for worker in 1:active_workers
        for ell in eachindex(p)
            p[ell] += local_p[ell, worker]
        end
    end
    return p
end

function magnetization_probabilities!(
    p::AbstractVector,
    psi::AbstractVector,
    H::IsingMap;
    workers::Int = H.workers,
    scratch = nothing,
)
    length(p) == H.N + 1 || throw(DimensionMismatch(
        "Expected N+1 probabilities."
    ))
    return magnetization_probabilities!(
        p,
        psi,
        H.sectors;
        workers = workers,
        scratch = scratch,
    )
end

function magnetization_probabilities(
    psi::AbstractVector,
    H::IsingMap;
    workers::Int = H.workers,
)
    RT = typeof(real(zero(eltype(psi))))
    p = zeros(RT, H.N + 1)
    return magnetization_probabilities!(p, psi, H; workers = workers)
end

# Propagate with the Hermitian Lanczos method.
function evolve_state(
    H::IsingMap,
    psi0::AbstractVector,
    t::Real;
    krylovdim::Int = 30,
    tol::Real = 1e-9,
    maxiter::Int = 100,
    strict_convergence::Bool = true,
)
    length(psi0) == length(H.diag) || throw(DimensionMismatch(
        "Initial state must have length 2^N."
    ))
    isfinite(t) || throw(ArgumentError("Time must be finite."))
    krylovdim >= 2 || throw(ArgumentError("Use krylovdim >= 2."))
    tol > 0 || throw(ArgumentError("Tolerance must be positive."))
    maxiter >= 1 || throw(ArgumentError("Use maxiter >= 1."))

    psit, info = exponentiate(
        H,
        -im * t,
        psi0;
        ishermitian = true,
        krylovdim = krylovdim,
        tol = tol,
        maxiter = maxiter,
        eager = false,
    )

    if info.converged != 1
        message = @sprintf(
            "Krylov iteration did not converge: normres=%.6e, numops=%d, numiter=%d.",
            info.normres,
            info.numops,
            info.numiter,
        )
        strict_convergence ? throw(ErrorException(message)) : @warn(message)
    end
    return psit, info
end

