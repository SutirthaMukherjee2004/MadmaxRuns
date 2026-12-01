boundary_end_bins(nfull::Integer, m::Integer) = vcat(1:2m, nfull-2m+1:nfull)

tested_bins(N::Integer, m::Integer) = m+1:N-m

function spike_fourier(F::SGFilter, nfull::Integer)
    J = boundary_end_bins(nfull, F.m); N = nfull - 2F.m
    D = zeros(ComplexF64, length(J), div(N, 2) + 1)
    Threads.@threads for a in eachindex(J)
        x = zeros(nfull); x[J[a]] = 1.0
        D[a, :] = rfft_cached(linear_residual(F, x))
    end
    return D
end

function boundary_responses(Dspk::AbstractMatrix, G::AbstractVector, keep::AbstractVector{Bool},
                            N::Integer, rows::AbstractRange = 1:N)
    nJ = size(Dspk, 1)
    H = zeros(length(rows), nJ)
    Threads.@threads for a in 1:nJ
        C = whitened_fourier(view(Dspk, a, :), G, keep)
        h = irfft_cached(C, N)
        H[:, a] = view(h, rows)
    end
    return H
end

struct BoundaryBasis
    s::Vector{Float64}
    V::Matrix{Float64}
    uncaptured::Vector{Float64}
    K::Int
    coef::Matrix{Float64}
    H::AbstractMatrix{Float64}
    sigmatest::Vector{Float64}
end

const BOUNDARY_RTOL = 1e-12
const BOUNDARY_SPAN_RTOL = 1e-10
const BOUNDARY_ALL = typemax(Int)
const BOUNDARY_FORM_V = 16

function boundary_span(H::AbstractMatrix)
    isempty(H) && return zeros(size(H, 1), 0)
    F = svd(H)
    return F.U[:, 1:count(>(BOUNDARY_SPAN_RTOL * F.S[1]), F.S)]
end

function boundary_patterns(H::AbstractMatrix, sigmaJ::AbstractVector, sigmatest::AbstractVector, kappa::Real; K::Integer = 6,
                           span::Union{Nothing,AbstractMatrix} = nothing)
    nJ = size(H, 2); a = sigmaJ ./ sqrt(kappa)
    Gm = zeros(nJ, nJ); blk = 512
    buf = zeros(min(blk, size(H, 1)), nJ)
    for r0 in 1:blk:size(H, 1)
        r = r0:min(r0 + blk - 1, size(H, 1)); B = view(buf, 1:length(r), :)
        B .= view(H, r, :) ./ view(sigmatest, r)
        BLAS.syrk!('U', 'T', 1.0, B, 1.0, Gm)
    end
    Gm .*= a .* a'
    E = eigen(Symmetric(Gm, :U))
    ord = sortperm(E.values; rev = true)
    lambda = max.(E.values[ord], 0.0); U = E.vectors[:, ord]
    s = sqrt.(lambda)
    tot = sum(abs2, s)
    unc = iszero(tot) ? zeros(length(s)) :
          [max(0.0, 1 - sum(abs2, s[1:k]) / tot) for k in eachindex(s)]
    if K == BOUNDARY_ALL && span !== nothing
        return BoundaryBasis(s, zeros(0, 0), unc, size(span, 2), zeros(0, 0), span, collect(Float64, sigmatest))
    end
    rank = isempty(lambda) || lambda[1] <= 0 ? 0 : count(>(BOUNDARY_RTOL * lambda[1]), lambda)
    K = min(K, rank)
    coef = (a .* U[:, 1:K]) ./ s[1:K]'
    V = K <= BOUNDARY_FORM_V ? (H * coef) ./ sigmatest : zeros(0, 0)
    return BoundaryBasis(s, V, unc, K, coef, H, collect(Float64, sigmatest))
end

function remove_boundary(z::AbstractVector, B::BoundaryBasis)
    B.K == 0 && return collect(z)
    isempty(B.V) || return z .- B.V * (B.V' * z)
    if isempty(B.coef)
        Y = B.H ./ B.sigmatest
        C = cholesky!(Symmetric(BLAS.syrk('U', 'T', 1.0, Y), :U))
        return z .- Y * (C \ (Y' * z))
    end
    c = B.coef * (B.coef' * (B.H' * (z ./ B.sigmatest)))
    return z .- (B.H * c) ./ B.sigmatest
end
