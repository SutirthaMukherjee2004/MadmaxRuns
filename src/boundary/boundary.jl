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
    V::Matrix{Float64}          # the K patterns v_k on the tested bins (formed only for K <= BOUNDARY_FORM_V)
    uncaptured::Vector{Float64}
    K::Int
    coef::Matrix{Float64}       # nJ x K: v_k = (H * coef[:, k]) ./ sigmatest
    H::AbstractMatrix{Float64}  # shared with the filter setup, not copied
    sigmatest::Vector{Float64}
end

# K = BOUNDARY_ALL removes the whole span of the end-bin responses. Its basis is taken from an exact SVD
# of H, once per filter setup (boundary_span); singular values below BOUNDARY_SPAN_RTOL * s_1 are round-off
# (for SG(4,64) the spectrum drops from ~1e-7 s_1 straight to ~1e-13 s_1). The Gram matrix used for the
# ordered patterns is accurate only to ~1e-8 s_1 and is used for K < all.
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
        # whole span: z ./ ... is projected on span(diag(1/sigmatest) * Q), Q orthonormal; the weights
        # sigma_J do not change a span. coef is empty to mark this mode, H holds Q.
        return BoundaryBasis(s, zeros(0, 0), unc, size(span, 2), zeros(0, 0), span, collect(Float64, sigmatest))
    end
    rank = isempty(lambda) || lambda[1] <= 0 ? 0 : count(>(BOUNDARY_RTOL * lambda[1]), lambda)
    K = min(K, rank)
    coef = (a .* U[:, 1:K]) ./ s[1:K]'
    V = K <= BOUNDARY_FORM_V ? (H * coef) ./ sigmatest : zeros(0, 0)
    return BoundaryBasis(s, V, unc, K, coef, H, collect(Float64, sigmatest))
end

# z - sum_k v_k (v_k' z). For large K the patterns are not formed: v_k' z = coef_k' H' (z ./ sigmatest).
function remove_boundary(z::AbstractVector, B::BoundaryBasis)
    B.K == 0 && return collect(z)
    isempty(B.V) || return z .- B.V * (B.V' * z)
    if isempty(B.coef)                      # whole span: least squares on Y = Q ./ sigmatest (well conditioned)
        Y = B.H ./ B.sigmatest
        C = cholesky!(Symmetric(BLAS.syrk('U', 'T', 1.0, Y), :U))
        return z .- Y * (C \ (Y' * z))
    end
    c = B.coef * (B.coef' * (B.H' * (z ./ B.sigmatest)))
    return z .- (B.H * c) ./ B.sigmatest
end
