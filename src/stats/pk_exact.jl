function Eq_exact(gamma::AbstractVector, q::Integer, t::Real; M::Integer = 200_000,
                  rng::AbstractRNG = Random.default_rng())
    R = correlation_matrix(gamma, q); W = inv(R) - I
    d = det(R)^-0.5
    w = zeros(q + 2); g = zeros(q)
    s = 0.0; s2 = 0.0
    for _ in 1:M
        Y = chisq_tail_quantile(q, t, rand(rng))
        randn!(rng, g); g .= abs.(g); g ./= norm(g)
        w[1] = -abs(randn(rng)); w[end] = -abs(randn(rng))
        @views w[2:q+1] .= sqrt(Y) .* g
        x = exp(-0.5 * dot(w, W * w))
        s += x; s2 += x^2
    end
    m = s / M
    return d * m, d * sqrt(max(s2 / M - m^2, 0.0) / M)
end

# E_q without the cumulant expansion of App. G, as a deterministic integral. For the run event of
# Eq. (G.4) (bins 2..q+1 positive with sum of squares >= t, bins 1 and q+2 negative),
#     E_q(t) = det(R)^(-1/2) < exp(-x' W x / 2) >_iid,   W = R^-1 - I,
# with x drawn i.i.d. under the event: v = r u, r^2 ~ chi2_q | r^2 >= t, u uniform on the positive orthant
# of the sphere, end bins -|N(0,1)|. The end bins are integrated in closed form (bivariate normal
# orthant), the radius by 64-point Gauss-Legendre quadrature in w = r^2, and the direction is averaged over
# a fixed set of `ndir` directions (fixed seed, so the result is a deterministic function of gamma, q, t).
# Used where the second-order form is undefined (long runs, strong mode removal); agrees with the
# second-order form and with brute-force sampling to ~1 % where both are defined.
const GL64 = let n = 64
    b = [k / sqrt(4k^2 - 1) for k in 1:n-1]
    E = eigen(SymTridiagonal(zeros(n), b))
    (E.values, 2 .* E.vectors[1, :] .^ 2)
end

struct EqIntegralData
    q::Int
    detfac::Float64
    A::Vector{Float64}
    B1::Vector{Float64}
    B2::Vector{Float64}
    P::Matrix{Float64}
end
function EqIntegralData(gamma::AbstractVector, q::Integer; ndir::Integer = 1024, seed::Integer = 20261130)
    R = correlation_matrix(gamma, q); W = inv(R) - I
    Wvv = W[2:q+1, 2:q+1]; b = W[1, 2:q+1]; c = W[q+2, 2:q+1]
    rng = Xoshiro(seed + q)
    A = zeros(ndir); B1 = zeros(ndir); B2 = zeros(ndir); g = zeros(q)
    for i in 1:ndir
        randn!(rng, g); g .= abs.(g); g ./= norm(g)
        A[i] = dot(g, Wvv * g); B1[i] = dot(g, b); B2[i] = dot(g, c)
    end
    P = Matrix{Float64}(I, 2, 2) + [W[1, 1] W[1, q+2]; W[q+2, 1] W[q+2, q+2]]
    return EqIntegralData(q, det(R)^-0.5, A, B1, B2, P)
end

function Eq_integral(d::EqIntegralData, t::Real)
    q = d.q; P = d.P
    isposdef(Symmetric(P)) || return 0.0
    Pi = inv(P); sdet = sqrt(det(P))
    s1, s2 = sqrt(Pi[1, 1]), sqrt(Pi[2, 2]); rho = clamp(Pi[1, 2] / (s1 * s2), -1.0, 1.0)
    wmax = max(t, q - 2.0) + 40 + 8sqrt(q + t)
    lognorm = (q / 2) * log(2.0) + loggamma(q / 2) + log_gamma_q(q / 2, t / 2)
    acc = 0.0
    for (x, wgt) in zip(GL64...)
        w = t + (wmax - t) * (x + 1) / 2; r = sqrt(w)
        base = (q / 2 - 1) * log(w) - w / 2 - lognorm + log((wmax - t) / 2 * wgt)
        sdir = 0.0
        @inbounds for i in eachindex(d.A)
            beta1 = r * d.B1[i]; beta2 = r * d.B2[i]
            mu1 = Pi[1, 1] * beta1 + Pi[1, 2] * beta2; mu2 = Pi[2, 1] * beta1 + Pi[2, 2] * beta2
            sdir += exp(-w * d.A[i] / 2 + (beta1 * mu1 + beta2 * mu2) / 2) * Phi2(mu1 / s1, mu2 / s2, rho)
        end
        acc += exp(base) * sdir / length(d.A)
    end
    return d.detfac * 4 / sdet * acc
end

# Order 3 of P_K: the second-order E_q where it is defined, the integral E_q where it is not. The integral
# values are tabulated once per model on a grid in t (step EQX_DT) for every (q, t) where the second-order
# form fails, and interpolated linearly in t.
const EQX_DT = 0.5
const EQX_TMAX = 160.0
struct EqIntegralTable
    t::Vector{Float64}
    E::Matrix{Float64}          # NaN where the second-order form is defined
end
# A (q, t) whose total weight N_g pi0_q(t) is below EQX_WEIGHT changes P_K by less than that and gets E_q = 0
# (the value App. G assigns to undefined long runs) without evaluating the integral.
const EQX_WEIGHT = 1e-9
function EqIntegralTable(gamma::AbstractVector, eq::AbstractVector, Ng::Integer)
    tg = collect(0.0:EQX_DT:EQX_TMAX); qmax = length(eq)
    bad = falses(qmax, length(tg))
    for q in 1:qmax, k in eachindex(tg)
        E = Eq_second(eq[q], tg[k])
        bad[q, k] = !(isfinite(E) && E > 0)
    end
    # also the grid neighbours of a failure, so that every t inside a failing interval is bracketed
    need = copy(bad)
    for q in 1:qmax, k in eachindex(tg)
        bad[q, k] && (need[q, max(1, k - 1)] = true; need[q, min(end, k + 1)] = true)
    end
    E = fill(NaN, qmax, length(tg))
    for q in 1:qmax, k in eachindex(tg)
        if need[q, k] && log(Ng) - (q + 2) * log(2.0) + logPsibar(q, max(tg[k], 1e-9)) < log(EQX_WEIGHT)
            E[q, k] = 0.0; need[q, k] = false
        end
    end
    qs = [q for q in 1:qmax if any(view(need, q, :))]
    data = Dict(q => EqIntegralData(gamma, q) for q in qs)
    idx = [(q, k) for q in qs for k in eachindex(tg) if need[q, k]]
    Threads.@threads for j in eachindex(idx)
        q, k = idx[j]
        E[q, k] = Eq_integral(data[q], tg[k])
    end
    return EqIntegralTable(tg, E)
end
function Eq_third(d::EqData, tab::EqIntegralTable, gamma::AbstractVector, t::Real)
    E = Eq_second(d, t)
    isfinite(E) && E > 0 && return E
    k = clamp(searchsortedlast(tab.t, t), 1, length(tab.t) - 1)
    e0, e1 = tab.E[d.q, k], tab.E[d.q, k+1]
    (isnan(e0) || isnan(e1) || t > last(tab.t)) && return Eq_integral(EqIntegralData(gamma, d.q), t)
    a = (t - tab.t[k]) / (tab.t[k+1] - tab.t[k])
    return (1 - a) * e0 + a * e1
end
