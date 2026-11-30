@testset "boundary term: SVD and removal" begin
    cfg = PipelineConfig(n = 4, m = 64, tau = 1e-6)
    S = filter_setup(cfg; with_pk = false)
    sigma = fill(3.0, S.N)
    a = 5; x = zeros(S.nfull); x[S.J[a]] = 3.0
    c = whiten(linear_residual(S.F, x), S.G, S.keep, sigma)
    col = c[S.rows] ./ sqrt(S.kappa)
    B = boundary_patterns(S.H, fill(3.0, length(S.J)), sigma[S.rows], S.kappa; K = 6)
    Mt = S.H .* (3.0 / sqrt(S.kappa)) ./ 3.0
    @test isapprox(Mt[:, a], col)
    @test isapprox(B.V' * B.V, I(6); atol = 1e-8)
    @test issorted(B.s; rev = true)
    @test B.uncaptured[6] < 1e-5
    xs = 3.0 .* randn(Xoshiro(21), S.nfull)
    z = whiten(linear_residual(S.F, xs), S.G, S.keep, sigma)[S.rows] ./ sqrt(S.kappa)
    zp = remove_boundary(z, B)
    @test squares_T(zp) < squares_T(z)
    @test maximum(abs, B.V' * zp) < 1e-10
end

@testset "boundary term: K = all removes the whole end-bin span" begin
    cfg = PipelineConfig(n = 4, m = 64, tau = 1e-7, nboundary = BOUNDARY_ALL)
    S = filter_setup(cfg; with_pk = false)
    sigma = 2.0 .+ rand(Xoshiro(3), S.N)
    sJ = 2.0 .+ rand(Xoshiro(4), length(S.J))
    B = boundary_patterns(S.H, sJ, sigma[S.rows], S.kappa; K = BOUNDARY_ALL, span = S.Hspan)
    @test 6 < B.K <= length(S.J) && isempty(B.V) && size(S.Hspan, 2) == B.K
    zfor(x) = whiten(linear_residual(S.F, x), S.G, S.keep, sigma)[S.rows] ./ sqrt(S.kappa)
    x = 2.0 .* randn(Xoshiro(5), S.nfull)
    xd = copy(x); xd[S.J] .+= 1e3 .* randn(Xoshiro(6), length(S.J))   # a 1000-sigma error in every end bin
    z0 = remove_boundary(zfor(x), B); z1 = remove_boundary(zfor(xd), B)
    @test maximum(abs, z1 .- z0) < 1e-6                                # removed to round-off
    @test maximum(abs, zfor(xd) .- zfor(x)) > 10                       # without removal it would dominate
    # K = 6 through the same code path keeps formed, orthonormal patterns
    B6 = boundary_patterns(S.H, sJ, sigma[S.rows], S.kappa; K = 6)
    @test B6.K == 6 && isapprox(B6.V' * B6.V, I(6); atol = 1e-8)
end

@testset "SG edge rule and c4" begin
    for kind in (:SG, :SGW)
        F = SGFilter(4, 32; kind)
        nf = 400; c = MadmaxRuns.WSGCache(F, nf)
        t = collect(1:nf) ./ nf
        p = 3 .+ 2t .- 5t .^ 2 .+ 7t .^ 3 .- 4t .^ 4          # degree n = 4
        wt = 0.5 .+ rand(Xoshiro(7), nf)
        @test maximum(abs, smooth_full(c, p, wt) .- p) < 1e-10
        # the end values continue the first and last window polynomial without a jump
        x = p .+ 0.01 .* randn(Xoshiro(8), nf)
        s = smooth_full(c, x, wt)
        @test length(s) == nf && abs(s[32] - s[33]) < 0.05 && abs(s[end-32] - s[end-31]) < 0.05
    end
    @test isapprox(MadmaxRuns.c4(93), 0.9973155; atol = 1e-7)   # 1 - 1/(4n) - 7/(32n^2), n = 94
    x = 1.0 .+ randn(Xoshiro(9), 96 * 50)
    s_plain = window_fit(x, 96, ones(length(x)))[3]; s_c4 = window_fit(x, 96, ones(length(x)); c4corr = true)[3]
    @test isapprox(s_c4 ./ s_plain, fill(1 / MadmaxRuns.c4(93), 50))
end
