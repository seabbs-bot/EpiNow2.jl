@testitem "Model helpers" setup = [TestSetup] begin
    # HSGP basis
    basis = EpiNow2.hsgp_basis(5, 1.5, 30)
    @test size(basis) == (30, 5)

    # HSGP coefficients
    spd = EpiNow2.hsgp_coefficients(5, 1.5, 0.1, 0.5, matern, 1.5)
    @test length(spd) == 5
    @test all(isfinite.(spd))

    # NegativeBinomial2
    nb = EpiNow2.NegativeBinomial2(10.0, 5.0)
    @test nb isa NegativeBinomial
    @test mean(nb) ≈ 10.0
end

@testitem "R_to_growth / growth_to_R" setup = [TestSetup] begin
    gt_pmf = [0.3, 0.4, 0.2, 0.1]
    # Normal case
    r = R_to_growth(1.5, gt_pmf)
    @test isfinite(r)
    @test r > 0

    # R=1 should give r≈0
    r1 = R_to_growth(1.0, gt_pmf)
    @test abs(r1) < 0.01

    # Round-trip: R → r → R
    R_back = growth_to_R(r, gt_pmf)
    @test R_back ≈ 1.5 atol = 0.05
end

@testitem "R_to_growth is finite for small R with a long generation time" setup = [TestSetup] begin
    # Cases from R's test-stan-rt.R (R_to_r with zero mass after the support).
    # Broken until ComposableRecurrences' `growth` handles very negative
    # rates (EpiAware/ComposableRecurrences.jl#1155).
    # All mass on day one: the root is log(R).
    gt = vcat(1.0, zeros(40))
    @test_broken R_to_growth(1.0e-10, gt) ≈ log(1.0e-10) rtol = 1.0e-10
    # Mass on days one and two: exp(-r) solves x^2 + x = 2 / R.
    gt2 = vcat(0.5, 0.5, zeros(197))
    for R in (1.0e-6, 1.0e-4)
        root = -log((sqrt(1 + 8 / R) - 1) / 2)
        r = R_to_growth(R, gt2)
        @test_broken isfinite(r)
        @test_broken r ≈ root rtol = 1.0e-8
    end
end

@testitem "GP basis settings follow the lengthscale prior" setup = [TestSetup] begin
    # Reference values from R's gp_basis_settings() with the default
    # Matern 3/2 kernel and lengthscale prior, LogNormal(mean = 21, sd = 7,
    # max = 60).
    gp = gp_opts()
    q = EpiNow2.gp_ls_quantiles(gp.ls)
    @test q ≈ [11.68003, 33.94469] rtol = 1.0e-5
    for (n, L, M) in ((29, 10.91079, 45), (59, 5.267279, 45), (100, 3.085881, 45))
        settings = EpiNow2.gp_basis_settings(gp, n)
        @test settings[1] ≈ L rtol = 1.0e-5
        @test settings[2] == M
    end
    m52 = EpiNow2.gp_basis_settings(gp_opts(matern_order = 2.5), 59)
    @test m52[1] ≈ 4.799077 rtol = 1.0e-5
    @test m52[2] == 32
    se_settings = EpiNow2.gp_basis_settings(gp_opts(kernel = se), 59)
    @test se_settings[1] ≈ 3.745621 rtol = 1.0e-5
    @test se_settings[2] == 17
    @test EpiNow2.gp_basis_settings(gp_opts(kernel = periodic), 59) == (1.5, 10)
    # Explicit settings are used as given
    @test EpiNow2.gp_basis_settings(
        gp_opts(basis_prop = 0.2, boundary_scale = 1.5), 59
    ) == (1.5, 12)
end

@testitem "uncertain delay PMFs keep the partials of all model parameters" setup = [TestSetup] begin
    using ForwardDiff
    gamma = UncertainDistribution(
        (shape, rate) -> Gamma(shape, 1 / rate),
        [truncated(Normal(1.4, 0.48); lower = 0.01), truncated(Normal(0.38, 0.25); lower = 0.01)],
        14.0
    )
    lognormal = UncertainDistribution(
        (μ, σ) -> LogNormal(μ, σ),
        [Normal(1.6, 0.1), truncated(Normal(0.5, 0.05); lower = 0.01)],
        10.0
    )
    # The delay parameters sit among other parameters, as in the model, so
    # the PMF has partials with respect to parameters it does not depend on.
    for (ud, pars) in ((gamma, [1.4, 0.38]), (lognormal, [1.6, 0.5]))
        y = [0.3, pars..., 2.0]
        direct(y) = EpiNow2.discretise_ad(ud.constructor(y[2:3]...), Int(ud.max)) .* y[1] .+ y[4]
        delays = EpiNow2.UncertainDelays(ud)
        chained(y) = EpiNow2._delay_pmf(delays, y[2:3]) .* y[1] .+ y[4]
        @test chained(y) ≈ direct(y)
        @test ForwardDiff.jacobian(chained, y) ≈ ForwardDiff.jacobian(direct, y)
        @test ForwardDiff.jacobian(chained, y)[:, 2:3] != zeros(Int(ud.max), 2)
    end
end

@testitem "model gradients match finite differences with every observation step" setup = [TestSetup] begin
    using ForwardDiff, Random
    dynamicppl = EpiNow2.Turing.DynamicPPL
    lognormal = UncertainDistribution(
        (μ, σ) -> LogNormal(μ, σ),
        [Normal(0.5, 0.2), truncated(Normal(0.3, 0.1); lower = 0.01)], 10.0
    )
    model = EpiNow2.assemble_model(
        EpiNow2.EpiData(_test_data());
        generation_time = gt_opts(Gamma(2.0, 2.0)),
        delays = delay_opts(lognormal), truncation = trunc_opts(lognormal),
        rt = rt_opts(), backcalc = EpiNow2.backcalc_opts(), gp = gp_opts(),
        obs = obs_opts(scale = truncated(Normal(0.5, 0.1); lower = 0, upper = 1)),
        forecast = forecast_opts(horizon = 7)
    ).model
    ldf = dynamicppl.LogDensityFunction(
        model, dynamicppl.getlogjoint_internal, dynamicppl.LinkAll();
        adtype = AutoForwardDiff()
    )
    n = dynamicppl.LogDensityProblems.dimension(ldf)
    Random.seed!(1)
    θ = 0.3 .* randn(n)
    _, gradient = dynamicppl.LogDensityProblems.logdensity_and_gradient(ldf, θ)
    h = 1.0e-6
    finite = map(1:n) do i
        e = h .* (1:n .== i)
        (
            dynamicppl.LogDensityProblems.logdensity(ldf, θ .+ e) -
                dynamicppl.LogDensityProblems.logdensity(ldf, θ .- e)
        ) / 2h
    end
    @test isapprox(gradient, finite; rtol = 1.0e-5)
end

@testitem "Rt design matrices reproduce the GP and breakpoint paths" setup = [TestSetup] begin
    using Random, Statistics
    Random.seed!(4)
    total_times, n_observed, n_basis = 30, 24, 6
    bps = vcat(fill(1, 7), fill(2, 7), fill(3, 7), fill(4, 9))
    bp_n = maximum(bps) - 1
    coefficients, effects = randn(n_basis), randn(bp_n)
    hold(x) = x[min.(1:total_times, length(x))]
    centre(x) = x .- mean(x[1:n_observed])
    bp_path = vcat(0.0, cumsum(effects))[bps]
    # A non-stationary GP of daily increments, ending before the forecast.
    basis = randn(total_times - 4, n_basis)
    design = EpiNow2._rt_design(basis, false, total_times, n_observed, bp_n, bps)
    gp_path = hold(vcat(0.0, cumsum(basis * coefficients)))
    @test design.gp * coefficients ≈ centre(gp_path)
    @test design.bp * effects ≈ centre(bp_path)
    # A stationary GP is neither summed nor centred.
    basis = randn(total_times - 3, n_basis)
    design = EpiNow2._rt_design(basis, true, total_times, n_observed, 0, bps)
    @test design.gp * coefficients ≈ hold(basis * coefficients)
    @test size(design.bp) == (total_times, 0)
end

@testitem "the Poisson likelihood returns NaN rather than failing on a NaN mean" setup = [TestSetup] begin
    for y in (0, 1, 7, 250), μ in (1.0e-6, 0.3, 12.0, 900.0)
        @test EpiNow2._poisson_loglik(EpiNow2.ObsData([y]), [μ]) ≈
            logpdf(Poisson(μ), y)
    end
    @test isnan(EpiNow2._poisson_loglik(EpiNow2.ObsData([3]), [NaN]))
end

@testitem "uncertain delay PMFs are built once for all chunks of a gradient" setup = [TestSetup] begin
    using ForwardDiff
    calls = Ref(0)
    ud = UncertainDistribution(
        (μ, σ) -> (calls[] += 1; LogNormal(μ, σ)),
        [Normal(1.6, 0.1), truncated(Normal(0.5, 0.05); lower = 0.01)],
        10.0
    )
    delays = EpiNow2.UncertainDelays(ud)
    f(y) = EpiNow2._delay_pmf(delays, y[2:3]) .* y[1] .+ y[4]
    reference(y) = EpiNow2.discretise_ad(LogNormal(y[2], y[3]), 10) .* y[1] .+ y[4]
    y = [0.3, 1.6, 0.5, 2.0]
    cfg = ForwardDiff.JacobianConfig(f, y, ForwardDiff.Chunk{1}())
    f(y)
    calls[] = 0
    @test ForwardDiff.jacobian(f, y, cfg) ≈ ForwardDiff.jacobian(reference, y)
    @test calls[] == 1
    y2 = [0.3, 1.7, 0.4, 2.0]
    @test ForwardDiff.jacobian(f, y2, cfg) ≈ ForwardDiff.jacobian(reference, y2)
    @test calls[] == 2
end

@testitem "ReverseDiff and ForwardDiff gradients of the model log density agree" setup = [TestSetup] begin
    using EpiNow2: CSV
    using ADTypes
    DPPL = EpiNow2.Turing.DynamicPPL
    LDP = DPPL.LogDensityProblems

    data = CSV.read(
        joinpath(pkgdir(EpiNow2), "test", "reference", "example_confirmed_full.csv"), DataFrame
    )
    data.date = Date.(data.date)
    model = EpiNow2.assemble_model(
        EpiNow2.EpiData(first(data, 60));
        generation_time = gt_opts(discretise(Gamma(3.6, 1.0); max = 14)),
        delays = delay_opts(discretise(LogNormal(1.62, 0.418); max = 14)),
        truncation = trunc_opts(), rt = rt_opts(), backcalc = backcalc_opts(),
        gp = gp_opts(), obs = obs_opts(), forecast = forecast_opts(horizon = 7)
    ).model
    ldf(ad) = DPPL.LogDensityFunction(
        model, DPPL.getlogjoint_internal, DPPL.LinkAll(); adtype = ad
    )
    forward, reverse_ = ldf(AutoForwardDiff()), ldf(AutoReverseDiff())
    D = LDP.dimension(forward)

    rng = Xoshiro(1)
    compared = Ref(0)
    for _ in 1:20
        θ = 0.3 .* randn(rng, D)
        lp, g_forward = LDP.logdensity_and_gradient(forward, θ)
        isfinite(lp) && all(isfinite, g_forward) || continue
        g_reverse = LDP.logdensity_and_gradient(reverse_, θ)[2]
        @test maximum(abs.(g_forward .- g_reverse) ./ (1 .+ abs.(g_forward))) < 1.0e-6
        compared[] += 1
    end
    @test compared[] >= 10
end

@testitem "negative binomial log-PMF has the analytic gradient under ReverseDiff at very large means" setup = [TestSetup] begin
    using EpiNow2: ReverseDiff
    using ForwardDiff
    for μ in (1.0e3, 1.0e100, 1.0e170), (y, φ) in ((0, 5.0), (7, 0.3), (50, 20.0))
        f(x) = EpiNow2._negbin2_loglik(EpiNow2.ObsData([y]), [x[1]], x[2])
        g_reverse = ReverseDiff.gradient(f, [μ, φ])
        g_forward = ForwardDiff.gradient(f, [μ, φ])
        # d/dμ = y/μ - (y + φ)/(μ + φ)
        # The gradient is tiny at large μ. Use a relative tolerance, because an
        # absolute one would pass a zero gradient.
        @test g_reverse[1] ≈ y / μ - (y + φ) / (μ + φ) rtol = 1.0e-6 atol = 0
        @test g_reverse ≈ g_forward rtol = 1.0e-6 atol = 0
    end
end

@testitem "the negative binomial likelihood keeps its gradient at very large means" setup = [TestSetup] begin
    using ForwardDiff
    cases = [0, 3, 250, 4000]
    φ = 4.0
    for log_mean in (-10.0, 3.0, 60.0, 200.0, 400.0, 650.0)
        f(x) = EpiNow2._negbin2_loglik(EpiNow2.ObsData(cases), exp.(x), φ)
        x = fill(log_mean, 4)
        μ = exp(log_mean)
        # d/dlog(μ) of the log PMF is y - (y + φ) μ / (μ + φ).
        exact = cases .- (cases .+ φ) ./ (1 + φ / μ)
        @test ForwardDiff.gradient(f, x) ≈ exact
        @test EpiNow2.ReverseDiff.gradient(f, x) ≈ exact
        @test f(x) ≈ sum(logpdf(EpiNow2.NegativeBinomial2(μ, φ), y) for y in cases) rtol = 1.0e-8
    end
end

@testitem "depleted renewal is undepleted for the free days" setup = [TestSetup] begin
    gt_pmf = [0.5, 0.5]
    R = fill(2.0, 6)
    seed = [10.0]
    free = EpiNow2.Recurrence(gt_pmf)(R; history = seed)
    run = EpiNow2._renewal(gt_pmf, R, seed; pop = 100.0, free_days = 3)
    @test run.y[1:3] ≈ free[1:3]
    @test all(run.y[4:end] .< free[4:end])
    all_depleted = EpiNow2._renewal(gt_pmf, R, seed; pop = 100.0)
    @test all_depleted.y[1] < free[1]
end

@testitem "the susceptible floor bounds draws from a spent pool" setup = [TestSetup] begin
    gt_pmf = [0.5, 0.5]
    run = EpiNow2._renewal(gt_pmf, fill(3.0, 5), [10.0]; pop = 5.0)
    @test all(isfinite, run.y)
    # The draw is S (1 - exp(-v / S)) with S at the floor of 1.
    @test all(run.y .< 1.0)
end

@testitem "reported share is the reversed cumulative PMF" setup = [TestSetup] begin
    pmf = [0.2, 0.5, 0.3]
    @test EpiNow2._reported_share(pmf, 5) ≈ [1, 1, 1, 0.7, 0.2]
    # A PMF that does not sum to one plateaus at its sum.
    @test EpiNow2._reported_share([0.2, 0.3], 4) ≈ [0.5, 0.5, 0.5, 0.2]
    @test EpiNow2._reported_share(pmf, 2) ≈ [0.7, 0.2]
end

@testitem "HSGP spectral densities and bases match R's Stan functions" setup = [TestSetup] begin
    # Reference values evaluated in R from the formulas in
    # inst/stan/functions/gaussian_process.stan (alpha = 0.1, rho = 0.3,
    # L = 1.8, M = 5).
    args = (5, 1.8, 0.1, 0.3)
    @test EpiNow2.hsgp_coefficients(args..., se, Inf) ≈
        [0.08524405013, 0.08097286763, 0.07432448811, 0.06592365781, 0.05650249542] rtol = 1.0e-8
    @test EpiNow2.hsgp_coefficients(args..., matern, 0.5) ≈
        [0.07493426514, 0.06862215908, 0.06091731075, 0.05349528212, 0.04702327512] rtol = 1.0e-8
    @test EpiNow2.hsgp_coefficients(args..., ou, 0.5) ==
        EpiNow2.hsgp_coefficients(args..., matern, 0.5)
    @test EpiNow2.hsgp_coefficients(args..., matern, 1.5) ≈
        [0.0813766726, 0.07626622299, 0.06904003982, 0.06095447509, 0.05297738796] rtol = 1.0e-8
    @test EpiNow2.hsgp_coefficients(args..., matern, 2.5) ≈
        [0.08287972823, 0.07808058879, 0.0710449521, 0.06282587087, 0.05436903542] rtol = 1.0e-8
    # Periodic, with the cosine and sine coefficients sharing a density
    per = EpiNow2.hsgp_coefficients(5, 1.8, 0.1, 0.8, periodic, 1.5)
    @test per[1:5] ≈
        [0.06619433769, 0.03950115776, 0.01967780968, 0.008569205344, 0.003353809622] rtol = 1.0e-8
    @test per[6:10] == per[1:5]
    # Short lengthscales have a large Bessel argument that overflows
    # `besseli`
    short = EpiNow2.hsgp_coefficients(5, 1.8, 0.1, 0.03, periodic, 1.5)
    @test short[1:5] ≈
        [0.01546882541, 0.01545838278, 0.01544099407, 0.01541668275, 0.01538548161] rtol = 1.0e-8

    # Bases, n = 7, M = 3, L = 1.5
    phi = EpiNow2.hsgp_basis(3, 1.5, 7)
    @test phi[1, :] ≈ [0.4082482905, 0.7071067812, 0.8164965809] rtol = 1.0e-8
    @test phi[4, :] ≈ [0.8164965809, 0.0, -0.8164965809] atol = 1.0e-8
    @test phi[7, :] ≈ [0.4082482905, -0.7071067812, 0.8164965809] rtol = 1.0e-8
    pp = EpiNow2.hsgp_periodic_basis(3, 1.0, 7)
    @test pp[1, :] ≈
        [0.5403023059, -0.4161468365, -0.9899924966, -0.8414709848, -0.9092974268, -0.1411200081] rtol = 1.0e-8
end

@testitem "gp_opts mirrors R's kernel and Matern order handling" setup = [TestSetup] begin
    @test gp_opts(kernel = se).matern_order == Inf
    @test gp_opts(kernel = ou).matern_order == 0.5
    @test gp_opts(kernel = ou, matern_order = 2.5).matern_order == 0.5
    @test gp_opts().matern_order == 1.5
    @test_logs (:warn, r"Uncommon Matern") gp_opts(matern_order = 3.5)
    @test_logs gp_opts(matern_order = 2.5)
    # OU chooses its basis as the Matern 1/2 kernel does
    @test EpiNow2.gp_basis_settings(gp_opts(kernel = ou), 59) ==
        EpiNow2.gp_basis_settings(gp_opts(matern_order = 0.5), 59)
    @test_throws ArgumentError EpiNow2.gp_basis_settings(gp_opts(), 1)
end

@testitem "ForwardDiff gradients match finite differences for each latent and observation piece" setup = [TestSetup] begin
    using ADTypes, ForwardDiff
    DPPL = EpiNow2.Turing.DynamicPPL
    LDP = DPPL.LogDensityProblems
    data = _test_data()
    data.accumulate = repeat([true, false], 15)
    lognormal = UncertainDistribution(
        (μ, σ) -> LogNormal(μ, σ),
        [Normal(0.5, 0.2), truncated(Normal(0.3, 0.1); lower = 0.01)], 10.0
    )
    build(; rt = rt_opts(), obs = obs_opts(), gp = gp_opts(), d = data) =
        EpiNow2.assemble_model(
        EpiNow2.EpiData(d);
        generation_time = gt_opts(Gamma(2.0, 2.0)),
        delays = delay_opts(lognormal), truncation = trunc_opts(lognormal),
        rt = rt, backcalc = backcalc_opts(), gp = gp, obs = obs,
        forecast = forecast_opts(horizon = 7)
    ).model
    models = (
        build(), build(; d = _test_data()),
        build(; rt = rt_opts(pop = 1.0e4, pop_period = pop_forecast)),
        build(; rt = rt_opts(use_rt = false)),
        build(; rt = rt_opts(use_rt = false), gp = nothing),
        build(; obs = obs_opts(family = poisson, week_effect = false)),
        build(; rt = rt_opts(rw = 7), gp = nothing),
    )
    for model in models
        ldf(ad) = DPPL.LogDensityFunction(
            model, DPPL.getlogjoint_internal, DPPL.LinkAll(); adtype = ad
        )
        # Chunks of four, so that the reverse pass serves several chunks.
        forward = ldf(AutoForwardDiff(; chunksize = 4))
        n = LDP.dimension(forward)
        θ = fill(0.1, n)
        lp, g = LDP.logdensity_and_gradient(forward, θ)
        @test lp ≈ LDP.logdensity(forward, θ)
        h = 1.0e-6
        finite = map(1:n) do i
            e = h .* (1:n .== i)
            (LDP.logdensity(forward, θ .+ e) - LDP.logdensity(forward, θ .- e)) / 2h
        end
        @test isapprox(g, finite; rtol = 1.0e-5)
    end
end
