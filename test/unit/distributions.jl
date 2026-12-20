@testitem "Distributions" setup = [TestSetup] begin
    # Discretise a LogNormal
    d = discretise(LogNormal(1.6, 0.5); max = 14)
    @test d isa NonParametricDist
    @test length(d.pmf) > 0
    @test sum(d.pmf) ≈ 1.0
    @test all(d.pmf .>= 0)

    @test length(d.pmf) == 14
    @test length(discretise(LogNormal(1.6, 0.5); max = 5).pmf) == 5
    @test length(EpiNow2.discretise_ad(LogNormal(1.6, 0.5), 14)) == 14

    # Discretise a Dirac at 0
    d0 = discretise(Dirac(0.0))
    @test d0.pmf == [1.0]

    # Discretise a Dirac at 3
    d3 = discretise(Dirac(3.0))
    @test length(d3.pmf) == 4
    @test d3.pmf[end] == 1.0

    # NonParametricDist round-trip
    npd = NonParametricDist([0.2, 0.5, 0.3])
    @test discretise(npd).pmf == [0.2, 0.5, 0.3]

    # PMF convolution via +
    a = discretise(Dirac(1.0))
    b = discretise(Dirac(2.0))
    c = a + b
    @test c isa NonParametricDist
    @test length(c.pmf) == 4  # support 0:3
    @test c.pmf[4] ≈ 1.0     # all mass at delay 3

    # Raw vector convolution
    cv = convolve_pmfs([0.5, 0.3, 0.2], [0.4, 0.6])
    @test length(cv) == 4
    @test sum(cv) ≈ 1.0

    # CompositeDelay (Distribution + Distribution)
    cd = LogNormal(1.0, 0.5) + LogNormal(0.5, 0.3)
    @test cd isa CompositeDelay
    pmf_cd = discretise(cd; max = 10)
    @test pmf_cd isa NonParametricDist
    @test sum(pmf_cd.pmf) ≈ 1.0

    # Discretise then compose (per-component max)
    composed = discretise(LogNormal(1.0, 0.5); max = 8) +
        discretise(LogNormal(0.5, 0.3); max = 5)
    @test composed isa NonParametricDist
    @test sum(composed.pmf) ≈ 1.0
end

@testitem "delay discretisation preserves probabilities and gradients" setup = [TestSetup] begin
    using ForwardDiff

    cases = [
        (Gamma, [0.8, 2.0]), (Gamma, [1.4, 1 / 0.38]), (Gamma, [4.3, 1.1]),
        (LogNormal, [1.6, 0.5]), (LogNormal, [0.2, 1.2]), (LogNormal, [2.5, 0.2]),
        (Weibull, [1.5, 3.0]), (Weibull, [0.7, 6.0]),
    ]
    for (family, pars) in cases, max_delay in (4, 14)
        pmf(x) = EpiNow2.discretise_ad(family(x...), max_delay)
        function reference_pmf(x)
            cd = EpiNow2.CensoredDistributions.double_interval_censored(
                family(x...), Uniform(0, 1); interval = 1, upper = max_delay
            )
            reference = [exp(logpdf(cd, k)) for k in 0:(max_delay - 1)]
            return reference ./ sum(reference)
        end
        @test pmf(pars) ≈ reference_pmf(pars)

        h = 1.0e-5
        finite_difference = hcat(
            [
                let a = copy(pars), b = copy(pars)
                    a[i] += h
                    b[i] -= h
                    (pmf(a) - pmf(b)) ./ (2h)
                end for i in eachindex(pars)
            ]...
        )
        @test isapprox(ForwardDiff.jacobian(pmf, pars), finite_difference; rtol = 1.0e-4, atol = 1.0e-6)
        @test isapprox(
            EpiNow2.ReverseDiff.jacobian(pmf, pars),
            EpiNow2.ReverseDiff.jacobian(reference_pmf, pars); atol = 1.0e-10
        )
    end
end

@testitem "closed-form discretisation matches quadrature across parameters" setup = [TestSetup] begin
    # Primary-censored PMF by the midpoint rule over the primary window, an
    # independent check. Gamma shapes of about 200 return NaN from the
    # CensoredDistributions solver, so the shapes stop at 100.
    function quadrature_pmf(d, max_delay; n = 20_000)
        u = ((1:n) .- 0.5) ./ n
        F(x) = sum(cdf(d, x - v) for v in u) / n
        p = diff([F(k) for k in 0:max_delay])
        return p ./ sum(p)
    end
    gammas = [Gamma(k, θ) for k in (0.3, 2.0, 40.0, 100.0) for θ in (0.05, 0.25, 1.0, 3.0)]
    lognormals = [LogNormal(μ, σ) for μ in (-1.0, 0.5, 1.6, 2.5) for σ in (0.05, 0.4, 1.2, 2.5)]
    for d in vcat(gammas, lognormals)
        median(d) > 10 && continue
        @test maximum(abs.(EpiNow2.discretise_ad(d, 14) .- quadrature_pmf(d, 14))) < 1.0e-6
    end

    # `discretise` takes the same route, and drops trailing zeros.
    for d in (Gamma(8.0, 0.5), Gamma(20.0, 0.5), Gamma(40.0, 0.25), Gamma(100.0, 0.1))
        pmf = discretise(d; max = 30).pmf
        @test maximum(abs.(pmf .- quadrature_pmf(d, 30)[eachindex(pmf)])) < 1.0e-6
    end
end

@testitem "discretise refuses uncertain parameters, as R does" setup = [TestSetup] begin
    inc = UncertainDistribution(
        (μ, σ) -> LogNormal(μ, σ),
        [Normal(1.62, 0.064), truncated(Normal(0.418, 0.069); lower = 0.01)],
        14.0
    )
    @test_throws ArgumentError discretise(inc)
    @test_throws ArgumentError discretise(inc + LogNormal(0.5, 0.5))
    err = @test_throws ArgumentError discretise(inc; max = 10)
    @test occursin("uncertain parameters", sprint(showerror, err.value))

    # Code that needs one PMF still gets it at the prior means.
    at_means = discretise(LogNormal(1.62, 0.418); max = 14)
    @test EpiNow2._discretise_at_prior_means(inc).pmf ≈ at_means.pmf
    fixed = discretise(LogNormal(0.5, 0.5); max = 14)
    @test EpiNow2._discretise_at_prior_means(inc + fixed).pmf ≈
        (at_means + fixed).pmf
end

@testitem "example delay distributions" setup = [TestSetup] begin
    @test example_generation_time() isa LogNormal
    @test example_incubation_period() isa LogNormal
    @test example_reporting_delay() isa LogNormal
end

@testitem "enum types" setup = [TestSetup] begin
    # Enums work as option values
    @test rt_opts(future = latest).future == latest
    @test rt_opts(future = project).future == project
    @test rt_opts(gp_on = gp_R0).gp_on == gp_R0
    @test gp_opts(kernel = se).kernel == se
    @test obs_opts(family = poisson).family == poisson
    @test secondary_opts(prevalence).type == prevalence

    # Invalid symbols rejected
    @test_throws MethodError rt_opts(future = :invalid)
    @test_throws MethodError obs_opts(family = :invalid)
end

@testitem "convert_to_logmean / convert_to_logsd" setup = [TestSetup] begin
    # Round-trip a known LogNormal(meanlog=1.0, sdlog=0.5)
    d = LogNormal(1.0, 0.5)
    m = mean(d); s = std(d)
    @test convert_to_logmean(m, s) ≈ 1.0 atol = 1.0e-10
    @test convert_to_logsd(m, s) ≈ 0.5 atol = 1.0e-10
end

@testitem "estimate_dist (MCMC, censored)" setup = [TestSetup] begin
    Random.seed!(42)
    # 200 noisy daily-grid lognormal delays
    delays = round.(Int, rand(LogNormal(1.5, 0.5), 200))
    delays = clamp.(delays, 0, 30)
    data = DataFrame(delay = delays)

    result = estimate_dist(
        data;
        dist = :lognormal,
        inference = inference_opts(
            samples = 200, warmup = 200, chains = 1, progress = false
        ),
        verbose = false,
    )
    @test result isa EpiNow2.EstimateDistResult
    # `samples` is the total number of draws kept, as for the other models.
    @test size(result.chain, 1) * size(result.chain, 2) == 200
    @test result.fitted isa UncertainDistribution
    @test length(result.fitted.param_priors) == 2
    # Posterior mean of meanlog should land near the truth (1.5).
    meanlog_prior = result.fitted.param_priors[1]
    @test 1.0 < mean(meanlog_prior) < 2.0
    # args round-trip
    @test result.args.dist == :lognormal

    # Gamma family — using rate parameterisation matching R
    Random.seed!(42)
    gam_delays = round.(Int, rand(Gamma(2.0, 2.0), 200))  # mean = shape*scale = 4
    gam_data = DataFrame(delay = clamp.(gam_delays, 0, 30))
    gres = estimate_dist(
        gam_data; dist = :gamma,
        inference = inference_opts(
            samples = 200, warmup = 200,
            chains = 1, progress = false
        ),
        verbose = false,
    )
    @test gres.args.dist == :gamma
    @test length(gres.fitted.param_priors) == 2

    # expgrowth primary — fixed growth rate, single arg
    Random.seed!(42)
    expg_data = DataFrame(
        delay = clamp.(
            round.(
                Int,
                rand(LogNormal(1.5, 0.5), 100)
            ), 0, 30
        )
    )
    eres = estimate_dist(
        expg_data; dist = :lognormal,
        primary = :expgrowth, primary_params = [0.1],
        inference = inference_opts(
            samples = 200, warmup = 200,
            chains = 1, progress = false
        ),
        verbose = false,
    )
    @test eres.args.primary == :expgrowth
    @test eres.args.primary_params == [0.1]

    # Validation: expgrowth without primary_params errors
    @test_throws ArgumentError estimate_dist(
        data; dist = :lognormal, primary = :expgrowth,
        inference = inference_opts(
            samples = 2, warmup = 2, chains = 1,
            progress = false
        ),
    )
    # Unknown primary errors
    @test_throws ArgumentError estimate_dist(
        data; primary = :bogus,
        inference = inference_opts(
            samples = 2, warmup = 2, chains = 1,
            progress = false
        ),
    )
    # Unknown dist errors
    @test_throws ArgumentError estimate_dist(
        data; dist = :bogus,
        inference = inference_opts(
            samples = 2, warmup = 2, chains = 1,
            progress = false
        ),
    )
end

@testitem "bootstrapped_dist_fit" setup = [TestSetup] begin
    Random.seed!(42)
    delays = rand(LogNormal(1.5, 0.5), 200)
    data = DataFrame(delay = delays)

    ud = bootstrapped_dist_fit(
        data; family = :lognormal, max_delay = 30,
        n_bootstraps = 20
    )
    @test ud isa UncertainDistribution
    @test length(ud.param_priors) == 2
    # delays up to 30 are fitted, so the PMF covers 0 to 30
    @test ud.max == 31.0
    # displays show the largest delay, as for NonParametricDist
    @test occursin("max=30", sprint(show, ud))
    @test occursin("max: 30", sprint(show, MIME"text/plain"(), ud))
end

@testitem "options display composite delays" setup = [TestSetup] begin
    delays = delay_opts(LogNormal(1.6, 0.5) + discretise(LogNormal(0.5, 0.3); max = 7))
    shown = sprint(show, MIME"text/plain"(), delays)
    @test occursin("Composite distribution:", shown)
    @test occursin("lognormal", shown)
end

@testitem "discretise and discretise_ad match the exact gamma PMF at large shapes" setup = [TestSetup] begin
    function gamma_pmf(a, θ, max)
        G(s) = s <= 0 ? 0.0 : s * cdf(Gamma(a, θ), s) - a * θ * cdf(Gamma(a + 1, θ), s)
        Fpc(t) = G(t) - G(t - 1)
        p = [Fpc(k + 1) - Fpc(k) for k in 0:(max - 1)]
        return p ./ sum(p)
    end

    for (a, θ, max) in [(40, 0.25, 14), (8, 0.5, 30), (100, 0.1, 20), (2, 2.0, 30), (0.5, 3.0, 30)]
        ref = gamma_pmf(a, θ, max)

        pmf = discretise(Gamma(a, θ); max = max).pmf
        @test all(pmf .>= 0)
        @test sum(pmf) ≈ 1.0
        @test pmf ≈ ref[1:length(pmf)] atol = 1.0e-8

        pmf_ad = EpiNow2.discretise_ad(Gamma(a, θ), max)
        @test all(pmf_ad .>= 0)
        @test sum(pmf_ad) ≈ 1.0
        @test pmf_ad ≈ ref atol = 1.0e-8
    end
end

@testitem "discretise_ad handles gamma shapes below one" setup = [TestSetup] begin
    using ForwardDiff

    pmf(x) = EpiNow2.discretise_ad(Gamma(x[1], x[2]), 14)
    for pars in ([0.01, 2.0], [0.05, 0.5], [0.5, 3.0])
        p = pmf(pars)
        @test all(isfinite, p)
        @test all(p .>= 0)
        @test sum(p) ≈ 1.0
        @test all(isfinite, ForwardDiff.jacobian(pmf, pars))
    end
end

@testitem "a composite delay with an uncertain component can be plotted" setup = [TestSetup] begin
    using CairoMakie
    inc = UncertainDistribution(
        (μ, σ) -> LogNormal(μ, σ),
        [Normal(1.62, 0.064), truncated(Normal(0.418, 0.069); lower = 0.01)],
        14.0
    )
    @test plot(inc + LogNormal(0.5, 0.5)) isa Figure
end

@testitem "the gamma PMF has the right shape derivative at integer shapes" setup = [TestSetup] begin
    using ForwardDiff
    pmf(x) = EpiNow2.discretise_ad(Gamma(x[1], x[2]), 14)
    for x in ([2.0, 2.0], [3.0, 1.2], [1.0, 0.7], [5.0, 0.4], [1.4, 0.38])
        h = 1.0e-5
        finite = hcat(((pmf(x .+ h .* e) .- pmf(x .- h .* e)) ./ 2h for e in ([1, 0], [0, 1]))...)
        @test ForwardDiff.jacobian(pmf, x) ≈ finite atol = 1.0e-7
    end
end

@testitem "discretise cdf_max replaces the deprecated cdf_cutoff" setup = [TestSetup] begin
    d = LogNormal(1.6, 0.5)
    expected = discretise(d; max = Int(ceil(quantile(d, 0.99))) + 1).pmf
    @test discretise(d; cdf_max = 0.99).pmf == expected
    # The default keeps the 0.999 quantile
    @test discretise(d).pmf == discretise(d; cdf_max = 0.999).pmf
    # The old argument still works, as 1 - x, with a deprecation warning
    @test_logs (:warn, r"cdf_cutoff") match_mode = :any begin
        @test discretise(d; cdf_cutoff = 0.01).pmf == expected
    end
end

@testsnippet UncertainDelay begin
    using EpiNow2, Distributions
    uncertain_delay() = UncertainDistribution(
        (μ, σ) -> LogNormal(μ, σ),
        [Normal(1.5, 0.2), truncated(Normal(0.5, 0.1); lower = 0.0)], 10.0
    )
end

@testitem "distspec helpers describe a distribution" setup = [TestSetup, UncertainDelay] begin
    unc = uncertain_delay()
    @test get_distribution(LogNormal(1.6, 0.5)) == "lognormal"
    @test get_distribution(Gamma(2.0, 2.0)) == "gamma"
    @test get_distribution(Exponential(2.0)) == "exp"
    @test get_distribution(Dirac(2.0)) == "fixed"
    @test get_distribution(discretise(Gamma(2.0, 2.0); max = 5)) == "nonparametric"
    @test get_distribution(unc) == "lognormal"
    comp = Gamma(2.0, 2.0) + LogNormal(1.0, 0.5)
    @test get_distribution(comp, 1) == "gamma"
    @test get_distribution(comp, 2) == "lognormal"
    @test_throws ArgumentError get_distribution(comp)
    @test_throws ArgumentError get_distribution(comp, 3)

    npd = discretise(Gamma(2.0, 2.0); max = 5)
    @test get_pmf(npd) == npd.pmf
    @test get_pmf(npd + LogNormal(1.0, 0.5), 1) == npd.pmf
    @test_throws ArgumentError get_pmf(Gamma(2.0, 2.0))
    @test_throws ArgumentError get_pmf(unc)

    @test get_parameters(LogNormal(1.6, 0.5)) == (meanlog = 1.6, sdlog = 0.5)
    @test get_parameters(Gamma(3.0, 0.5)) == (shape = 3.0, rate = 2.0)
    @test get_parameters(Dirac(2.0)) == (value = 2.0,)
    up = get_parameters(unc)
    @test keys(up) == (:meanlog, :sdlog)
    @test up.meanlog isa Distribution
    @test_throws ArgumentError get_parameters(npd)
end

@testitem "is_constrained and bound_dist" setup = [TestSetup, UncertainDelay] begin
    unc = uncertain_delay()
    @test !is_constrained(Gamma(3.0, 0.5))
    @test is_constrained(Dirac(1.0))
    @test is_constrained(discretise(Gamma(3.0, 0.5); max = 5))
    @test is_constrained(truncated(Gamma(3.0, 0.5); upper = 10.0))
    @test is_constrained(unc)
    @test !is_constrained(Gamma(3.0, 0.5) + unc)
    @test is_constrained(Dirac(1.0) + unc)

    # max is the largest delay, so max = 9 keeps delays 0 to 9
    d = bound_dist(Gamma(5.0, 1.0); max = 9)
    @test d isa BoundedDelay
    @test is_constrained(d)
    # the family and parameters are kept, as in R
    @test get_distribution(d) == "gamma"
    @test get_parameters(d) == get_parameters(Gamma(5.0, 1.0))
    @test_throws ArgumentError get_pmf(d)
    pmf = discretise(d).pmf
    @test length(pmf) == 10
    @test sum(pmf) ≈ 1.0
    # cdf_max trims the tail
    loose = discretise(bound_dist(Gamma(5.0, 1.0); cdf_max = 0.999)).pmf
    tight = discretise(bound_dist(Gamma(5.0, 1.0); cdf_max = 0.9)).pmf
    @test length(tight) < length(loose)
    @test loose == discretise(Gamma(5.0, 1.0)).pmf
    # both bounds: the tighter one wins
    @test length(discretise(bound_dist(Gamma(5.0, 1.0); max = 3, cdf_max = 0.999)).pmf) == 4
    # no bound, no change
    @test bound_dist(Gamma(5.0, 1.0)) == Gamma(5.0, 1.0)
    @test bound_dist(Dirac(2.0)) == Dirac(2.0)
    # a non-parametric PMF is cut and renormalised
    cut = bound_dist(NonParametricDist([0.2, 0.3, 0.3, 0.2]); max = 1)
    @test cut.pmf ≈ [0.4, 0.6]
    trimmed = bound_dist(NonParametricDist([0.5, 0.4, 0.09, 0.01]); cdf_max = 0.9)
    @test length(trimmed.pmf) == 2
    # an uncertain distribution stays uncertain and takes max only
    u = bound_dist(unc; max = 5)
    @test u isa UncertainDistribution
    @test u.max == 6.0
    @test_throws ArgumentError bound_dist(unc; cdf_max = 0.9)
    # the bound on a composite applies to the sum
    s = bound_dist(Gamma(2.0, 1.0) + Gamma(2.0, 1.0); max = 4)
    @test length(s.pmf) == 5
    # invalid levels
    @test_throws ArgumentError bound_dist(Gamma(5.0, 1.0); cdf_max = 0.1)
    @test_throws ArgumentError bound_dist(Gamma(5.0, 1.0); cdf_max = 1.5)
end

@testitem "fix_parameters and collapse" setup = [TestSetup, UncertainDelay] begin
    using Random
    unc = uncertain_delay()
    fixed = fix_parameters(unc)
    @test fixed isa BoundedDelay
    @test get_distribution(fixed) == "lognormal"
    means = [mean(p) for p in unc.param_priors]
    expected = discretise(unc.constructor(means...); max = Int(unc.max)).pmf
    @test discretise(fixed).pmf ≈ expected
    @test get_pmf(discretise(fixed)) ≈ expected
    # sampling gives a different, reproducible PMF
    a = fix_parameters(unc; strategy = :sample, rng = Xoshiro(1))
    b = fix_parameters(unc; strategy = "sample", rng = Xoshiro(1))
    @test discretise(a).pmf == discretise(b).pmf
    @test discretise(a).pmf != discretise(fixed).pmf
    @test_throws ArgumentError fix_parameters(unc; strategy = :median)
    # no uncertainty: unchanged
    @test fix_parameters(Gamma(2.0, 2.0)) == Gamma(2.0, 2.0)
    # composite: fixed component by component
    comp = fix_parameters(Gamma(2.0, 2.0) + unc)
    @test comp.components[1] == Gamma(2.0, 2.0)
    @test comp.components[2] isa BoundedDelay

    p = discretise(Gamma(3.0, 0.5); max = 6)
    q = discretise(Gamma(2.0, 0.5); max = 4)
    c = collapse(p + LogNormal(1.0, 0.5) + p + q)
    @test length(c.components) == 3
    @test c.components[3].pmf ≈ (p + q).pmf
    @test collapse(CompositeDelay(DelayDistribution[p, q])) isa NonParametricDist
    @test collapse(CompositeDelay(DelayDistribution[p, q])).pmf ≈ (p + q).pmf
    @test collapse(Gamma(2.0, 2.0)) == Gamma(2.0, 2.0)
end
