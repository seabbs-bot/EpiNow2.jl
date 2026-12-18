@testitem "Options" setup = [TestSetup] begin
    # Default options should construct without error
    @test gt_opts() isa EpiNow2.GTOpts
    @test delay_opts() isa EpiNow2.DelayOpts
    @test rt_opts() isa EpiNow2.RtOpts
    @test gp_opts() isa EpiNow2.GPOpts
    @test obs_opts() isa EpiNow2.ObsOpts
    @test inference_opts() isa EpiNow2.InferenceOpts

    # With distribution argument
    gt = gt_opts(LogNormal(1.6, 0.5))
    # An unconstrained distribution is bounded at `default_cdf_max`, as in R
    @test gt.dist isa BoundedDelay
    @test get_distribution(gt.dist) == "lognormal"
    @test discretise(gt.dist).pmf == discretise(LogNormal(1.6, 0.5)).pmf
end

@testitem "opts_list" setup = [TestSetup] begin
    ol = opts_list(["A", "B", "C"], rt_opts(rw = 7))
    @test length(ol) == 3
    @test ol["A"].rw == 7
end

@testitem "error paths" setup = [TestSetup] begin
    # Missing columns
    @test_throws ArgumentError EpiNow2.EpiData(DataFrame(x = [1, 2]))
    @test_throws ArgumentError EpiNow2.SecondaryData(DataFrame(x = [1, 2]))

    # Invalid PMF
    @test_throws ArgumentError NonParametricDist([0.5, 0.3])  # doesn't sum to 1

    # Only nuts sampler is supported — invalid symbols throw MethodError
    @test_throws MethodError inference_opts(sampler = :advi)
end

@testitem "default_cdf_max on the delay options" setup = [TestSetup] begin
    d = LogNormal(1.6, 0.5)
    for make in (gt_opts, delay_opts, trunc_opts)
        # the default is 0.999
        @test discretise(make(d).dist).pmf == discretise(d; cdf_max = 0.999).pmf
        # a lower level gives a shorter PMF
        short = discretise(make(d; default_cdf_max = 0.9).dist).pmf
        @test length(short) < length(discretise(make(d).dist).pmf)
        @test short == discretise(d; cdf_max = 0.9).pmf
        # an already constrained distribution is left alone, with a warning
        # if the level was given
        fixed = discretise(d; max = 6)
        @test make(fixed).dist == fixed
        @test_logs (:warn, r"already constrained") make(fixed; default_cdf_max = 0.9)
        # the deprecated cutoff is the tail probability to drop
        @test_logs (:warn,) match_mode = :any make(d; default_cdf_cutoff = 0.1)
        @test discretise(make(d; default_cdf_cutoff = 0.1).dist).pmf ==
            discretise(make(d; default_cdf_max = 0.9).dist).pmf
    end
    # fixed and uncertain distributions are unchanged
    @test gt_opts().dist == Dirac(1.0)
    unc = UncertainDistribution(
        (μ, σ) -> LogNormal(μ, σ),
        [Normal(1.0, 0.1), truncated(Normal(0.5, 0.1); lower = 0.0)], 10.0
    )
    @test gt_opts(unc).dist === unc
    # unconstrained components of a composite are bounded
    comp = delay_opts(LogNormal(1.0, 0.5) + unc).dist
    @test comp.components[1] isa BoundedDelay
    @test comp.components[2] === unc
end

@testitem "rt_opts growth_method and use_breakpoints" setup = [TestSetup] begin
    @test rt_opts().growth_method == growth_infections
    @test rt_opts().use_breakpoints
    @test rt_opts(growth_method = growth_infectiousness).growth_method ==
        growth_infectiousness
    # R's strings and symbols are accepted
    @test rt_opts(growth_method = "infectiousness").growth_method ==
        growth_infectiousness
    @test rt_opts(growth_method = :infections).growth_method == growth_infections
    @test_throws ArgumentError rt_opts(growth_method = "other")
    # a random walk sets its own breakpoints
    @test rt_opts(use_breakpoints = false).use_breakpoints == false
    @test rt_opts(use_breakpoints = false, rw = 7).use_breakpoints
end

@testitem "growth draws by method" setup = [TestSetup] begin
    infections = 100.0 .* 1.1 .^ (0:29)
    gt_pmf = [0.2, 0.5, 0.3]
    g = EpiNow2._growth_draw(infections, gt_pmf, growth_infections)
    @test length(g) == 29
    @test all(g .≈ log(1.1))
    # constant exponential growth has the same infectiousness growth, apart
    # from the first days where the seeding infections are missing
    h = EpiNow2._growth_draw(infections, gt_pmf, growth_infectiousness)
    mean_gen = round(Int, 0.2 + 2 * 0.5 + 3 * 0.3)
    @test length(h) == 29
    @test all(isnan, h[(end - mean_gen + 1):end])
    @test all(isapprox.(h[1:(end - mean_gen)][3:end], log(1.1); atol = 1.0e-5))
    # too short to shift: everything is undefined
    @test all(isnan, EpiNow2._growth_draw([1.0, 2.0], [0.0, 0.0, 1.0], growth_infectiousness))
end

@testitem "use_breakpoints = false ignores data breakpoints" setup = [TestSetup] begin
    dynamicppl = EpiNow2.Turing.DynamicPPL
    data = _test_data()
    data.breakpoints = [i == 15 ? 1 : 0 for i in 1:nrow(data)]
    function n_parameters(rt)
        model = EpiNow2.assemble_model(
            EpiNow2.EpiData(data);
            generation_time = gt_opts(Gamma(2.0, 2.0)), delays = delay_opts(),
            truncation = trunc_opts(), rt = rt,
            backcalc = EpiNow2.backcalc_opts(), gp = gp_opts(),
            obs = obs_opts(), forecast = forecast_opts(horizon = 0)
        ).model
        ldf = dynamicppl.LogDensityFunction(
            model, dynamicppl.getlogjoint_internal, dynamicppl.LinkAll();
            adtype = AutoForwardDiff()
        )
        return dynamicppl.LogDensityProblems.dimension(ldf)
    end
    # the breakpoint adds parameters for its step in Rt
    @test n_parameters(rt_opts()) > n_parameters(rt_opts(use_breakpoints = false))
end
