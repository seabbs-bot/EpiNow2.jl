@testitem "estimate_infections end-to-end" setup = [TestSetup] begin
    Random.seed!(42)

    # Generate synthetic exponential growth data
    n_days = 30
    dates = Date(2024, 1, 1):Day(1):Date(2024, 1, n_days)
    cases = round.(Int, 100 .* exp.(0.05 .* (1:n_days)))
    data = DataFrame(date = collect(dates), confirm = cases)

    result = estimate_infections(
        data;
        generation_time = gt_opts(LogNormal(1.6, 0.5)),
        delays = delay_opts(Dirac(0.0)),
        obs = obs_opts(week_effect = false),
        forecast = forecast_opts(horizon = 0),
        inference = inference_opts(
            samples = 100,
            warmup = 100,
            chains = 1,
            progress = false,
            max_treedepth = 8
        ),
        verbose = false
    )

    @test result isa EpiNow2.EstimateInfectionsResult

    # Check DataFrames have expected columns
    for df in [result.infections, result.reports, result.rt]
        @test :date in propertynames(df)
        @test :mean in propertynames(df)
        @test :median in propertynames(df)
        @test :lower_50 in propertynames(df)
        @test :upper_50 in propertynames(df)
        @test :lower_90 in propertynames(df)
        @test :upper_90 in propertynames(df)
        @test nrow(df) > 0
    end

    # Rt posterior median should be plausible for exponential growth
    rt_median = result.rt[end, :median]
    @test 0.5 < rt_median < 3.0

    # All infections should be positive
    @test all(result.infections.mean .> 0)
end

@testitem "estimate_infections with uncertain delays" setup = [TestSetup] begin
    Random.seed!(123)

    n_days = 30
    dates = Date(2024, 1, 1):Day(1):Date(2024, 1, n_days)
    cases = round.(Int, 100 .* exp.(0.05 .* (1:n_days)))
    data = DataFrame(date = collect(dates), confirm = cases)

    # Uncertain generation time: priors on LogNormal params
    uncertain_gt = UncertainDistribution(
        (μ, σ) -> LogNormal(μ, σ),
        [Normal(1.6, 0.1), truncated(Normal(0.5, 0.05); lower = 0.01)],
        14.0
    )

    result = estimate_infections(
        data;
        generation_time = gt_opts(uncertain_gt),
        delays = delay_opts(Dirac(0.0)),
        obs = obs_opts(week_effect = false),
        forecast = forecast_opts(horizon = 0),
        inference = inference_opts(
            samples = 50,
            warmup = 50,
            chains = 1,
            progress = false,
            max_treedepth = 8
        ),
        verbose = false
    )

    @test result isa EpiNow2.EstimateInfectionsResult
    @test nrow(result.rt) > 0
    @test all(result.infections.mean .> 0)
end

@testitem "estimate_infections with fixed truncation" setup = [TestSetup] begin
    Random.seed!(42)

    n_days = 30
    dates = Date(2024, 1, 1):Day(1):Date(2024, 1, n_days)
    cases = round.(Int, 100 .* exp.(0.05 .* (1:n_days)))
    data = DataFrame(date = collect(dates), confirm = cases)

    result = estimate_infections(
        data;
        generation_time = gt_opts(LogNormal(1.6, 0.5)),
        delays = delay_opts(Dirac(0.0)),
        truncation = trunc_opts(LogNormal(0.5, 0.3)),
        obs = obs_opts(week_effect = false),
        forecast = forecast_opts(horizon = 0),
        inference = inference_opts(
            samples = 100,
            warmup = 100,
            chains = 1,
            progress = false,
            max_treedepth = 8
        ),
        verbose = false
    )

    @test result isa EpiNow2.EstimateInfectionsResult
    @test nrow(result.infections) > 0
    @test all(result.infections.mean .> 0)
end

@testitem "estimate_infections with uncertain truncation" setup = [TestSetup] begin
    Random.seed!(42)

    n_days = 30
    dates = Date(2024, 1, 1):Day(1):Date(2024, 1, n_days)
    cases = round.(Int, 100 .* exp.(0.05 .* (1:n_days)))
    data = DataFrame(date = collect(dates), confirm = cases)

    uncertain_trunc = UncertainDistribution(
        (μ, σ) -> LogNormal(μ, σ),
        [Normal(0.5, 0.2), truncated(Normal(0.3, 0.1); lower = 0.01)],
        10.0
    )

    result = estimate_infections(
        data;
        generation_time = gt_opts(LogNormal(1.6, 0.5)),
        delays = delay_opts(Dirac(0.0)),
        truncation = trunc_opts(uncertain_trunc),
        obs = obs_opts(week_effect = false),
        forecast = forecast_opts(horizon = 0),
        inference = inference_opts(
            samples = 50,
            warmup = 50,
            chains = 1,
            progress = false,
            max_treedepth = 8
        ),
        verbose = false
    )

    @test result isa EpiNow2.EstimateInfectionsResult
    @test nrow(result.infections) > 0
    @test all(result.infections.mean .> 0)
end

@testitem "random walk mode" setup = [TestSetup] begin
    result = estimate_infections(
        _test_data();
        generation_time = gt_opts(LogNormal(1.6, 0.5)),
        delays = delay_opts(Dirac(0.0)),
        rt = rt_opts(rw = 7),
        gp = nothing,
        obs = obs_opts(week_effect = false),
        forecast = forecast_opts(horizon = 0),
        inference = _fast_inference(),
        verbose = false
    )
    @test result isa EpiNow2.EstimateInfectionsResult
    @test nrow(result.rt) == 30
    # A breakpoint every 7 days over 30 days gives 4 random walk steps
    @test all(==(4) ∘ length, result.fit.chain[:bp_effects])
end

@testitem "back-calculation estimates infections and Rt" setup = [TestSetup] begin
    result = estimate_infections(
        _test_data();
        generation_time = gt_opts(LogNormal(1.6, 0.5)),
        delays = delay_opts(LogNormal(0.5, 0.5)),
        rt = rt_opts(use_rt = false),
        backcalc = backcalc_opts(rt_window = 3),
        obs = obs_opts(week_effect = false),
        forecast = forecast_opts(horizon = 7),
        inference = _fast_inference(),
        verbose = false
    )
    @test result isa EpiNow2.EstimateInfectionsResult
    @test nrow(result.rt) == 37
    @test all(result.infections.median .> 0)
end

@testitem "back-calculation prior shifts cases earlier as R's create_shifted_cases" begin
    # `create_shifted_cases()` on the first 30 days of R's `example_confirmed`
    # with a shift of 2, a prior window of 14 and a horizon of 7 (seeding days
    # and forecast days included).
    confirm = [
        14, 62, 53, 97, 93, 78, 250, 238, 240, 561, 347, 466, 587, 769, 778,
        1247, 1492, 1797, 977, 2313, 2651, 2547, 3497, 2823, 4000, 3526, 4207,
        5322, 5986, 6557,
    ]
    shifted = EpiNow2._shifted_cases(confirm, 2, 14, 7)
    @test shifted == [
        64, 81, 121, 146, 179, 221, 276, 330, 415, 518, 639, 702, 862, 1034,
        1198, 1431, 1593, 1854, 2072, 2331, 2656, 3147, 3314, 3490, 3675, 3870,
        4075, 4291, 4519, 4759, 5011, 5277, 5557, 5851, 6162, 6489, 6833, 7195,
        7577,
    ]
end

@testitem "log Rt is centred on R_mean over the observed window" setup = [TestSetup] begin
    for (rt, gp) in (
            (rt_opts(), gp_opts()),
            (rt_opts(rw = 7), nothing),
            (rt_opts(rw = 7, future = project), gp_opts()),
        )
        result = estimate_infections(
            _test_data();
            generation_time = gt_opts(LogNormal(1.6, 0.5)),
            rt = rt, gp = gp,
            obs = obs_opts(week_effect = false),
            forecast = forecast_opts(horizon = 7),
            inference = _fast_inference(),
            verbose = false
        )
        R_mean = vec(Array(result.fit.chain[:R_mean]))
        for (i, gq) in enumerate(result.fit.generated_quantities)
            @test mean(gq.log_R[1:30]) ≈ log(R_mean[i]) atol = 1.0e-8
        end
    end
end

@testitem "forecasting with future=project" setup = [TestSetup] begin
    result = estimate_infections(
        _test_data();
        generation_time = gt_opts(LogNormal(1.6, 0.5)),
        delays = delay_opts(Dirac(0.0)),
        rt = rt_opts(future = project),
        obs = obs_opts(week_effect = false),
        forecast = forecast_opts(horizon = 7),
        inference = _fast_inference(),
        verbose = false
    )
    @test nrow(result.rt) == 37  # 30 obs + 7 forecast
end

@testitem "population depletion" setup = [TestSetup] begin
    result = estimate_infections(
        _test_data();
        generation_time = gt_opts(LogNormal(1.6, 0.5)),
        delays = delay_opts(Dirac(0.0)),
        rt = rt_opts(pop = 10000.0, pop_period = pop_all),
        obs = obs_opts(week_effect = false),
        forecast = forecast_opts(horizon = 0),
        inference = _fast_inference(),
        verbose = false
    )
    @test result isa EpiNow2.EstimateInfectionsResult
    @test all(result.infections.mean .> 0)
    # v1.8: result.rt is depletion-adjusted, result.rt_unadjusted is
    # the transmission Rt. With non-trivial depletion they should
    # not be identical (adjusted ≤ unadjusted). Use the median.
    @test :median in propertynames(result.rt_unadjusted)
    @test all(result.rt.median .<= result.rt_unadjusted.median .+ 1.0e-9)
    # Without depletion the two are identical.
    result_nopop = estimate_infections(
        _test_data();
        generation_time = gt_opts(LogNormal(1.6, 0.5)),
        delays = delay_opts(Dirac(0.0)),
        obs = obs_opts(week_effect = false),
        forecast = forecast_opts(horizon = 0),
        inference = _fast_inference(),
        verbose = false
    )
    @test result_nopop.rt.median == result_nopop.rt_unadjusted.median
end

@testitem "depletion-adjusted Rt is infections over infectiousness" setup = [TestSetup] begin
    # R's calculate_Rt defines the adjusted Rt as the realised ratio of new
    # infections to infectiousness, with a 1e-5 floor on infectiousness.
    assembled = EpiNow2.assemble_model(
        EpiNow2.EpiData(_test_data());
        generation_time = gt_opts(LogNormal(1.6, 0.5)),
        delays = delay_opts(Dirac(0.0)), truncation = trunc_opts(),
        rt = rt_opts(pop = 1000.0, pop_period = pop_all),
        backcalc = backcalc_opts(), gp = gp_opts(),
        obs = obs_opts(week_effect = false), forecast = forecast_opts(horizon = 0)
    )
    gt = assembled.model.args.setup.gt_pmf
    # Fix a growing epidemic that reaches a large share of the population,
    # so depletion changes Rt on every draw of the remaining parameters.
    model = EpiNow2.Turing.condition(
        assembled.model; R_mean = 2.0, log_initial_infections = log(20.0)
    )
    gq = model()
    inf = gq.infections
    @test maximum(abs.(gq.R .- gq.R_unadjusted)) > 1.0e-3
    for s in (length(gt) + 1):length(inf)
        infectiousness = sum(inf[s - j] * gt[j] for j in eachindex(gt))
        @test gq.R[s] ≈ inf[s] / (1.0e-5 + infectiousness) rtol = 1.0e-8
    end
end

@testitem "prior-predictive mode" setup = [TestSetup] begin
    result = estimate_infections(
        _test_data();
        generation_time = gt_opts(LogNormal(1.6, 0.5)),
        delays = delay_opts(Dirac(0.0)),
        obs = obs_opts(week_effect = false, likelihood = false),
        forecast = forecast_opts(horizon = 0),
        inference = _fast_inference(),
        verbose = false
    )
    @test result isa EpiNow2.EstimateInfectionsResult
end

@testitem "simulate_infections" setup = [TestSetup] begin
    n = 30
    dates = Date(2024, 1, 1):Day(1):Date(2024, 1, n)
    R_traj = DataFrame(date = collect(dates), R = fill(1.2, n))

    result = simulate_infections(
        R_traj;
        generation_time = gt_opts(LogNormal(1.6, 0.5)),
        delays = delay_opts(Dirac(0.0)),
        obs = obs_opts(family = poisson),
        seed = 42
    )
    @test result isa DataFrame
    @test :infections in propertynames(result)
    @test :reports in propertynames(result)
    @test nrow(result) == n
    @test all(result.infections .> 0)
end

@testitem "epinow end-to-end" setup = [TestSetup] begin
    Random.seed!(42)

    data = example_confirmed()

    result = epinow(
        data;
        generation_time = gt_opts(LogNormal(1.6, 0.5)),
        delays = delay_opts(Dirac(0.0)),
        obs = obs_opts(week_effect = false),
        forecast = forecast_opts(horizon = 7),
        inference = inference_opts(
            samples = 100, warmup = 100, chains = 1, progress = false,
            max_treedepth = 8
        ),
        verbose = false
    )

    @test result isa EpiNow2.EpinowResult
    @test result.estimates isa EpiNow2.EstimateInfectionsResult
    @test nrow(result.estimates.rt) > 60  # obs + forecast
    @test get_predictions(result) == get_predictions(result.estimates)
end

@testitem "result has args field (v1.8 epinowfit parity)" setup = [TestSetup] begin
    Random.seed!(42)
    n_days = 30
    dates = collect(Date(2024, 1, 1):Day(1):Date(2024, 1, n_days))
    cases = round.(Int, 100 .* exp.(0.05 .* (1:n_days)))
    df = DataFrame(date = dates, confirm = cases)

    result = estimate_infections(
        df;
        generation_time = gt_opts(LogNormal(1.6, 0.5)),
        delays = delay_opts(Dirac(0.0)),
        obs = obs_opts(week_effect = false),
        forecast = forecast_opts(horizon = 0),
        inference = inference_opts(
            samples = 20, warmup = 20, chains = 1, progress = false,
            max_treedepth = 8
        ),
        verbose = false,
    )
    @test hasproperty(result, :args)
    @test result.args isa EpiNow2.EstimateInfectionsArgs
    # Round-trip a few key configuration choices
    @test result.args.forecast.horizon == 0
    @test result.args.obs.week_effect == false
    @test result.args.inference.samples == 20
end

@testitem "epinow target_date extends the forecast horizon" setup = [TestSetup] begin
    data = _test_data()
    result = epinow(
        data;
        generation_time = gt_opts(LogNormal(1.6, 0.5)),
        rt = rt_opts(rw = 7), gp = nothing,
        obs = obs_opts(week_effect = false),
        forecast = forecast_opts(horizon = 3),
        target_date = maximum(data.date) + Day(2),
        inference = _fast_inference(),
        verbose = false
    )
    @test result.estimates.args.forecast.horizon == 5
    @test maximum(result.estimates.rt.date) == maximum(data.date) + Day(5)
end

@testitem "composite delays mixing fixed and uncertain parts" setup = [TestSetup] begin
    incubation = UncertainDistribution(
        (μ, σ) -> LogNormal(μ, σ),
        [Normal(1.6, 0.1), truncated(Normal(0.5, 0.05); lower = 0.0)],
        14.0
    )
    reporting = discretise(LogNormal(0.5, 0.3); max = 7)
    delays = delay_opts(incubation + reporting)
    assembled = EpiNow2.assemble_model(
        EpiNow2.EpiData(_test_data());
        generation_time = gt_opts(LogNormal(1.6, 0.5)),
        delays = delays, truncation = trunc_opts(), rt = rt_opts(),
        backcalc = EpiNow2.backcalc_opts(), gp = gp_opts(),
        obs = obs_opts(), forecast = forecast_opts()
    )
    # The placeholder delay PMF convolves the incubation period at its prior
    # means with the fixed reporting delay, so it starts at delay 0 and is
    # as long as both supports combined.
    expected = EpiNow2.convolve_pmfs(
        EpiNow2.discretise_ad(LogNormal(1.6, 0.5), 14), reporting.pmf
    )
    @test assembled.metadata.delay_pmf ≈ expected
    @test length(assembled.metadata.delay_pmf) == 14 + 7 - 1
end

@testitem "future = estimate holds Rt from before the end of the data" setup = [TestSetup] begin
    data = EpiNow2.EpiData(_test_data())
    n_obs = length(data)
    assemble(rt) = EpiNow2.assemble_model(
        data;
        generation_time = gt_opts(discretise(LogNormal(1.6, 0.5); max = 10)),
        delays = delay_opts(Dirac(0.0)), truncation = trunc_opts(), rt = rt,
        backcalc = EpiNow2.backcalc_opts(), gp = nothing,
        obs = obs_opts(), forecast = forecast_opts(horizon = 7)
    )
    # A weekly random walk changes level every 7 days, so a held window
    # shows up as a constant run of breakpoint indices.
    held_from(bps) = findfirst(t -> all(==(bps[t]), bps[t:end]), eachindex(bps))

    fixed = assemble(rt_opts(rw = 7, future = EpiNow2.estimate, fixed_from = 4))
    @test held_from(fixed.model.args.setup.bps) <= n_obs - 4

    # By default R holds Rt from the seeding time before the end.
    default = assemble(rt_opts(rw = 7, future = EpiNow2.estimate))
    seeding = default.metadata.seeding_time
    @test held_from(default.model.args.setup.bps) <= n_obs - seeding
    @test default.model.args.setup.bps[n_obs - seeding - 7] <
        default.model.args.setup.bps[n_obs - seeding]

    latest_fit = assemble(rt_opts(rw = 7, future = EpiNow2.latest))
    @test held_from(latest_fit.model.args.setup.bps) > n_obs - 7
end

@testitem "composite truncation keeps its uncertain part" setup = [TestSetup] begin
    uncertain = UncertainDistribution(
        (μ, σ) -> LogNormal(μ, σ),
        [Normal(0.5, 0.2), truncated(Normal(0.3, 0.1); lower = 0.01)],
        5.0
    )
    fixed = discretise(LogNormal(0.2, 0.3); max = 3)
    assembled = EpiNow2.assemble_model(
        EpiNow2.EpiData(_test_data());
        generation_time = gt_opts(LogNormal(1.6, 0.5)),
        delays = delay_opts(Dirac(0.0)),
        truncation = trunc_opts(uncertain + fixed), rt = rt_opts(),
        backcalc = EpiNow2.backcalc_opts(), gp = gp_opts(),
        obs = obs_opts(), forecast = forecast_opts(horizon = 0)
    )
    @test assembled.model.args.setup.trunc.uncertain == (uncertain,)
    @test assembled.model.args.setup.trunc.fixed_pmf ≈ fixed.pmf
    @test assembled.model() isa NamedTuple
end

@testitem "truncation leaves forecast reports alone" setup = [TestSetup] begin
    assembled = EpiNow2.assemble_model(
        EpiNow2.EpiData(_test_data());
        generation_time = gt_opts(LogNormal(1.6, 0.5)),
        delays = delay_opts(Dirac(0.0)),
        truncation = trunc_opts(LogNormal(0.5, 0.3)), rt = rt_opts(),
        backcalc = EpiNow2.backcalc_opts(), gp = gp_opts(),
        obs = obs_opts(), forecast = forecast_opts(horizon = 7)
    )
    @test assembled.model() isa NamedTuple
end

@testitem "seeding time follows R's get_seeding_time" setup = [TestSetup] begin
    seeding(delay) = EpiNow2.assemble_model(
        EpiNow2.EpiData(_test_data());
        generation_time = gt_opts(discretise(LogNormal(1.6, 0.5); max = 10)),
        delays = delay_opts(delay), truncation = trunc_opts(),
        rt = rt_opts(), backcalc = EpiNow2.backcalc_opts(), gp = gp_opts(),
        obs = obs_opts(), forecast = forecast_opts()
    ).metadata.seeding_time
    # max(round(sum of delay means), maximum generation time, 1)
    @test seeding(Dirac(0.0)) == 9
    @test seeding(LogNormal(1.6, 0.5)) == 9
    @test seeding(LogNormal(2.5, 0.5)) == round(Int, exp(2.5 + 0.5^2 / 2))
    @test seeding(LogNormal(1.6, 0.5) + LogNormal(1.6, 0.5)) ==
        round(Int, 2 * exp(1.6 + 0.5^2 / 2))
    # A truncated parameter prior counts at the untruncated location, as R
    # applies the bound separately: here sdlog = 1, giving a mean of 4.48
    # where the truncated prior's mean (sdlog 1.29) would give 6.23.
    uncertain = UncertainDistribution(
        (μ, σ) -> LogNormal(μ, σ),
        [Normal(1.0, 0.5), truncated(Normal(1.0, 1.0); lower = 0.0)],
        30.0
    )
    @test seeding(uncertain + LogNormal(2.0, 0.5)) ==
        round(Int, exp(1.5) + exp(2.0 + 0.5^2 / 2))
end

@testitem "forecast depletion starts where Rt is held" setup = [TestSetup] begin
    data = EpiNow2.EpiData(_test_data())
    assemble(future) = EpiNow2.assemble_model(
        data;
        generation_time = gt_opts(discretise(LogNormal(1.6, 0.5); max = 10)),
        delays = delay_opts(Dirac(0.0)), truncation = trunc_opts(),
        rt = rt_opts(future = future, pop = 1.0e6),
        backcalc = EpiNow2.backcalc_opts(), gp = gp_opts(),
        obs = obs_opts(), forecast = forecast_opts(horizon = 7)
    )
    held = assemble(EpiNow2.estimate)
    @test held.model.args.setup.pop_start ==
        length(data) - held.metadata.seeding_time
    @test assemble(EpiNow2.latest).model.args.setup.pop_start == length(data)
end

@testitem "returned reports are not truncated" setup = [TestSetup] begin
    assemble(truncation) = EpiNow2.assemble_model(
        EpiNow2.EpiData(_test_data());
        generation_time = gt_opts(LogNormal(1.6, 0.5)),
        delays = delay_opts(Dirac(0.0)), truncation = truncation,
        rt = rt_opts(), backcalc = EpiNow2.backcalc_opts(), gp = gp_opts(),
        obs = obs_opts(), forecast = forecast_opts(horizon = 7)
    ).model
    # A fixed truncation adds no parameters, so the same seed draws the same
    # parameters for both models; only the likelihood should differ.
    Random.seed!(1)
    plain = assemble(trunc_opts())()
    Random.seed!(1)
    truncated_fit = assemble(trunc_opts(LogNormal(0.5, 0.3)))()
    @test truncated_fit.reports ≈ plain.reports
end

@testitem "ForwardDiff chunks cover the parameters in as few passes as allowed" setup = [TestSetup] begin
    dynamicppl = EpiNow2.Turing.DynamicPPL
    dimension(model) = dynamicppl.LogDensityProblems.dimension(
        dynamicppl.LogDensityFunction(
            model, dynamicppl.getlogjoint_internal, dynamicppl.LinkAll()
        )
    )
    assemble(gp) = EpiNow2.assemble_model(
        EpiNow2.EpiData(_test_data());
        generation_time = gt_opts(LogNormal(1.6, 0.5)),
        delays = delay_opts(), truncation = trunc_opts(), rt = rt_opts(),
        backcalc = EpiNow2.backcalc_opts(), gp = gp,
        obs = obs_opts(), forecast = forecast_opts()
    ).model
    chunksize(model) =
        typeof(EpiNow2._resolve_adtype(AutoForwardDiff(), model)).parameters[1]

    small = assemble(gp_opts(basis_prop = 0.2))
    @test dimension(small) <= EpiNow2._MAX_CHUNKSIZE
    @test chunksize(small) == dimension(small)

    large = assemble(gp_opts(basis_prop = 2.0))
    n = dimension(large)
    @test n > EpiNow2._MAX_CHUNKSIZE
    @test chunksize(large) <= EpiNow2._MAX_CHUNKSIZE
    @test cld(n, chunksize(large)) == cld(n, EpiNow2._MAX_CHUNKSIZE)

    chosen = AutoForwardDiff(; chunksize = 4)
    @test EpiNow2._resolve_adtype(chosen, small) === chosen

    # Choosing the chunk size leaves the global RNG where a caller's seed put it
    Random.seed!(1)
    expected = rand()
    Random.seed!(1)
    EpiNow2._resolve_adtype(AutoForwardDiff(), small)
    @test rand() == expected
end

@testitem "sampling starts from draws that have a finite log density on long series" setup = [TestSetup] begin
    n = 120
    data = DataFrame(
        date = collect(Date(2024, 1, 1):Day(1):(Date(2024, 1, 1) + Day(n - 1))),
        confirm = [round(Int, 1000 + 800 * sin(t / 15)) for t in 1:n]
    )
    assembled = EpiNow2.assemble_model(
        EpiNow2.EpiData(data);
        generation_time = gt_opts(Gamma(2.0, 2.0)),
        delays = delay_opts(),
        truncation = trunc_opts(), rt = rt_opts(), backcalc = backcalc_opts(),
        gp = gp_opts(), obs = obs_opts(), forecast = forecast_opts(horizon = 14)
    )
    dynamicppl = EpiNow2.Turing.DynamicPPL
    Random.seed!(1)
    finite = map(1:20) do _
        varinfo = dynamicppl.VarInfo(
            Random.default_rng(), assembled.model, EpiNow2._initial_params(assembled.model)
        )
        isfinite(dynamicppl.getlogjoint(varinfo))
    end
    @test all(finite)
end

@testitem "initial values follow R's create_initial_conditions" setup = [TestSetup] begin
    using Statistics
    using EpiNow2.Turing: @varname, VarName
    uncertain = UncertainDistribution(
        (μ, σ) -> LogNormal(μ, σ),
        [Normal(1.6, 0.2), truncated(Normal(0.5, 0.1); lower = 0.01)], 14.0
    )
    model = EpiNow2.assemble_model(
        EpiNow2.EpiData(_test_data());
        generation_time = gt_opts(uncertain), delays = delay_opts(uncertain),
        truncation = trunc_opts(uncertain), rt = rt_opts(rw = 7),
        backcalc = EpiNow2.backcalc_opts(), gp = gp_opts(), obs = obs_opts(),
        forecast = forecast_opts()
    ).model
    Random.seed!(1)
    draws = [EpiNow2._initial_params(model).params for _ in 1:200]
    @test std(reduce(vcat, [d[@varname(gp_z)] for d in draws])) ≈ 0.1 rtol = 0.1
    @test std(reduce(vcat, [d[@varname(bp_effects)] for d in draws])) ≈ 0.1 rtol = 0.1
    @test all(d -> d[@varname(bp_sd)] >= 0, draws)
    @test all(d -> d[@varname(week_effect)] == fill(1 / 7, 7), draws)
    @test std([d[@varname(log_initial_infections)] for d in draws]) ≈ 1 rtol = 0.15
    # Delay parameters start near their prior means, within their bounds.
    for key in (:gt_params, :delay_params)
        meanlogs = [d[VarName{key}()][1][1] for d in draws]
        @test mean(meanlogs) ≈ 1.6 atol = 0.01
        @test std(meanlogs) ≈ 0.02 rtol = 0.2
    end
    @test all(d -> d[@varname(trunc_params)][2] >= 0.01, draws)
end

@testitem "forecast_infections continues from the observed infections" setup = [TestSetup] begin
    data = _test_data()
    gt = gt_opts(LogNormal(1.6, 0.5))
    delays = delay_opts(LogNormal(1.5, 0.5))
    result = estimate_infections(
        data;
        generation_time = gt, delays = delays,
        obs = obs_opts(week_effect = false),
        inference = _fast_inference(), verbose = false
    )
    R = DataFrame(date = data.date[end] .+ Day.(1:5), R = fill(1.0, 5))
    fc = forecast_infections(result, R; generation_time = gt, delays = delays)
    last_reports = result.reports_expected.median[nrow(data)]
    # The first forecast day is continuous with the fit, not a restart
    # from zero infections.
    @test fc.median[1] > 0.5 * last_reports
end

@testitem "epinow rejects an existing file as target_folder" setup = [TestSetup] begin
    data = _test_data()
    file = tempname()
    write(file, "not a directory")
    @test_throws ArgumentError epinow(data; target_folder = file, verbose = false)
    @test_throws ArgumentError regional_epinow(
        DataFrame(
            date = data.date, confirm = data.confirm, region = "a"
        ); target_folder = file
    )
    rm(file)
end
