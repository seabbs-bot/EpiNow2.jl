@testitem "estimate_secondary" setup = [TestSetup] begin
    Random.seed!(42)

    n_days = 40
    dates = Date(2024, 1, 1):Day(1):(Date(2024, 1, 1) + Day(n_days - 1))
    cases = round.(Int, 100 .* exp.(0.03 .* (1:n_days)))
    deaths = [max(1, round(Int, 0.02 * cases[max(1, i - 5)])) for i in 1:n_days]
    data = DataFrame(date = collect(dates), primary = cases, secondary = deaths)

    result = estimate_secondary(
        data;
        delays = delay_opts(LogNormal(1.5, 0.5)),
        obs = obs_opts(week_effect = false),
        inference = inference_opts(
            samples = 100, warmup = 100, chains = 1, progress = false
        ),
        burn_in = 10,
        verbose = false
    )

    @test result isa EpiNow2.EstimateSecondaryResult
    @test nrow(result.predictions) > 0
    # v1.8 epinowfit parity: args round-trip
    @test result.args isa EpiNow2.EstimateSecondaryArgs
    @test result.args.burn_in == 10
    @test result.args.obs.week_effect == false
end

@testitem "simulate_secondary" setup = [TestSetup] begin
    data = example_confirmed()
    primary = rename(data, :confirm => :primary)

    result = simulate_secondary(
        primary;
        delays = delay_opts(LogNormal(1.5, 0.5)),
        frac = 0.1
    )

    @test result isa DataFrame
    @test :secondary in propertynames(result)
    @test nrow(result) == nrow(data)
    @test all(result.secondary .>= 0)
end

@testitem "calculate_secondary recursion (incidence vs prevalence)" setup = [TestSetup] begin
    scaled = fill(5.0, 15)
    pmf = [0.2, 0.5, 0.3]
    conv = EpiNow2.Convolution(pmf)(scaled)

    # incidence: expected == convolved primary (up to the 1e-6 floor)
    inc = EpiNow2.calculate_secondary(scaled, conv, false, true, true, false, false)
    @test maximum(abs.(inc .- conv)) < 1.0e-5

    # prevalence: occupancy balance Δ = inflow − outflow after the first step
    prev = EpiNow2.calculate_secondary(scaled, conv, true, true, false, true, true)
    @test maximum(abs.(diff(prev) .- (scaled[2:end] .- conv[2:end]))) < 1.0e-5
    @test all(prev .>= 0)
    # must NOT equal the cumulative-outflow-only series (the former bug)
    @test !isapprox(prev, cumsum(conv))
end

@testitem "simulate_secondary prevalence is a stock not cumulative outflow (regression)" setup = [TestSetup] begin
    Random.seed!(11)
    n = 60
    prim = DataFrame(date = Date(2024, 1, 1):Day(1):(Date(2024, 1, 1) + Day(n - 1)), primary = fill(100, n))
    sp = simulate_secondary(
        prim; delays = delay_opts(LogNormal(1.5, 0.5)),
        secondary = secondary_opts(prevalence), frac = 0.3
    )
    # For constant admissions, occupancy (a stock) reaches a bounded steady
    # state rather than growing with the cumulative outflow.
    tail = mean(sp.secondary[(n - 9):n])
    early = mean(sp.secondary[div(n, 2):(div(n, 2) + 9)])
    @test tail < 600                      # nowhere near the runaway cumulative-outflow level
    @test tail > 0.3 * 100                # it is a stock (above one day's inflow)
    @test abs(tail - early) < 0.5 * early # roughly flat, not still climbing like a cumsum
end

@testitem "secondary prevalence mode" setup = [TestSetup] begin
    Random.seed!(42)
    n_days = 40
    dates = Date(2024, 1, 1):Day(1):(Date(2024, 1, 1) + Day(n_days - 1))
    cases = round.(Int, 100 .* exp.(0.03 .* (1:n_days)))
    hosp = [max(1, round(Int, 0.05 * sum(cases[max(1, i - 5):i]))) for i in 1:n_days]
    data = DataFrame(date = collect(dates), primary = cases, secondary = hosp)

    result = estimate_secondary(
        data;
        secondary = secondary_opts(prevalence),
        delays = delay_opts(LogNormal(1.5, 0.5)),
        obs = obs_opts(week_effect = false),
        inference = _fast_inference(),
        burn_in = 10,
        verbose = false
    )
    @test result isa EpiNow2.EstimateSecondaryResult
    @test nrow(result.predictions) > 0
end

@testitem "estimate_secondary samples uncertain delay parameters" setup = [TestSetup] begin
    Random.seed!(42)

    n_days = 40
    dates = Date(2024, 1, 1):Day(1):(Date(2024, 1, 1) + Day(n_days - 1))
    cases = round.(Int, 100 .* exp.(0.03 .* (1:n_days)))
    deaths = [max(1, round(Int, 0.02 * cases[max(1, i - 5)])) for i in 1:n_days]
    data = DataFrame(date = collect(dates), primary = cases, secondary = deaths)

    uncertain = UncertainDistribution(
        (μ, σ) -> LogNormal(μ, σ),
        [Normal(1.5, 0.3), truncated(Normal(0.5, 0.1); lower = 0.0)],
        14.0
    )
    result = estimate_secondary(
        data;
        delays = delay_opts(uncertain),
        obs = obs_opts(week_effect = false),
        inference = inference_opts(
            samples = 100, warmup = 100, chains = 1, progress = false
        ),
        burn_in = 10,
        verbose = false
    )

    sampled = string.(EpiNow2.FlexiChains.parameters(result.fit.chain))
    @test "delay_params" in sampled
    @test nrow(result.predictions) > 0
end

@testitem "forecast_secondary accepts a fitted uncertain delay" setup = [TestSetup] begin
    Random.seed!(42)
    cases = example_confirmed()[1:30, :]
    deaths = [round(Int, 0.1 * cases.confirm[max(1, t - 3)]) for t in 1:30]
    data = DataFrame(date = cases.date, primary = cases.confirm, secondary = deaths)
    uncertain = UncertainDistribution(
        (μ, σ) -> LogNormal(μ, σ),
        [Normal(1.5, 0.3), truncated(Normal(0.5, 0.1); lower = 0.0)],
        14.0
    )
    inference = inference_opts(samples = 50, warmup = 50, chains = 1, progress = false)
    sec = estimate_secondary(
        data; delays = delay_opts(uncertain),
        obs = obs_opts(week_effect = false), burn_in = 7, inference, verbose = false
    )
    inf = estimate_infections(
        cases;
        generation_time = gt_opts(example_generation_time()),
        delays = delay_opts(example_reporting_delay()),
        inference, verbose = false
    )
    @test nrow(forecast_secondary(sec, inf; delays = delay_opts(uncertain))) > 0
end

@testitem "simulate functions refuse uncertain delays" setup = [TestSetup] begin
    uncertain = UncertainDistribution(
        (μ, σ) -> LogNormal(μ, σ),
        [Normal(1.5, 0.3), truncated(Normal(0.5, 0.1); lower = 0.0)],
        14.0
    )
    primary = rename(example_confirmed(), :confirm => :primary)
    @test_throws ArgumentError simulate_secondary(
        primary; delays = delay_opts(uncertain)
    )
    R = DataFrame(date = Date(2024, 1, 1) .+ Day.(0:9), R = fill(1.0, 10))
    @test_throws ArgumentError simulate_infections(
        R; delays = delay_opts(uncertain)
    )
    @test_throws ArgumentError simulate_infections(
        R; generation_time = gt_opts(uncertain)
    )
end

@testitem "calculate_secondary floors after each term as R does" setup = [TestSetup] begin
    # Each step adds `eps` to the carried stock before the two terms.
    eps = 1.0e-6
    prev = EpiNow2.calculate_secondary(
        [5.0, 0.0, 3.0], [0.0, 2.0, 0.0], true, true, false, true, true;
        eps = eps
    )
    @test prev ≈ [5.0 + eps, 3.0 + 2eps, 6.0 + 3eps]
    # An outflow above the stock is floored before the current term is
    # added, so the floor does not act on the sum.
    prev = EpiNow2.calculate_secondary(
        [0.0, 4.0], [0.0, 10.0], true, true, false, true, true; eps = eps
    )
    @test prev[2] ≈ eps + 4.0
end
