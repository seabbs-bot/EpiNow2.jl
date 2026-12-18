@testitem "simulate_infections day_of_week_effect follows R" setup = [TestSetup] begin
    n = 28
    R = DataFrame(date = Date(2024, 1, 1) .+ Day.(0:(n - 1)), R = fill(1.0, n))
    gt = gt_opts(LogNormal(1.6, 0.5))
    # Mondays to Sundays: the last day of the week reports nothing.
    sim = simulate_infections(
        R; generation_time = gt, initial_infections = 1000.0,
        day_of_week_effect = [1, 1, 1, 1, 1, 1, 0], seed = 1
    )
    sundays = dayofweek.(sim.date) .== 7
    @test all(sim.reports[sundays] .== 0)
    @test all(sim.reports[.!sundays] .> 0)
    # R rejects an effect that does not match the week length.
    @test_throws ArgumentError simulate_infections(
        R; generation_time = gt, day_of_week_effect = [1, 1, 1]
    )
    @test_throws ArgumentError simulate_infections(
        R; generation_time = gt, day_of_week_effect = [1, 1, 1],
        obs = obs_opts(family = poisson, week_length = 3, week_effect = false)
    )
    @test_throws ArgumentError simulate_infections(
        R; generation_time = gt, day_of_week_effect = [1, 1, 1, 1, 1, 1, -1]
    )
    # A custom week length is honoured.
    sim3 = simulate_infections(
        R; generation_time = gt, initial_infections = 1000.0, seed = 1,
        day_of_week_effect = [1, 1, 0],
        obs = obs_opts(family = poisson, week_length = 3)
    )
    @test all(sim3.reports[3:3:end] .== 0)
end

@testitem "simulate_infections truncation scales recent reports" setup = [TestSetup] begin
    n = 30
    R = DataFrame(date = Date(2024, 1, 1) .+ Day.(0:(n - 1)), R = fill(1.0, n))
    args = (
        generation_time = gt_opts(LogNormal(1.6, 0.5)),
        initial_infections = 1.0e5, seed = 1,
    )
    plain = simulate_infections(R; args...)
    trunc = simulate_infections(R; args..., truncation = trunc_opts(LogNormal(1.0, 0.5)))
    @test trunc.infections == plain.infections
    @test trunc.reports[1] ≈ plain.reports[1] rtol = 0.05
    @test trunc.reports[end] < 0.5 * plain.reports[end]
    @test_throws ArgumentError simulate_infections(
        R; truncation = trunc_opts(
            UncertainDistribution(
                (m, s) -> LogNormal(m, s), [Normal(1.0, 0.1), Normal(0.5, 0.1)], 10.0
            )
        )
    )
end

@testitem "simulate_infections seeding_time sets the seeding history" setup = [TestSetup] begin
    n = 10
    R = DataFrame(date = Date(2024, 1, 1) .+ Day.(0:(n - 1)), R = fill(2.0, n))
    args = (generation_time = gt_opts(LogNormal(1.6, 0.5)), initial_infections = 100.0)
    short = simulate_infections(R; args..., seeding_time = 1)
    long = simulate_infections(R; args..., seeding_time = 14)
    # A longer growing seed has more past infections, so more infectiousness.
    @test long.infections[1] > short.infections[1]
    @test_throws ArgumentError simulate_infections(R; args..., seeding_time = 0)
end

@testitem "simulate_infections pop_period and pop_floor" setup = [TestSetup] begin
    n = 20
    R = DataFrame(date = Date(2024, 1, 1) .+ Day.(0:(n - 1)), R = fill(3.0, n))
    args = (generation_time = gt_opts(LogNormal(1.6, 0.5)), initial_infections = 100.0)
    none = simulate_infections(R; args...)
    # Without a forecast period, `pop_forecast` leaves the trajectory undepleted.
    forecast = simulate_infections(R; args..., pop = 5000.0)
    all = simulate_infections(R; args..., pop = 5000.0, pop_period = pop_all)
    @test forecast.infections == none.infections
    @test sum(all.infections) < sum(none.infections)
    @test sum(all.infections) < 5000.0 + 1.0
    # The floor keeps susceptibles from reaching zero.
    floored = simulate_infections(
        R; args..., pop = 1000.0, pop_period = pop_all, pop_floor = 500.0
    )
    @test sum(floored.infections) > sum(
        simulate_infections(R; args..., pop = 1000.0, pop_period = pop_all).infections
    )
    @test_throws ArgumentError simulate_infections(R; pop_period = pop_all)
end

@testitem "simulate_infections fills missing dates and scales" setup = [TestSetup] begin
    dates = Date(2024, 1, 1) .+ Day.([0, 1, 2, 5, 6])
    R = DataFrame(date = dates, R = [1.0, 1.0, 1.0, 2.0, 2.0])
    sim = simulate_infections(R; generation_time = gt_opts(LogNormal(1.6, 0.5)), seed = 1)
    @test sim.date == Date(2024, 1, 1) .+ Day.(0:6)
    full = DataFrame(date = sim.date, R = [1.0, 1.0, 1.0, 1.0, 1.0, 2.0, 2.0])
    @test simulate_infections(
        full; generation_time = gt_opts(LogNormal(1.6, 0.5)), seed = 1
    ).infections == sim.infections
    @test_throws ArgumentError simulate_infections(
        DataFrame(date = dates, R = [1.0, 1.0, -1.0, 2.0, 2.0])
    )
    half = simulate_infections(
        full; generation_time = gt_opts(LogNormal(1.6, 0.5)), seed = 1,
        initial_infections = 1.0e5, obs = obs_opts(family = poisson, scale = 0.5)
    )
    @test half.reports[end] ≈ 0.5 * half.infections[end] rtol = 0.1
end

@testitem "simulate_secondary day_of_week_effect, truncation and date filling" setup = [TestSetup] begin
    n = 28
    dates = Date(2024, 1, 1) .+ Day.(0:(n - 1))
    primary = DataFrame(date = dates, primary = fill(10_000, n))
    delays = delay_opts(LogNormal(1.0, 0.5))
    sim = simulate_secondary(
        primary; delays, day_of_week_effect = [1, 1, 1, 1, 1, 1, 0], frac = 0.5
    )
    @test all(sim.secondary[dayofweek.(sim.date) .== 7] .== 0)
    @test_throws ArgumentError simulate_secondary(
        primary; delays, day_of_week_effect = [1, 2]
    )
    plain = simulate_secondary(primary; delays, frac = 0.5)
    trunc = simulate_secondary(primary; delays, frac = 0.5, truncation = trunc_opts(LogNormal(1.0, 0.5)))
    @test trunc.secondary[end] < 0.5 * plain.secondary[end]
    @test trunc.secondary[10] ≈ plain.secondary[10] rtol = 0.1
    gaps = primary[[1, 2, 5, 6], :]
    filled = simulate_secondary(gaps; delays)
    @test filled.date == dates[1:6]
    @test filled.primary == [10_000, 10_000, 0, 0, 10_000, 10_000]
end

@testitem "forecast_infections R handling" setup = [TestSetup] begin
    Random.seed!(1)
    data = _test_data()
    gt = gt_opts(LogNormal(1.6, 0.5))
    delays = delay_opts(LogNormal(1.5, 0.5))
    fit = estimate_infections(
        data; generation_time = gt, delays,
        obs = obs_opts(week_effect = false),
        forecast = forecast_opts(horizon = 5),
        inference = _fast_inference(), verbose = false
    )
    after = data.date[end] .+ Day.(1:5)
    # `R = nothing` re-uses the posterior Rt over the fitted horizon.
    fc = forecast_infections(fit; generation_time = gt, delays)
    @test fc.date == after
    @test all(fc.median .> 0)
    # NaN keeps the posterior Rt at that position; explicit values override it.
    mixed = forecast_infections(
        fit, [NaN, NaN, 0.5, 0.5, 0.5]; generation_time = gt, delays
    )
    @test mixed.median[1:2] ≈ fc.median[1:2]
    @test mixed.median[5] < fc.median[5]
    @test_throws ArgumentError forecast_infections(
        fit, fill(NaN, 7); generation_time = gt, delays
    )
    # A fitted horizon does not leak into the history of the forecast.
    R = DataFrame(date = after, value = fill(1.0, 5))
    from_end = forecast_infections(fit, R; generation_time = gt, delays)
    @test from_end.date == after
    @test from_end.median[1] > 0.5 * fit.reports_expected.median[nrow(data)]
    @test_throws ArgumentError forecast_infections(
        fit, DataFrame(date = after .+ Day(2), R = fill(1.0, 5));
        generation_time = gt, delays
    )
    # `samples` resamples the posterior, and a `sample` column gives one Rt each.
    @test nrow(
        forecast_infections(fit, R; generation_time = gt, delays, samples = 17)
    ) == 5
    per_sample = DataFrame(
        date = repeat(after, 3), sample = repeat(1:3; inner = 5),
        value = repeat([0.5, 1.0, 2.0]; inner = 5)
    )
    ps = forecast_infections(fit, per_sample; generation_time = gt, delays)
    @test ps.sd[5] > 0
end

@testitem "forecast_secondary primary, variable, samples and all_dates" setup = [TestSetup] begin
    Random.seed!(2)
    cases = example_confirmed()[1:30, :]
    deaths = [round(Int, 0.1 * cases.confirm[max(1, t - 3)]) for t in 1:30]
    data = DataFrame(date = cases.date, primary = cases.confirm, secondary = deaths)
    inference = inference_opts(
        samples = 50, warmup = 50, chains = 1, progress = false, max_treedepth = 8
    )
    delays = delay_opts(LogNormal(1.0, 0.5))
    sec = estimate_secondary(
        data; delays, obs = obs_opts(week_effect = false), burn_in = 7, inference,
        verbose = false
    )
    after = data.date[end] .+ Day.(1:5)
    flat = DataFrame(date = after, value = fill(150.0, 5))
    fc = forecast_secondary(sec, flat; delays, samples = 30)
    @test fc.date == after
    # The fitted primary series is kept, so the first day is not a cold start.
    @test fc.median[1] > 0.3 * data.secondary[end]
    all_fc = forecast_secondary(sec, flat; delays, samples = 30, all_dates = true)
    @test all_fc.date == vcat(data.date, after)
    @test all_fc.median[(end - 4):end] ≈ fc.median rtol = 0.5
    per_sample = DataFrame(
        date = repeat(after, 2), sample = repeat(1:2; inner = 5),
        value = vcat(fill(50.0, 5), fill(500.0, 5))
    )
    @test nrow(forecast_secondary(sec, per_sample; delays)) == 5
    @test_throws ArgumentError forecast_secondary(
        sec, DataFrame(date = after .+ Day(3), value = fill(1.0, 5)); delays
    )
    inf = estimate_infections(
        cases; generation_time = gt_opts(example_generation_time()),
        delays = delay_opts(example_reporting_delay()),
        forecast = forecast_opts(horizon = 7), inference, verbose = false
    )
    for variable in (:reports, :infections)
        out = forecast_secondary(sec, inf; delays, primary_variable = variable, samples = 20)
        @test nrow(out) == 7
    end
end
