@testitem "inference methods return the same output as NUTS" setup = [TestSetup] begin
    using Pathfinder
    data = _test_data()
    fit(; kwargs...) = estimate_infections(
        data;
        generation_time = gt_opts(LogNormal(1.6, 0.5)),
        delays = delay_opts(Dirac(0.0)),
        obs = obs_opts(week_effect = false),
        forecast = forecast_opts(horizon = 0),
        inference = inference_opts(;
            samples = 200, warmup = 100, chains = 1, seed = 1, progress = false,
            max_treedepth = 8, kwargs...
        ),
        verbose = false
    )
    reference = fit()
    rt_mean(res) = mean(res.rt.median)

    @testset "$name" for (name, kwargs) in [
            (:vb, (; sampler = :vb)),
            (:laplace, (; sampler = laplace)),
            (:pathfinder, (; sampler = :pathfinder)),
            (:nuts_pathfinder_init, (; init_method = :pathfinder)),
        ]
        res = fit(; kwargs...)
        @test res isa EpiNow2.EstimateInfectionsResult
        for field in (:infections, :reports, :rt)
            @test names(getfield(res, field)) == names(getfield(reference, field))
            @test size(getfield(res, field)) == size(getfield(reference, field))
        end
        @test isapprox(rt_mean(res), rt_mean(reference); atol = 0.3)
    end
end

@testitem "approximate methods draw `samples` in one chain" setup = [TestSetup] begin
    using Pathfinder
    for sampler in (:vb, :laplace, :pathfinder)
        res = estimate_infections(
            _test_data();
            generation_time = gt_opts(LogNormal(1.6, 0.5)),
            delays = delay_opts(Dirac(0.0)),
            obs = obs_opts(week_effect = false),
            forecast = forecast_opts(horizon = 0),
            inference = inference_opts(;
                sampler, samples = 60, chains = 4, seed = 1, progress = false
            ),
            verbose = false
        )
        @test res.fit.chain isa EpiNow2.VNChain
        @test size(res.fit.chain, 1) == 60
        @test size(res.fit.chain, 2) == 1
    end
end

@testitem "pathfinder needs Pathfinder.jl" setup = [TestSetup] begin
    @test_throws ArgumentError EpiNow2._pathfinder_draws(
        nothing, inference_opts(), nothing, 10
    )
end
