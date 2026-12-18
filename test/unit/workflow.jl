@testsnippet WorkflowSetup begin
    using EpiNow2
    using DataFrames
    using Dates
    using EpiNow2: CSV

    _wf_args() = (
        generation_time = gt_opts(example_generation_time()),
        delays = delay_opts(example_reporting_delay()),
        rt = rt_opts(rw = 7), gp = nothing,
        forecast = forecast_opts(horizon = 3),
        inference = inference_opts(
            samples = 30, warmup = 30, chains = 1, seed = 1, progress = false,
            max_treedepth = 6
        ),
    )

    _wf_data() = example_confirmed()[1:25, :]

    _wf_regional_data() = vcat(
        insertcols(_wf_data(), :region => "north"),
        insertcols(_wf_data(), :region => "south"),
    )
end

@testitem "epinow saves by target_date and honours output" setup = [WorkflowSetup] begin
    data = _wf_data()
    folder = mktempdir()
    logs = mktempdir()
    date = maximum(data.date)
    result = epinow(
        data; _wf_args()..., target_folder = folder, logs,
        verbose = false, return_output = true
    )
    @test result isa EpiNow2.EpinowResult
    @test result.timing isa Float64
    dated = joinpath(folder, string(date))
    for f in (
            "infections.csv", "reports.csv", "rt.csv", "growth_rate.csv",
            "reported_cases.csv", "summary.csv", "samples.csv", "fit.csv",
            "runtime.csv",
        )
        @test isfile(joinpath(dated, f))
    end
    # `latest` is a copy of the dated results.
    @test isfile(joinpath(folder, "latest", "rt.csv"))
    @test read(joinpath(folder, "latest", "rt.csv")) ==
        read(joinpath(dated, "rt.csv"))
    @test isfile(joinpath(logs, "epinow", "$date.log"))
    saved = CSV.read(joinpath(dated, "summary.csv"), DataFrame)
    @test saved.measure == EpiNow2._SUMMARY_MEASURES
    @test "prob_control" in names(saved)

    # Leaving out optional output saves less and drops the timing.
    folder2 = mktempdir()
    returned = epinow(
        data; _wf_args()..., target_folder = folder2, logs = nothing,
        verbose = false, output = [:timing], return_output = false
    )
    @test returned === nothing
    dated2 = joinpath(folder2, string(date))
    @test isfile(joinpath(dated2, "rt.csv"))
    @test isfile(joinpath(dated2, "runtime.csv"))
    @test !isfile(joinpath(dated2, "samples.csv"))
    @test !isfile(joinpath(dated2, "fit.csv"))
    @test !isdir(joinpath(folder2, "latest"))

    # A target date after the data labels the folder and keeps `accumulate`.
    folder3 = mktempdir()
    later = date + Day(2)
    res3 = epinow(
        data; _wf_args()..., target_folder = folder3, logs = nothing,
        target_date = later, output = Symbol[], return_output = true,
        verbose = false
    )
    @test isdir(joinpath(folder3, string(later)))
    @test res3.timing === nothing
    @test !isfile(joinpath(folder3, string(later), "runtime.csv"))

    # Nothing is saved or returned unless asked for.
    @test epinow(
        data; _wf_args()..., logs = nothing, verbose = false,
        target_folder = nothing, return_output = false
    ) === nothing
end

@testitem "epinow output validation" setup = [WorkflowSetup] begin
    @test_throws ArgumentError epinow(
        _wf_data(); output = [:sample], verbose = false
    )
    @test_throws ArgumentError regional_epinow(
        _wf_regional_data(); output = [:summry]
    )
end

@testitem "epinow copies log messages to the logs folder" setup = [WorkflowSetup] begin
    using Logging
    logs = mktempdir()
    date = Date(2024, 1, 1)
    EpiNow2._with_log_file(logs, "epinow", date) do
        @info "a message" value = 3
        @debug "not logged"
    end
    text = read(joinpath(logs, "epinow", "2024-01-01.log"), String)
    @test occursin("a message", text)
    @test occursin("value=3", text)
    @test !occursin("not logged", text)
    # `nothing` switches the file off.
    @test EpiNow2._with_log_file(() -> 1, nothing, "epinow", date) == 1
end

@testitem "report_summary" setup = [WorkflowSetup] begin
    fit = estimate_infections(_wf_data(); _wf_args()..., verbose = false)
    out = report_summary(fit)
    @test names(out) == ["measure", "estimate"]
    @test out.measure == EpiNow2._SUMMARY_MEASURES
    @test all(occursin(" -- ", e) for e in out.estimate[[1, 3, 4, 5]])
    @test out.estimate[2] in
        ["Increasing", "Likely increasing", "Stable", "Likely decreasing", "Decreasing"]

    num = report_summary(fit; return_numeric = true)
    @test num.estimate == out.estimate
    @test "median" in names(num) && "lower_90" in names(num)
    prob = num.prob_control[2]
    @test 0 <= prob <= 1
    @test out.estimate[2] == map_prob_change(prob)
    @test all(ismissing, num.prob_control[[1, 3, 4, 5]])
    # Doubling time is log(2) over the growth rate, to two significant figures.
    growth = num.median[4]
    @test num.median[5] ≈ round(log(2) / growth; sigdigits = 2)
    # The infections are whole numbers.
    @test num.median[1] == trunc(num.median[1])

    # The long-format method works on any date's summary.
    date = fit.observations.date[end - 3]
    @test report_summary(fit; date) isa DataFrame

    folder = mktempdir()
    report_summary(fit; target_folder = folder)
    @test isfile(joinpath(folder, "summary.csv"))
end

@testitem "regional_epinow output, summary and runtimes" setup = [WorkflowSetup] begin
    data = _wf_regional_data()
    folder = mktempdir()
    logs = mktempdir()
    date = maximum(data.date)
    result = regional_epinow(
        data; _wf_args()..., target_folder = folder, logs,
        return_output = true
    )
    @test result isa EpiNow2.RegionalEpinowResult
    @test sort(collect(keys(result.regional))) == ["north", "south"]
    @test sort(result.timings.region) == ["north", "south"]
    @test all(result.timings.time .> 0)
    @test isfile(joinpath(folder, "runtimes.csv"))
    @test isfile(joinpath(folder, "north", string(date), "rt.csv"))
    @test isfile(joinpath(folder, "south", "latest", "rt.csv"))
    @test isfile(joinpath(logs, "regional-epinow", "$date.log"))

    s = result.summary
    @test s.latest_date == date
    table = s.summarised_results.table
    @test table.Region == ["north", "south"]
    @test names(table)[2:end] == EpiNow2._SUMMARY_MEASURES
    sdata = s.summarised_results.data
    @test sort(unique(sdata.metric)) ==
        ["Effective reproduction no.", "New infections per day"]
    @test sort(s.summarised_results.regions_by_inc) == ["north", "south"]
    @test nrow(sdata) == 4
    @test "prob_control" in names(sdata)
    @test names(s.summarised_measures.rt)[1] == "region"
    @test sort(unique(s.summarised_measures.rt.region)) == ["north", "south"]
    # Forecast dates are not part of the key measures.
    @test maximum(s.summarised_measures.rt.date) == date
    @test s.summarised_measures.cases_by_infection.median ==
        round.(s.summarised_measures.cases_by_infection.median; digits = 1)

    # The same summary can be rebuilt from the saved results.
    from_dir = regional_summary(; data, results_dir = folder)
    @test from_dir.summarised_results.table == table
    @test from_dir.summarised_measures.rt.median ≈ s.summarised_measures.rt.median

    # Saved summaries.
    sdir = mktempdir()
    @test regional_summary(result; data, summary_dir = sdir) === nothing
    for f in (
            "summary_table.csv", "summary_data.csv", "rt.csv",
            "growth_rate.csv", "cases_by_infection.csv",
            "cases_by_report.csv", "reported_cases.csv", "latest_date.txt",
        )
        @test isfile(joinpath(sdir, f))
    end
    @test read(joinpath(sdir, "latest_date.txt"), String) == string(date)

    # Run times.
    # Without a folder the times are returned, as in R.
    times = regional_runtimes(result)
    @test times.region == ["north", "south"]
    @test regional_runtimes(result; target_folder = mktempdir()) === nothing
    from_files = regional_runtimes(; target_folder = folder, return_output = true)
    @test from_files.region == ["north", "south"]
    @test all(from_files.time .> 0)
    @test_throws ArgumentError regional_runtimes()
    @test_throws ArgumentError regional_summary(; data)
    @test_throws ArgumentError regional_summary(
        result; data, results_dir = folder
    )
end

@testitem "regional_epinow output and summary_args" setup = [WorkflowSetup] begin
    data = _wf_regional_data()
    sdir = mktempdir()
    # No summary and no regions: only the timings are returned.
    bare = regional_epinow(
        data; _wf_args()..., logs = nothing, output = Symbol[]
    )
    @test bare.regional === nothing
    @test bare.summary === nothing
    @test nrow(bare.timings) == 2

    kept = regional_epinow(
        data; _wf_args()..., logs = nothing, output = [:regions, :summary],
        summary_args = (region_scale = "Area", summary_dir = sdir)
    )
    @test names(kept.summary.summarised_results.table)[1] == "Area"
    @test isfile(joinpath(sdir, "summary_table.csv"))
    @test "area" in names(kept.summary.summarised_measures.rt)

    # A saved run returns nothing unless asked.
    @test regional_epinow(
        data; _wf_args()..., logs = nothing, target_folder = mktempdir(),
        output = [:timing]
    ) === nothing
end
