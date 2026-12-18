@testitem "EpiData" setup = [TestSetup] begin
    df = DataFrame(
        date = Date(2024, 1, 1):Day(1):Date(2024, 1, 30),
        confirm = round.(Int, 100 .* exp.(0.05 .* (1:30)))
    )
    ed = EpiNow2.EpiData(df)
    @test length(ed) == 30
end

@testitem "example_confirmed" setup = [TestSetup] begin
    data = example_confirmed()
    @test data isa DataFrame
    @test :date in propertynames(data)
    @test :confirm in propertynames(data)
    @test nrow(data) == 60
    @test all(data.confirm .> 0)
end

@testitem "add_breakpoints" setup = [TestSetup] begin
    dates = collect(Date(2024, 1, 1):Day(1):Date(2024, 1, 5))
    df = DataFrame(date = dates, confirm = [10, 12, 15, 18, 20])
    # No breakpoints: column added, all zero
    out = add_breakpoints(df)
    @test :breakpoints in propertynames(out)
    @test all(out.breakpoints .== 0)
    # Marked breakpoint
    out2 = add_breakpoints(df; dates = [Date(2024, 1, 3)])
    @test out2.breakpoints == [0, 0, 1, 0, 0]
    # Multiple breakpoints
    out3 = add_breakpoints(df; dates = [Date(2024, 1, 2), Date(2024, 1, 5)])
    @test out3.breakpoints == [0, 1, 0, 0, 1]
    # Date not in data → error
    @test_throws ArgumentError add_breakpoints(df; dates = [Date(2030, 1, 1)])
    # Missing :date column → error
    @test_throws ArgumentError add_breakpoints(DataFrame(confirm = [1, 2]))
end

@testitem "fill_missing" setup = [TestSetup] begin
    # Weekly data → daily grid. Auto-detected interval = 7 days, so
    # the start is padded with 6 days, all marked accumulate=true.
    # Each weekly gap contributes 6 more accumulate=true days.
    weekly = DataFrame(
        date = collect(Date(2024, 1, 1):Day(7):Date(2024, 1, 29)),
        confirm = [50, 70, 65, 80, 60],
    )
    out = fill_missing(weekly; missing_dates = :accumulate)
    @test nrow(out) == 29 + 6                       # initial padding
    @test out.date[1] == Date(2023, 12, 26)            # 6 days before first obs
    @test count(out.accumulate) == 6 + 4 * 6         # padding + gaps
    @test out[out.date .== Date(2024, 1, 8), :confirm][1] == 70
    @test ismissing(out[out.date .== Date(2024, 1, 2), :confirm][1])

    # Same but with explicit initial_accumulate=1 (no leading pad)
    out_no_pad = fill_missing(
        weekly; missing_dates = :accumulate,
        initial_accumulate = 1
    )
    @test nrow(out_no_pad) == 29
    @test out_no_pad.date[1] == Date(2024, 1, 1)
    @test count(out_no_pad.accumulate) == 4 * 6      # only gaps

    # The accumulation interval is only detected for missing_dates =
    # :accumulate, so :zero and :ignore do not pad the start.
    out_zero = fill_missing(weekly; missing_dates = :zero)
    @test nrow(out_zero) == 29
    @test !any(out_zero.accumulate)
    @test out_zero[out_zero.date .== Date(2024, 1, 2), :confirm][1] == 0
    out_ignore = fill_missing(weekly; missing_dates = :ignore)
    @test nrow(out_ignore) == 29
    @test !any(out_ignore.accumulate)
    @test ismissing(out_ignore[out_ignore.date .== Date(2024, 1, 2), :confirm][1])

    # initial_accumulate pads the start
    daily = DataFrame(
        date = collect(Date(2024, 1, 1):Day(1):Date(2024, 1, 5)),
        confirm = [10, 12, 15, 18, 20],
    )
    padded = fill_missing(daily; initial_accumulate = 3)
    @test nrow(padded) == 7
    @test padded.date[1] == Date(2023, 12, 30)
    # First two padded days marked accumulate
    @test padded.accumulate[1:2] == [true, true]
    @test padded.accumulate[3:end] == fill(false, 5)

    # missing_obs = :zero on already-present rows
    with_na = DataFrame(
        date = collect(Date(2024, 1, 1):Day(1):Date(2024, 1, 5)),
        confirm = Union{Int, Missing}[10, missing, 15, missing, 20],
    )
    out_obs = fill_missing(with_na; missing_obs = :zero)
    @test out_obs.confirm == [10, 0, 15, 0, 20]

    # Pre-existing accumulate column → error
    bad = DataFrame(
        date = [Date(2024, 1, 1)], confirm = [10],
        accumulate = [false]
    )
    @test_throws ArgumentError fill_missing(bad)
end

@testitem "filter_leading_zeros" setup = [TestSetup] begin
    dates = collect(Date(2024, 1, 1):Day(1):Date(2024, 1, 5))
    df = DataFrame(date = dates, confirm = [0, 0, 5, 7, 9])
    out = filter_leading_zeros(df)
    @test nrow(out) == 3
    @test out.date[1] == Date(2024, 1, 3)
    @test out.confirm == [5, 7, 9]
    # All zero → empty
    df0 = DataFrame(date = dates, confirm = zeros(Int, 5))
    @test nrow(filter_leading_zeros(df0)) == 0
    # First positive is row 1 → no rows dropped
    df_clean = DataFrame(date = dates, confirm = [1, 2, 3, 4, 5])
    @test nrow(filter_leading_zeros(df_clean)) == 5
    # Custom obs column
    df_custom = DataFrame(
        date = dates,
        counts = [0, 0, 0, 4, 8]
    )
    out_c = filter_leading_zeros(df_custom; obs_column = :counts)
    @test nrow(out_c) == 2
end

@testitem "fill_missing by" setup = [TestSetup] begin
    # Each group is filled on the shared date grid, and the interval is
    # detected across groups, as in R.
    dates = collect(Date(2024, 1, 1):Day(7):Date(2024, 1, 15))
    grouped = DataFrame(
        date = repeat(dates; outer = 2),
        region = repeat(["a", "b"]; inner = 3),
        confirm = [5, 6, 7, 50, 60, 70],
    )
    out = fill_missing(
        grouped; missing_dates = :accumulate, by = :region
    )
    @test nrow(out) == 2 * (15 + 6)
    @test names(out)[1:2] == ["date", "region"]
    for g in groupby(out, :region)
        @test nrow(g) == 21
        @test g.date[1] == Date(2023, 12, 26)
        @test count(g.accumulate) == 6 + 2 * 6
        @test g[g.date .== Date(2024, 1, 8), :confirm][1] in (6, 60)
    end

    # A group missing a date is padded rather than dropped.
    ragged = grouped[Not(3), :]
    out_r = fill_missing(
        ragged; missing_dates = :zero, by = [:region]
    )
    @test nrow(out_r) == 2 * 15
    @test count(==(0), skipmissing(out_r.confirm)) > 0
    @test out_r[
        (out_r.region .== "a") .& (out_r.date .== Date(2024, 1, 15)), :confirm,
    ][1] == 0

    # Different intervals across groups are not a fixed frequency.
    mixed = DataFrame(
        date = [
            Date(2024, 1, 1), Date(2024, 1, 8), Date(2024, 1, 1),
            Date(2024, 1, 4),
        ],
        region = ["a", "a", "b", "b"],
        confirm = [1, 2, 3, 4],
    )
    out_m = fill_missing(mixed; missing_dates = :accumulate, by = :region)
    @test out_m.date[1] == Date(2024, 1, 1)

    @test_throws ArgumentError fill_missing(grouped; by = :country)
end

@testitem "filter_leading_zeros by" setup = [TestSetup] begin
    # R only checks that the `by` columns exist and trims globally.
    dates = collect(Date(2024, 1, 1):Day(1):Date(2024, 1, 3))
    df = DataFrame(
        date = repeat(dates; outer = 2),
        region = repeat(["a", "b"]; inner = 3),
        confirm = [0, 0, 1, 0, 2, 3],
    )
    out = filter_leading_zeros(df; by = :region)
    @test out.date == repeat([Date(2024, 1, 2), Date(2024, 1, 3)]; inner = 2)
    @test_throws ArgumentError filter_leading_zeros(df; by = :country)
end

@testitem "forecast_opts accumulate" setup = [TestSetup] begin
    @test forecast_opts().accumulate === nothing
    @test forecast_opts(horizon = 28, accumulate = 7).accumulate == 7
    @test_throws ArgumentError forecast_opts(accumulate = 0)

    pattern = EpiNow2._forecast_accumulate
    daily = fill(false, 10)
    # No accumulation in the data or the options.
    @test pattern(daily, 5, nothing) == vcat(daily, fill(false, 5))
    # Explicit period on daily data.
    @test pattern(daily, 8, 3) ==
        vcat(daily, [true, true, false, true, true, false, true, true])
    # The period is detected from the accumulation in the data.
    weekly = repeat(vcat(fill(true, 6), false), 2)
    @test pattern(weekly, 7, nothing) ==
        vcat(weekly, vcat(fill(true, 6), false))
    # The trailing accumulated days of the data count towards the period.
    partial = vcat(weekly, [true, true])
    @test pattern(partial, 7, nothing)[(end - 6):end] ==
        [true, true, true, true, false, true, true]
    # An explicit period overrides detection, and 1 switches it off.
    @test pattern(weekly, 3, 1) == vcat(weekly, fill(false, 3))
    @test pattern(weekly, 0, 7) == weekly
end
