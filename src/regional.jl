# ── Multi-region estimation ───────────────────────────────────────────────

"""
    RegionalEpinowResult

Result of [`regional_epinow`](@ref). Its fields are `regional`, a `Dict` from
region name to its `EpinowResult` (or the error it raised), or `nothing` if
`:regions` was left out of `output`; `timings`, a `DataFrame` of run times
in seconds by region; and `summary`, the output of
[`regional_summary`](@ref), or `nothing` if `:summary` was left out of
`output` or there was nothing to summarise.
"""
struct RegionalEpinowResult
    regional::Union{Dict{String, Union{EpinowResult, Exception}}, Nothing}
    timings::DataFrame
    summary::Union{NamedTuple, Nothing}
end

const _REGIONAL_OUTPUT = (
    :regions, :summary, :samples, :plots, :latest, :fit, :timing,
    :estimate_infections,
)

"""
    regional_epinow(data; non_zero_points = 7, target_folder = nothing,
                    target_date = nothing,
                    return_output = isnothing(target_folder),
                    output = [:regions, :summary, :samples, :plots, :latest],
                    summary_args = (;), logs = tempdir(), verbose = false,
                    kwargs...)

Run [`epinow`](@ref) for each region in the data, in parallel across Julia
threads (start Julia with `--threads` to use more than one). A region whose
fit fails is reported with a warning and does not stop the others.

# Arguments
- `data`: a `DataFrame` with `:date`, `:confirm` and `:region` columns.

# Keyword Arguments
- `non_zero_points`: minimum number of days with non-zero cases for a region
  to be fitted (default 7); regions with fewer are skipped.
- `target_folder`: directory in which to save each region's results, one
  subdirectory per region and then one per `target_date`, as for
  [`epinow`](@ref). The run times are saved as `runtimes.csv`. `nothing`
  (default) saves nothing. Read the results back with
  [`get_regional_results`](@ref).
- `target_date`: the `Date` the results are labelled and the forecast counts
  from, as for [`epinow`](@ref). `nothing` (default) uses the last date in
  `data`.
- `return_output`: whether to return the result. It defaults to `true` only
  when nothing is saved. `false` returns `nothing`.
- `output`: a vector of symbols choosing the optional output. `:regions`
  returns the result of each region and `:summary` adds
  [`regional_summary`](@ref) across regions. The others are passed to
  [`epinow`](@ref) for every region. Run times are always recorded. An
  unknown symbol is an error.
- `summary_args`: a `NamedTuple` of keyword arguments for
  [`regional_summary`](@ref), for example `(summary_dir = "summary",)`.
- `logs`: directory for the log files of this run, as for [`epinow`](@ref).
  The regional log is `logs/regional-epinow/<date>.log`. `nothing` switches
  the files off.
- `verbose`: print progress messages (default `false`).
- `kwargs...`: passed to [`epinow`](@ref) for every region, e.g.
  `generation_time`, `delays` or `inference`.

# Returns
A [`RegionalEpinowResult`](@ref), or `nothing` if `return_output` is
`false`. `summary(result)` gives the latest estimates of every region with
the probability that Rt is decreasing.

# Examples

```julia
using EpiNow2, DataFrames
cases = example_confirmed()[1:30, :]
data = vcat(
    insertcols(cases, :region => "north"), insertcols(cases, :region => "south")
)
result = regional_epinow(
    data;
    generation_time = gt_opts(example_generation_time()),
    delays = delay_opts(example_reporting_delay()),
    inference = inference_opts(samples = 50, warmup = 50, chains = 1, progress = false)
)
summary(result)
```
"""
function regional_epinow(
        data::DataFrame;
        non_zero_points::Int = 7,
        target_folder::Union{String, Nothing} = nothing,
        target_date::Union{Date, Nothing} = nothing,
        return_output::Bool = isnothing(target_folder),
        output::AbstractVector{Symbol} = [
            :regions, :summary, :samples, :plots, :latest,
        ],
        summary_args::NamedTuple = (;),
        logs::Union{String, Nothing} = tempdir(),
        verbose::Bool = false,
        kwargs...
    )
    :region in propertynames(data) || throw(ArgumentError("Data must have a :region column"))

    _check_target_folder(target_folder)
    out = _check_output(output, _REGIONAL_OUTPUT)
    date = something(target_date, maximum(data.date))
    # What `epinow` can do, and always the run time.
    region_output = collect(union(intersect(out, _EPINOW_OUTPUT), [:timing]))

    return _with_log_file(logs, "regional-epinow", date) do
        regions = unique(data.region)
        n_regions = length(regions)

        @info "Reporting estimates using data up to: $date"
        verbose && @info "Running epinow for $n_regions regions..."

        # Per-index vectors, because concurrent writes to a Dict are not
        # thread safe.
        region_results = Vector{Union{EpinowResult, Exception, Nothing}}(
            nothing, n_regions
        )
        region_timings = fill(NaN, n_regions)

        Threads.@threads for i in 1:n_regions
            region = regions[i]
            region_data = filter(r -> r.region == region, data)

            if sum(region_data.confirm .> 0) < non_zero_points
                @warn "Skipping region $region: insufficient non-zero data points"
                continue
            end

            t0 = time()
            try
                region_results[i] = epinow(
                    select(region_data, Not(:region));
                    target_folder = isnothing(target_folder) ? nothing :
                        joinpath(target_folder, string(region)),
                    target_date = date, return_output = true,
                    output = region_output, logs, verbose = false, kwargs...
                )
            catch e
                @warn "Region $region failed" exception = e
                region_results[i] = e
                isnothing(target_folder) || _save_error(
                    joinpath(target_folder, string(region), string(date)), e
                )
            end
            region_timings[i] = time() - t0
        end

        done = findall(!isnothing, region_results)
        results = Dict{String, Union{EpinowResult, Exception}}(
            string(regions[i]) => region_results[i] for i in done
        )
        timings = DataFrame(
            region = string.(regions[done]), time = region_timings[done]
        )
        isnothing(target_folder) || CSV.write(
            joinpath(mkpath(target_folder), "runtimes.csv"), timings
        )

        summary_out = nothing
        successful = filter(p -> p.second isa EpinowResult, results)
        if :summary in out && !isempty(successful)
            @info "Producing summary"
            try
                summary_out = regional_summary(
                    successful;
                    data = filter(r -> string(r.region) in keys(successful), data),
                    target_date = date, return_output = true, summary_args...
                )
            catch e
                @warn "Errors caught whilst generating summary statistics" exception = e
            end
        end

        return_output || return nothing
        return RegionalEpinowResult(
            :regions in out ? results : nothing, timings, summary_out
        )
    end
end

function _save_error(folder::String, e::Exception)
    mkpath(folder)
    write(joinpath(folder, "error.txt"), sprint(showerror, e))
    return
end

function Base.summary(result::RegionalEpinowResult)
    isnothing(result.regional) && return DataFrame()
    rows = DataFrame[]
    for (region, res) in result.regional
        res isa Exception && continue
        s = summary(res.estimates; type = :snapshot)
        s[!, :region] .= region

        p_dec = prob_decrease(res.estimates)
        s[!, :prob_decrease] .= p_dec
        s[!, :change] .= map_prob_change(p_dec)

        push!(rows, s)
    end
    isempty(rows) && return DataFrame()
    return vcat(rows...)
end

# ── Regional reporting ───────────────────────────────────────────────────

# The folder names under `results_dir`, one per region, as R's `get_regions()`.
_get_regions(results_dir::String) =
    sort(filter(d -> isdir(joinpath(results_dir, d)), readdir(results_dir)))

_regional_results(x::RegionalEpinowResult) = x.regional
_regional_results(x::AbstractDict) = x

"""
    regional_runtimes(regional_output; target_folder = nothing,
                      target_date = nothing, return_output = false)
    regional_runtimes(; target_folder, target_date = nothing,
                      return_output = false)

Run times of each region from [`regional_epinow`](@ref), as EpiNow2's
`regional_runtimes()` does.

# Arguments
- `regional_output`: the result of [`regional_epinow`](@ref), or its
  `regional` field. Regions that failed have no run time and are left out.
  Without it, the times are read from the `runtime.csv` that
  [`epinow`](@ref) saved for each region in `target_folder`.

# Keyword Arguments
- `target_folder`: directory in which to save the times as `runtimes.csv`
  or, when `regional_output` is not given, to read them from.
- `target_date`: the dated folder to read the times from (default
  `"latest"`).
- `return_output`: return the times. It is always `true` when
  `target_folder` is not given, as in R. Default `false`.

# Returns
A `DataFrame` with `:region` and `:time` (seconds) columns, or `nothing`.

# Examples

```julia
using EpiNow2, DataFrames
cases = example_confirmed()[1:30, :]
data = vcat(
    insertcols(cases, :region => "north"), insertcols(cases, :region => "south")
)
result = regional_epinow(
    data;
    generation_time = gt_opts(example_generation_time()),
    delays = delay_opts(example_reporting_delay()),
    inference = inference_opts(samples = 50, warmup = 50, chains = 1, progress = false)
)
regional_runtimes(result; return_output = true)
```
"""
function regional_runtimes(
        regional_output::Union{AbstractDict, RegionalEpinowResult, Nothing} = nothing;
        target_folder::Union{String, Nothing} = nothing,
        target_date::Union{Date, String, Nothing} = nothing,
        return_output::Bool = false
    )
    isnothing(target_folder) && isnothing(regional_output) &&
        throw(
        ArgumentError(
            "Either an output should be passed in or a target folder specified."
        )
    )
    if isnothing(target_folder)
        @info "No target directory specified so returning timings"
        return_output = true
    else
        @info "Saving timings information to : $target_folder"
    end

    timings = if !isnothing(regional_output)
        results = _regional_results(regional_output)
        isnothing(results) && throw(
            ArgumentError("`regional_output` has no regional results")
        )
        regions = sort(
            [r for (r, x) in results if x isa EpinowResult && !isnothing(x.timing)]
        )
        DataFrame(region = regions, time = [results[r].timing for r in regions])
    else
        date = string(something(target_date, "latest"))
        regions = _get_regions(target_folder)
        times = Float64[]
        found = String[]
        for r in regions
            file = joinpath(target_folder, r, date, "runtime.csv")
            isfile(file) || continue
            push!(found, r)
            push!(times, only(CSV.File(file).seconds))
        end
        DataFrame(region = found, time = times)
    end

    isnothing(target_folder) ||
        CSV.write(joinpath(mkpath(target_folder), "runtimes.csv"), timings)
    return return_output ? timings : nothing
end

# One region's numbers for `regional_summary`: its dated series up to the
# last observed date, and the numeric report summary.
function _region_series(est::EstimateInfectionsResult)
    last = est.observations.date[end]
    series = Dict{Symbol, DataFrame}(
        :infections => est.infections, :reports => est.reports,
        :rt => est.rt, :growth_rate => est.growth_rate,
    )
    return Dict(k => filter(r -> r.date <= last, v) for (k, v) in series),
        report_summary(est; return_numeric = true)
end

"""
    regional_summary(regional_output; data, summary_dir = nothing,
                     target_date = nothing, region_scale = "Region",
                     return_output = isnothing(summary_dir))
    regional_summary(; data, results_dir, summary_dir = nothing,
                     target_date = nothing, region_scale = "Region",
                     return_output = isnothing(summary_dir))

Summarise the results of [`regional_epinow`](@ref) across regions, as
EpiNow2's `regional_summary()` does. Use it to make a table that compares
regions and files of their estimates over time.

# Arguments
- `regional_output`: the result of [`regional_epinow`](@ref), or its
  `regional` field. Regions that failed are left out.

# Keyword Arguments
- `data`: a `DataFrame` of the observed cases with `:date`, `:confirm` and
  `:region` columns.
- `results_dir`: instead of `regional_output`, the `target_folder` that
  [`regional_epinow`](@ref) saved to.
- `summary_dir`: directory in which to save the summaries as CSV files
  (`summary_table.csv`, `summary_data.csv`, `rt.csv`, `growth_rate.csv`,
  `cases_by_infection.csv`, `cases_by_report.csv`, `reported_cases.csv` and
  `latest_date.txt`). `nothing` (default) saves nothing.
- `target_date`: with `results_dir`, the dated folder to read (default
  `"latest"`).
- `region_scale`: the name for the region column of the summary table
  (default `"Region"`). The key measures call it in lower case.
- `return_output`: return the summary. Defaults to `true` only when nothing
  is saved.

# Returns
A `NamedTuple`, or `nothing` if `return_output` is `false`, with
- `latest_date`: the last date with non-zero cases in `data`.
- `results`: each region's series of `:infections`, `:reports`, `:rt` and
  `:growth_rate` up to the last observed date.
- `summarised_results`: `table`, a table of the latest estimates by region
  as text, `data`, the same as numbers with the probability of control, and
  `regions_by_inc`, the regions ordered by their latest estimates, highest
  first.
- `summarised_measures`: the `rt`, `growth_rate`, `cases_by_infection` and
  `cases_by_report` series of all regions in one `DataFrame` each.
- `reported_cases`: `data`.

R also returns plots here. Those are not yet available.
In R `Expected change in reports` is an ordered factor and here a string.

# Examples

```julia
using EpiNow2, DataFrames
cases = example_confirmed()[1:30, :]
data = vcat(
    insertcols(cases, :region => "north"), insertcols(cases, :region => "south")
)
result = regional_epinow(
    data;
    generation_time = gt_opts(example_generation_time()),
    delays = delay_opts(example_reporting_delay()),
    inference = inference_opts(samples = 50, warmup = 50, chains = 1, progress = false)
)
regional_summary(result; data).summarised_results.table
```
"""
function regional_summary(
        regional_output::Union{AbstractDict, RegionalEpinowResult, Nothing} = nothing;
        data::DataFrame,
        results_dir::Union{String, Nothing} = nothing,
        summary_dir::Union{String, Nothing} = nothing,
        target_date::Union{Date, String, Nothing} = nothing,
        region_scale::AbstractString = "Region",
        return_output::Bool = isnothing(summary_dir)
    )
    !isnothing(regional_output) && !isnothing(results_dir) &&
        throw(
        ArgumentError(
            "Both `results_dir` and `regional_output` cannot be specified."
        )
    )
    isnothing(regional_output) && isnothing(results_dir) &&
        throw(ArgumentError("One of `results_dir` or `regional_output` is needed."))
    for c in (:date, :confirm, :region)
        c in propertynames(data) ||
            throw(ArgumentError("`data` must have a `:$c` column"))
    end

    if isnothing(summary_dir)
        @info "No summary directory specified so returning summary output"
    else
        @info "Saving summary to : $summary_dir"
    end

    series = Dict{String, Dict{Symbol, DataFrame}}()
    summaries = Dict{String, DataFrame}()
    if isnothing(regional_output)
        date = string(something(target_date, "latest"))
        @info "Extracting results from: $results_dir"
        for (region, res) in get_regional_results(results_dir; date)
            file = joinpath(results_dir, region, date, "summary.csv")
            isfile(file) || continue
            summaries[region] = DataFrame(CSV.File(file))
            last = _last_observed(results_dir, region, date)
            series[region] = Dict(
                k => (isnothing(last) ? v : filter(r -> r.date <= last, v))
                    for (k, v) in res
            )
        end
    else
        for (region, res) in _regional_results(regional_output)
            res isa EpinowResult || continue
            series[region], summaries[region] = _region_series(res.estimates)
        end
    end
    isempty(series) && throw(ArgumentError("There are no regional results to summarise"))

    positive = data.date[data.confirm .> 0]
    latest_date = maximum(positive)

    if !isnothing(summary_dir)
        mkpath(summary_dir)
        write(joinpath(summary_dir, "latest_date.txt"), string(latest_date))
        CSV.write(joinpath(summary_dir, "reported_cases.csv"), data)
    end

    measures = _summarise_key_measures(series, region_scale, summary_dir)
    results = _summarise_results(summaries, region_scale)

    if !isnothing(summary_dir)
        CSV.write(joinpath(summary_dir, "summary_table.csv"), results.table)
        CSV.write(joinpath(summary_dir, "summary_data.csv"), results.data)
    end

    return_output || return nothing
    return (
        latest_date = latest_date, results = series,
        summarised_results = results, summarised_measures = measures,
        reported_cases = data,
    )
end

# The last date a region's data cover, to tell estimates from forecasts when
# reading saved results.
function _last_observed(results_dir, region, date)
    file = joinpath(results_dir, region, date, "reported_cases.csv")
    isfile(file) || return nothing
    return maximum(CSV.File(file; dateformat = "yyyy-mm-dd").date)
end

# Stack the regions' series, with a lower-case region column as in R.
function _summarise_key_measures(series, region_scale, summary_dir)
    type = Symbol(lowercase(region_scale))
    out = Dict{Symbol, DataFrame}()
    for (name, file, digits) in [
            (:rt, "rt", nothing), (:growth_rate, "growth_rate", nothing),
            (:infections, "cases_by_infection", 1),
            (:reports, "cases_by_report", 1),
        ]
        frames = DataFrame[]
        for region in sort(collect(keys(series)))
            df = copy(get(series[region], name, DataFrame()))
            isempty(df) && continue
            if !isnothing(digits)
                for c in propertynames(df)
                    c == :date && continue
                    df[!, c] = round.(df[!, c]; digits)
                end
            end
            insertcols!(df, 1, type => region)
            push!(frames, df)
        end
        out[name] = isempty(frames) ? DataFrame() :
            sort!(reduce(vcat, frames; cols = :union), [type, :date])
        isnothing(summary_dir) ||
            CSV.write(joinpath(summary_dir, "$file.csv"), out[name])
    end
    return (
        rt = out[:rt], growth_rate = out[:growth_rate],
        cases_by_infection = out[:infections], cases_by_report = out[:reports],
    )
end

const _SUMMARY_MEASURES = [
    "New infections per day", "Expected change in reports",
    "Effective reproduction no.", "Rate of growth",
    "Doubling/halving time (days)",
]

function _summarise_results(summaries, region_scale)
    regions = sort(collect(keys(summaries)))
    scale = Symbol(region_scale)

    table = DataFrame(scale => regions)
    for m in _SUMMARY_MEASURES
        table[!, Symbol(m)] = [
            only(summaries[r].estimate[summaries[r].measure .== m])
                for r in regions
        ]
    end

    numeric = DataFrame[]
    for r in regions
        s = summaries[r]
        control = only(s.prob_control[s.measure .== "Expected change in reports"])
        for m in (_SUMMARY_MEASURES[1], _SUMMARY_MEASURES[3])
            row = s[s.measure .== m, :]
            keep = Not([:measure, :estimate, :prob_control])
            df = select(row, keep)
            insertcols!(df, 1, :region => r, :metric => m)
            df[!, Symbol("Expected change in reports")] .=
                map_prob_change(Float64(control))
            df[!, :prob_control] .= control
            push!(numeric, df)
        end
    end
    data = reduce(vcat, numeric)
    # R ranks on the median of both metrics together.
    by_inc = unique(sort(data, :median; rev = true).region)
    data.region = Vector{String}(data.region)
    return (table = table, data = data, regions_by_inc = by_inc)
end
