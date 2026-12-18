# ── Main entry points ─────────────────────────────────────────────────────

"""
    estimate_infections(data; generation_time, delays, truncation, rt,
                        backcalc, gp, obs, forecast, inference, CrIs,
                        verbose)

Estimate infections, the time-varying reproduction number and the growth
rate from reported cases, using a renewal equation (or back-calculation)
with delays from infection to report, an observation model and an
approximate Gaussian process prior.

# Arguments
- `data`: a `DataFrame` with `:date` and `:confirm` columns. Optional columns
  are `:accumulate` (see [`fill_missing`](@ref)) and `:breakpoints` (see
  [`add_breakpoints`](@ref)).

# Keyword Arguments
- `generation_time`: generation time options from [`gt_opts`](@ref).
- `delays`: delays from infection to report, from [`delay_opts`](@ref).
- `truncation`: right truncation of recent data, from
  [`trunc_opts`](@ref).
- `rt`: reproduction number options from [`rt_opts`](@ref).
- `backcalc`: back-calculation options from [`backcalc_opts`](@ref).
- `gp`: Gaussian process options from [`gp_opts`](@ref), or `nothing` to
  switch the Gaussian process off (for example with a random walk).
- `obs`: observation model options from [`obs_opts`](@ref).
- `forecast`: forecast options from [`forecast_opts`](@ref).
- `inference`: inference options from [`inference_opts`](@ref).
- `CrIs`: credible intervals to summarise (default `[0.2, 0.5, 0.9]`).
- `verbose`: print progress messages (default `true`).

# Returns
An `EstimateInfectionsResult` with posterior summaries by date in its
`infections`, `reports`, `rt` and `growth_rate` fields and the posterior
samples in `fit`. Use `summary(result)` for the latest estimates and
[`get_samples`](@ref) for the samples.

# Examples

```julia
using EpiNow2
fit = estimate_infections(
    example_confirmed()[1:30, :];
    generation_time = gt_opts(example_generation_time()),
    delays = delay_opts(
        discretise(example_incubation_period() + example_reporting_delay())
    ),
    rt = rt_opts(rw = 7),
    gp = nothing,
    inference = inference_opts(samples = 50, warmup = 50, chains = 1, progress = false),
    verbose = false
)
summary(fit)
```
"""
function estimate_infections(
        data::DataFrame;
        generation_time::GTOpts = gt_opts(),
        delays::DelayOpts = delay_opts(),
        truncation::TruncOpts = trunc_opts(),
        rt::RtOpts = rt_opts(),
        backcalc::BackcalcOpts = backcalc_opts(),
        gp::Union{GPOpts, Nothing} = gp_opts(),
        obs::ObsOpts = obs_opts(),
        forecast::ForecastOpts = forecast_opts(),
        inference::InferenceOpts = inference_opts(),
        CrIs::Vector{Float64} = [0.2, 0.5, 0.9],
        verbose::Bool = true
    )
    epi_data = EpiData(data)

    verbose && @info "Assembling model..." n_obs = length(epi_data)

    assembled = assemble_model(
        epi_data;
        generation_time, delays, truncation,
        rt, backcalc, gp, obs, forecast
    )

    verbose && @info "Running inference..." sampler = inference.sampler

    t0 = time()
    fit = run_inference(assembled.model, assembled.metadata, inference)
    elapsed = time() - t0

    verbose && @info "Inference complete" seconds = round(elapsed, digits = 1)

    gp_rho = _chain_vector(fit, :gp_rho)
    isnothing(gp_rho) || check_gp_lengthscale(gp_rho, assembled.metadata)

    args = EstimateInfectionsArgs(
        generation_time, delays, truncation, rt, backcalc, gp, obs,
        forecast, inference, CrIs,
    )
    return build_result(fit, epi_data, args, elapsed; CrIs)
end

# What `epinow()` can save and return, named as in R's `output`.
const _EPINOW_OUTPUT = (
    :samples, :plots, :latest, :fit, :timing, :estimate_infections,
)

# R matches `output` loosely and drops what it does not know. A typo would
# then silently remove an output, so unknown names are an error here.
function _check_output(output, supported)
    unknown = setdiff(output, supported)
    isempty(unknown) ||
        throw(
        ArgumentError(
            "Unsupported `output`: $(join(unknown, ", ")). " *
                "Supported: $(join(supported, ", "))"
        )
    )
    return Set{Symbol}(output)
end

"""
    epinow(data; generation_time, delays, truncation, rt, backcalc, gp, obs,
           forecast, inference, CrIs, target_folder = nothing,
           target_date = nothing, return_output = isnothing(target_folder),
           output = [:samples, :plots, :latest, :fit, :timing,
                     :estimate_infections],
           plot_args = (;), logs = tempdir(), verbose)

Estimate infections, the time-varying reproduction number and the growth
rate, and forecast reported cases. A wrapper around
[`estimate_infections`](@ref) that can also save the results, for use in
production where a fit is run on a schedule.

# Arguments
- `data`: a `DataFrame` with `:date` and `:confirm` columns, as for
  [`estimate_infections`](@ref).

# Keyword Arguments
- `generation_time`, `delays`, `truncation`, `rt`, `backcalc`, `gp`, `obs`,
  `forecast`, `inference`, `CrIs`, `verbose`: as for
  [`estimate_infections`](@ref).
- `target_folder`: directory in which to save results; `nothing` (default)
  saves nothing. They go in a subfolder named for `target_date`, as in R:
  the summaries of infections, reports, Rt and growth rate
  (`infections.csv`, `reports.csv`, `rt.csv`, `growth_rate.csv`), the
  input data (`reported_cases.csv`) and the report summary (`summary.csv`).
- `target_date`: the `Date` the forecast horizon counts from. When it lies
  after the last date in `data`, the horizon is extended so the forecast
  still reaches `forecast.horizon` days beyond it, as in R. `nothing`
  (default) counts from the last date in `data`.
- `return_output`: whether to return the result. It defaults to `true` only
  when nothing is saved, so a scheduled run does not hold the fit in memory.
  `false` returns `nothing`.
- `output`: a vector of symbols choosing the optional output.
  `:samples` saves the posterior samples (`samples.csv`) and `:fit` saves
  the posterior draws of the scalar parameters (`fit.csv`).
  `:plots` draws [`report_plots`](@ref) with `plot_args` and saves them as
  PNG files, which needs CairoMakie to be loaded and is skipped otherwise.
  `:timing` records the run time in the result and in `runtime.csv`.
  `:latest` copies the saved results into a `latest` folder next to the
  dated one. `:estimate_infections` is accepted for R compatibility. The
  fit is always in the returned result, as in R. All are on by default,
  and an unknown symbol is an error. Nothing is saved without
  `target_folder`.
- `plot_args`: a `NamedTuple` of keyword arguments for
  [`report_plots`](@ref), for example `(CrI = 0.5,)`.
- `logs`: directory for the log file of this run, `logs/epinow/<date>.log`.
  Messages logged during the run, such as warnings, are copied to it as well
  as to the active logger. `nothing` switches the file off. Defaults to the
  temporary directory.

# Returns
An `EpinowResult` whose `estimates` field holds the
`EstimateInfectionsResult`, or `nothing` if `return_output` is `false`.

# Examples

```julia
using EpiNow2
result = epinow(
    example_confirmed()[1:30, :];
    generation_time = gt_opts(example_generation_time()),
    delays = delay_opts(example_reporting_delay()),
    inference = inference_opts(samples = 50, warmup = 50, chains = 1, progress = false),
    verbose = false
)
summary(result)
```
"""
function epinow(
        data::DataFrame;
        generation_time::GTOpts = gt_opts(),
        delays::DelayOpts = delay_opts(),
        truncation::TruncOpts = trunc_opts(),
        rt::RtOpts = rt_opts(),
        backcalc::BackcalcOpts = backcalc_opts(),
        gp::Union{GPOpts, Nothing} = gp_opts(),
        obs::ObsOpts = obs_opts(),
        forecast::ForecastOpts = forecast_opts(),
        inference::InferenceOpts = inference_opts(),
        CrIs::Vector{Float64} = [0.2, 0.5, 0.9],
        target_folder::Union{String, Nothing} = nothing,
        target_date::Union{Date, Nothing} = nothing,
        return_output::Bool = isnothing(target_folder),
        output::AbstractVector{Symbol} = collect(_EPINOW_OUTPUT),
        plot_args::NamedTuple = (;),
        logs::Union{String, Nothing} = tempdir(),
        verbose::Bool = true
    )
    _check_target_folder(target_folder)
    out = _check_output(output, _EPINOW_OUTPUT)
    date = something(target_date, maximum(data.date))

    return _with_log_file(logs, "epinow", date) do
        t0 = time()
        verbose && @info "Producing optional output" output = sort!(collect(out))
        folders = _setup_target_folder(target_folder, date)
        isnothing(folders) || CSV.write(
            joinpath(folders.dated, "reported_cases.csv"), data
        )

        # Forecast `forecast.horizon` days beyond the target date rather than
        # beyond the last date in the data, as R's `update_horizon()` does.
        if !isnothing(target_date) && forecast.horizon != 0
            forecast = ForecastOpts(;
                horizon = forecast.horizon +
                    Dates.value(target_date - maximum(data.date)),
                accumulate = forecast.accumulate,
            )
        end

        estimates = estimate_infections(
            data;
            generation_time, delays, truncation,
            rt, backcalc, gp, obs, forecast, inference, CrIs, verbose
        )

        elapsed = time() - t0
        result = EpinowResult(
            estimates, nothing, :timing in out ? elapsed : nothing
        )

        if !isnothing(folders)
            _save_results(
                result, folders.dated;
                samples = :samples in out, fit = :fit in out
            )
            if :plots in out
                plots = _report_plots(estimates, plot_args)
                isnothing(plots) || _save_plots(plots, folders.dated)
            end
            if :timing in out
                CSV.write(
                    joinpath(folders.dated, "runtime.csv"),
                    DataFrame(seconds = elapsed)
                )
            end
            :latest in out && _copy_to_latest(folders.dated, folders.latest)
        end

        return return_output ? result : nothing
    end
end

# An existing file cannot hold results, so fail before fitting rather than
# when saving, as R's `epinow()` does.
function _check_target_folder(folder)
    !isnothing(folder) && isfile(folder) &&
        throw(ArgumentError("`target_folder` is not a directory: $folder"))
    return
end

# R saves a run in `<folder>/<target_date>` and can copy it to
# `<folder>/latest`, so that older runs are kept and the newest is easy to
# find.
function _setup_target_folder(folder::String, date::Date)
    dated = joinpath(folder, string(date))
    mkpath(dated)
    return (dated = dated, latest = joinpath(folder, "latest"))
end
_setup_target_folder(::Nothing, ::Date) = nothing

function _copy_to_latest(dated::String, latest::String)
    rm(latest; recursive = true, force = true)
    cp(dated, latest)
    return
end

function _save_results(
        result::EpinowResult, folder::String;
        samples::Bool = false, fit::Bool = false
    )
    mkpath(folder)
    est = result.estimates
    for (name, df) in [
            ("infections", est.infections), ("reports", est.reports),
            ("rt", est.rt), ("growth_rate", est.growth_rate),
        ]
        isempty(df) || CSV.write(joinpath(folder, "$name.csv"), df)
    end
    report_summary(est; return_numeric = true, target_folder = folder)
    samples && CSV.write(joinpath(folder, "samples.csv"), get_samples(est))
    fit && CSV.write(
        joinpath(folder, "fit.csv"), DataFrame(get_parameters(est))
    )
    return
end

# `report_plots` has a method only once a plotting backend is loaded.
function _report_plots(estimates, plot_args)
    hasmethod(report_plots, Tuple{EstimateInfectionsResult}) || return nothing
    return report_plots(estimates; plot_args...)
end

_save_plots(plots, folder) = nothing

# ── Logging ──────────────────────────────────────────────────────────────

# Sends each message to two loggers, so that a run's log file is written
# without taking over the user's logger.
struct _TeeLogger{A <: AbstractLogger, B <: AbstractLogger} <: AbstractLogger
    a::A
    b::B
end

CoreLogging.min_enabled_level(l::_TeeLogger) =
    min(CoreLogging.min_enabled_level(l.a), CoreLogging.min_enabled_level(l.b))
CoreLogging.catch_exceptions(::_TeeLogger) = true
function CoreLogging.shouldlog(l::_TeeLogger, args...)
    return CoreLogging.shouldlog(l.a, args...) ||
        CoreLogging.shouldlog(l.b, args...)
end
function CoreLogging.handle_message(l::_TeeLogger, level, args...; kwargs...)
    for x in (l.a, l.b)
        CoreLogging.shouldlog(x, level, args[2:4]...) &&
            CoreLogging.handle_message(x, level, args...; kwargs...)
    end
    return
end

struct _FileLogger <: AbstractLogger
    io::IO
    lock::ReentrantLock
end

CoreLogging.min_enabled_level(::_FileLogger) = CoreLogging.Info
CoreLogging.shouldlog(::_FileLogger, args...) = true
CoreLogging.catch_exceptions(::_FileLogger) = true
function CoreLogging.handle_message(
        l::_FileLogger, level, message, _module, group, id, file, line;
        kwargs...
    )
    extra = join(("$k=$v" for (k, v) in kwargs), " ")
    lock(l.lock) do
        println(l.io, "[", level, " ", Dates.now(), "] ", message, " ", extra)
        flush(l.io)
    end
    return
end

# Runs `f` with its log messages also appended to `<logs>/<name>/<date>.log`,
# the layout R's `setup_default_logging()` uses.
function _with_log_file(f, logs::Union{String, Nothing}, name::String, date)
    isnothing(logs) && return f()
    dir = joinpath(logs, name)
    mkpath(dir)
    return open(joinpath(dir, "$date.log"), "a") do io
        logger = _TeeLogger(
            CoreLogging.current_logger(), _FileLogger(io, ReentrantLock())
        )
        CoreLogging.with_logger(f, logger)
    end
end
