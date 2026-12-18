# ── Secondary observation modelling ───────────────────────────────────────

struct SecondaryMetadata
    dates::Vector{Date}
    burn_in::Int
end

"""
    EstimateSecondaryArgs

Captures the configuration arguments passed to `estimate_secondary()`.
Mirrors the `args` field of EpiNow2 R's v1.8 `epinowfit` S3 class.
"""
struct EstimateSecondaryArgs
    secondary::SecondaryOpts
    delays::DelayOpts
    obs::ObsOpts
    inference::InferenceOpts
    burn_in::Int
    CrIs::Vector{Float64}
end

"""
    EstimateSecondaryResult

Result of `estimate_secondary()`.
"""
struct EstimateSecondaryResult
    fit::EpiNow2Fit
    args::EstimateSecondaryArgs
    observations::SecondaryData
    predictions::DataFrame          # posterior predictive (incl. obs noise)
    predictions_expected::DataFrame # latent expected secondary (no obs noise)
    timing::Float64
end

"""
    estimate_secondary(data; secondary, delays, obs, inference, burn_in = 14,
                       CrIs = [0.2, 0.5, 0.9], verbose = true)

Estimate the relationship between a primary and a secondary observation,
e.g. cases and deaths or admissions and bed occupancy: the delay between
them and the fraction of primary observations that lead to secondary ones.

# Arguments
- `data`: a `DataFrame` with `:date`, `:primary` and `:secondary` columns.

# Keyword Arguments
- `secondary`: the secondary model, from [`secondary_opts`](@ref)
  (default: incidence).
- `delays`: prior on the delay from primary to secondary observation, from
  [`delay_opts`](@ref) (default: a lognormal with meanlog 2.5 and sdlog
  0.47). Uncertain parameters are sampled with the rest of the model.
- `obs`: observation model options from [`obs_opts`](@ref).
- `inference`: inference options from [`inference_opts`](@ref).
- `burn_in`: number of initial days left out of the likelihood, while the
  convolution builds up (default 14).
- `CrIs`: credible intervals to summarise (default `[0.2, 0.5, 0.9]`).
- `verbose`: print progress messages (default `true`).

# Returns
An `EstimateSecondaryResult` with the posterior predictive of the secondary
observations in `predictions` (also returned by [`get_predictions`](@ref))
and the posterior samples in `fit`.

# Examples

```julia
using EpiNow2, DataFrames
cases = example_confirmed()[1:30, :]
deaths = [round(Int, 0.1 * cases.confirm[max(1, t - 3)]) for t in 1:30]
data = DataFrame(date = cases.date, primary = cases.confirm, secondary = deaths)
fit = estimate_secondary(
    data;
    obs = obs_opts(week_effect = false),
    burn_in = 7,
    inference = inference_opts(samples = 50, warmup = 50, chains = 1, progress = false),
    verbose = false
)
last(get_predictions(fit), 5)
```
"""
function estimate_secondary(
        data::DataFrame;
        secondary::SecondaryOpts = secondary_opts(),
        delays::DelayOpts = delay_opts(LogNormal(2.5, 0.47)),
        obs::ObsOpts = obs_opts(),
        inference::InferenceOpts = inference_opts(),
        burn_in::Int = 14,
        CrIs::Vector{Float64} = [0.2, 0.5, 0.9],
        verbose::Bool = true
    )
    sec_data = SecondaryData(data)
    n_total = length(sec_data.primary)
    n_obs = n_total - burn_in

    delay = UncertainDelays(delays.dist, delays.weight_prior ? n_obs : 1.0)

    verbose && @info "Estimating secondary observations..." type = secondary.type n_obs

    start_day = Dates.dayofweek(sec_data.date[1])
    frac_prior = obs.scale isa Distribution ? obs.scale : Beta(5.0, 5.0)

    # Values that depend only on the data and options.
    primary = Float64.(sec_data.primary)
    conv_primary = isempty(delay.uncertain) ?
        Convolution(delay.fixed_pmf)(primary) : nothing
    week_idx = obs.week_effect ? mod1.(start_day .+ (0:(n_total - 1)), 7) : nothing

    model = secondary_model(
        primary,
        conv_primary,
        ObsData(sec_data.secondary[(burn_in + 1):end]),
        delay,
        burn_in,
        obs.family,
        secondary,
        week_idx,
        obs.week_length,
        frac_prior
    )

    metadata = SecondaryMetadata(sec_data.date, burn_in)

    t0 = time()
    fit = run_inference(model, metadata, inference)
    elapsed = time() - t0

    verbose && @info "Secondary estimation complete" seconds = round(elapsed, digits = 1)

    # `predictions` is the posterior predictive (latent expectation + observation
    # noise), matching R's `get_predictions()`. The latent mean is kept separately.
    predictions_expected = _summarise_secondary_gq(fit, sec_data.date, CrIs)
    predictions = _summarise_secondary_predictive(
        fit, sec_data.date, CrIs, obs.family
    )

    args = EstimateSecondaryArgs(
        secondary, delays, obs, inference, burn_in, CrIs
    )
    return EstimateSecondaryResult(
        fit, args, sec_data, predictions, predictions_expected, elapsed
    )
end

"""
    simulate_secondary(primary; delays, truncation, obs, secondary, frac = 0.1,
                       day_of_week_effect = nothing)

Simulate secondary observations from primary observations, using the model
of [`estimate_secondary`](@ref) with fixed parameters. Arguments follow R's
`simulate_secondary()`.

# Arguments
- `primary`: a `DataFrame` with `:date` and `:primary` columns. Missing days
  count as zero primary observations, as in R.

# Keyword Arguments
- `delays`: delay from primary to secondary observation, from
  [`delay_opts`](@ref) (default: a lognormal with meanlog 2.5 and sdlog
  0.47). The parameters must be fixed.
- `truncation`: right truncation from [`trunc_opts`](@ref) (default: none).
  Each day's secondary observations are scaled by the share reported by the
  last day, so that simulated data look like data still being reported. The
  parameters must be fixed.
- `obs`: observation model options from [`obs_opts`](@ref). Secondary
  observations are currently always drawn from a Poisson distribution.
- `secondary`: the secondary model, from [`secondary_opts`](@ref) (default:
  incidence).
- `frac`: fraction of primary observations that become secondary
  observations (default 0.1).
- `day_of_week_effect`: non-negative weights for each day of the week, from
  the weekday of the first date (default: no effect), rescaled to average
  one as in R. The length must equal `obs.week_length`, or 1 when
  `obs.week_effect` is `false`.

# Returns
A `DataFrame` with `:date`, `:primary` and `:secondary` columns.

# Examples

```julia
using EpiNow2, DataFrames
cases = example_confirmed()
primary = DataFrame(date = cases.date, primary = cases.confirm)
last(simulate_secondary(primary; frac = 0.05), 5)
```
"""
function simulate_secondary(
        primary::DataFrame;
        delays::DelayOpts = delay_opts(LogNormal(2.5, 0.47)),
        truncation::TruncOpts = trunc_opts(),
        obs::ObsOpts = obs_opts(family = poisson),
        secondary::SecondaryOpts = secondary_opts(),
        frac::Float64 = 0.1,
        day_of_week_effect::Union{Nothing, AbstractVector{<:Real}} = nothing
    )
    dates, filled = _daily_series(primary.date, primary.primary, :primary; fill = 0.0)
    prim = Int.(filled)

    delay_pmf = discretise(_require_fixed(delays.dist, "`delays`")).pmf
    weekly = _simulation_week_effect(day_of_week_effect, obs, dates)
    share = _truncation_share(truncation, length(dates))
    scaled = frac .* Float64.(prim)
    expected = _expected_secondary(secondary, scaled, Convolution(delay_pmf)(scaled))
    expected = share .* weekly .* expected

    sim = [max(0, rand(Poisson(max(e, 1.0e-6)))) for e in expected]

    return DataFrame(date = dates, primary = prim, secondary = sim)
end

"""
    forecast_secondary(sec_result, primary; primary_variable = :reports,
                       delays, secondary, samples = nothing,
                       all_dates = false, CrIs = [0.2, 0.5, 0.9])

Forecast secondary observations by applying the fraction estimated by
[`estimate_secondary`](@ref) to a forecast of the primary observations, as in
R's `forecast_secondary()`. The primary observations the secondary model was
fitted to come before the forecast, so that delayed secondary observations
carry on from the fit instead of starting from nothing.

# Arguments
- `sec_result`: a fit from [`estimate_secondary`](@ref).
- `primary`: the primary observations after the end of the secondary data.
  Either a fit from [`estimate_infections`](@ref) with a forecast horizon
  (its posterior samples of `primary_variable` after the secondary data are
  used), or a `DataFrame` with `:date` and `:value` columns, and optionally
  `:sample` for several trajectories. Without `:sample` the values are
  repeated for each of `samples` samples (default 1000). The dates must run
  on from the secondary data.

# Keyword Arguments
- `primary_variable`: the variable of the infections fit to use as primary
  observations, `:reports` (default) or `:infections`.
- `delays`: delay from primary to secondary observation, from
  [`delay_opts`](@ref) (default: a lognormal with meanlog 2.5 and sdlog
  0.47). Uncertain parameters take their prior means. Use the delay the
  secondary model was fitted with.
- `secondary`: the secondary model, from [`secondary_opts`](@ref) (default:
  incidence).
- `samples`: number of primary samples to forecast from. With more samples
  than available they are resampled with replacement, as in R. The posterior
  draws of the fraction are matched to them in order and recycled.
- `all_dates`: return the secondary observations for all dates, not only the
  forecast (default `false`).
- `CrIs`: credible intervals to summarise (default `[0.2, 0.5, 0.9]`).

# Returns
A summary `DataFrame` of expected secondary observations over the forecast
horizon (or all dates), or an empty `DataFrame` if `primary` is an infections
fit with no forecast.

# Examples

```julia
using EpiNow2, DataFrames
inference = inference_opts(samples = 50, warmup = 50, chains = 1, progress = false)
cases = example_confirmed()[1:30, :]
deaths = [round(Int, 0.1 * cases.confirm[max(1, t - 3)]) for t in 1:30]
data = DataFrame(date = cases.date, primary = cases.confirm, secondary = deaths)
sec = estimate_secondary(
    data; obs = obs_opts(week_effect = false), burn_in = 7, inference, verbose = false
)
inf = estimate_infections(
    cases;
    generation_time = gt_opts(example_generation_time()),
    delays = delay_opts(example_reporting_delay()),
    forecast = forecast_opts(horizon = 7),
    inference, verbose = false
)
forecast_secondary(sec, inf)
```
"""
function forecast_secondary(
        sec_result::EstimateSecondaryResult,
        inf_result::EstimateInfectionsResult;
        primary_variable::Symbol = :reports,
        samples::Union{Int, Nothing} = nothing,
        kwargs...
    )
    last_date = sec_result.observations.date[end]
    forecast = filter(
        r -> r.date > last_date,
        get_samples(inf_result; variable = primary_variable)
    )
    isempty(forecast) && return DataFrame()
    return forecast_secondary(sec_result, forecast; samples, kwargs...)
end

function forecast_secondary(
        sec_result::EstimateSecondaryResult,
        primary::DataFrame;
        delays::DelayOpts = delay_opts(LogNormal(2.5, 0.47)),
        secondary::SecondaryOpts = secondary_opts(),
        samples::Union{Int, Nothing} = nothing,
        all_dates::Bool = false,
        CrIs::Vector{Float64} = [0.2, 0.5, 0.9]
    )
    isnothing(samples) || samples >= 1 || throw(
        ArgumentError("`samples` must be at least 1")
    )
    all(in(propertynames(primary)), (:date, :value)) || throw(
        ArgumentError("`primary` needs `:date` and `:value` columns")
    )
    frac_samples = get_parameters(sec_result)[:frac]

    # One column of primary values per sample, in date order.
    by_sample = if :sample in propertynames(primary)
        [sort(g, :date) for g in groupby(primary, :sample; sort = true)]
    else
        [sort(primary, :date)]
    end
    n = something(samples, length(by_sample) > 1 ? length(by_sample) : 1000)
    picks = if length(by_sample) == 1
        fill(1, n)
    elseif n <= length(by_sample)
        1:n
    else
        rand(eachindex(by_sample), n)
    end
    forecast_dates = Date.(by_sample[1].date)
    all(g -> Date.(g.date) == forecast_dates, by_sample) || throw(
        ArgumentError("Every sample of `primary` must cover the same dates")
    )

    observed = sec_result.observations
    last_date = observed.date[end]
    first_date = forecast_dates[1]
    (
        first_date <= last_date + Day(1) &&
            forecast_dates == first_date:Day(1):forecast_dates[end]
    ) || throw(
        ArgumentError(
            "`primary` dates must be daily and run on from the secondary " *
                "data, which ends on $last_date"
        )
    )
    keep = observed.date .< first_date
    fitted = Float64.(observed.primary[keep])
    dates = vcat(observed.date[keep], forecast_dates)

    delay_pmf = _discretise_at_prior_means(delays.dist).pmf
    mat = stack(enumerate(picks)) do (k, pick)
        scaled = frac_samples[mod1(k, length(frac_samples))] .*
            vcat(fitted, Float64.(by_sample[pick].value))
        _expected_secondary(secondary, scaled, Convolution(delay_pmf)(scaled))
    end

    rows = all_dates ? (1:length(dates)) : ((length(fitted) + 1):length(dates))
    return _matrix_to_summary(mat[rows, :], dates[rows], CrIs)
end

_summarise_secondary_gq(fit::EpiNow2Fit, dates::Vector{Date}, CrIs::Vector{Float64}) =
    _summarise_gq(fit, :expected, dates, CrIs)

_summarise_secondary_predictive(
    fit::EpiNow2Fit, dates::Vector{Date}, CrIs::Vector{Float64}, family::ObsFamily
) = _summarise_gq_predictive(fit, :expected, dates, CrIs, family, :overdispersion)

"""
    get_predictions(result::EstimateSecondaryResult)

Return the posterior predictive of secondary observations (matching R's
`get_predictions()`). For the latent expectation without observation noise,
use `result.predictions_expected`.
"""
get_predictions(result::EstimateSecondaryResult) = result.predictions
