# ── Utility functions ─────────────────────────────────────────────────────

"""
    growth_to_R(r, gt_pmf)

Convert an exponential growth rate to a reproduction number, using
`R = 1 / M(-r)` where `M` is the moment generating function of the
generation time. The inverse of [`R_to_growth`](@ref).

# Arguments
- `r`: the daily exponential growth rate.
- `gt_pmf`: generation time probability mass function, with `gt_pmf[i]` the
  probability of a generation time of `i` days.

# Examples

```julia
using EpiNow2
growth_to_R(0.1, [0.2, 0.5, 0.3])
```
"""
growth_to_R(r, gt_pmf) = growth_gain(Recurrence(gt_pmf), r)

"""
    convert_to_logmean(mean, sd)

Convert the mean and standard deviation of a distribution on the natural
scale to the log-mean (`meanlog`) of a lognormal distribution with those
moments. Mirrors EpiNow2's `convert_to_logmean()`.

# Arguments
- `mean`: mean on the natural scale.
- `sd`: standard deviation on the natural scale.

# Examples

```julia
using EpiNow2
convert_to_logmean(5.2, 2.8)
```
"""
convert_to_logmean(mean, sd) = log(mean^2 / sqrt(sd^2 + mean^2))

"""
    convert_to_logsd(mean, sd)

Convert the mean and standard deviation of a distribution on the natural
scale to the log-standard deviation (`sdlog`) of a lognormal distribution
with those moments. Mirrors EpiNow2's `convert_to_logsd()`.

# Arguments
- `mean`: mean on the natural scale.
- `sd`: standard deviation on the natural scale.

# Examples

```julia
using EpiNow2
convert_to_logsd(5.2, 2.8)
```
"""
convert_to_logsd(mean, sd) = sqrt(log(1 + (sd^2 / mean^2)))

"""
    add_breakpoints(data; dates = Date[])

Add breakpoints to the given dates. Returns a copy of `data` with a
`:breakpoints` column that is 1 on each of `dates` and 0 otherwise; an
existing `:breakpoints` column is kept and `dates` are added to it. Mirrors
EpiNow2's `add_breakpoints()`. Breakpoints allow a step change in Rt (see
[`rt_opts`](@ref)).

# Arguments
- `data`: a `DataFrame` with a `:date` column.

# Keyword Arguments
- `dates`: dates at which to add breakpoints. Each must be in `data`.

# Examples

```julia
using EpiNow2, Dates
data = example_confirmed()
bp = add_breakpoints(data; dates = [Date(2024, 3, 15)])
bp[13:17, :]
```
"""
function add_breakpoints(data::DataFrame; dates::AbstractVector{Date} = Date[])
    :date in propertynames(data) ||
        throw(ArgumentError("`data` must have a `:date` column"))
    out = copy(data)
    if !(:breakpoints in propertynames(out))
        out.breakpoints = zeros(Int, nrow(out))
    end
    if !isempty(dates)
        missing_dates = setdiff(dates, out.date)
        isempty(missing_dates) ||
            throw(
            ArgumentError(
                "Breakpoint date(s) not found in data: $(missing_dates)"
            )
        )
        for d in dates
            out.breakpoints[out.date .== d] .= 1
        end
    end
    return out
end

"""
    fill_missing(data; missing_dates = :ignore, missing_obs = :ignore,
                 initial_accumulate = nothing, obs_column = :confirm,
                 by = nothing)

Fill missing dates and observations in count data. Returns a copy of `data`
on a complete daily grid with an `:accumulate` column for
[`estimate_infections`](@ref): a row with `accumulate = true` has its
expected count added to the next row's rather than being observed on its
own. Mirrors EpiNow2's `fill_missing()`.

# Arguments
- `data`: a `DataFrame` with a `:date` column and the `obs_column`.

# Keyword Arguments
- `missing_dates`: what to do with dates absent from `data`: `:ignore`
  (default) adds them as missing, `:accumulate` adds them flagged as
  accumulated into the next observation, `:zero` adds them with a count of 0.
- `missing_obs`: what to do with dates present in `data` but with a missing
  count, with the same options as `missing_dates`.
- `initial_accumulate`: number of days the first observation covers,
  itself included. The data are extended back so that the days before it are
  accumulated into it. If `nothing` (default), `missing_dates = :accumulate`
  and the data have a single fixed interval of more than one day, that
  interval is used. It is not detected for other `missing_dates` options.
- `obs_column`: name of the column holding the counts (default `:confirm`).
- `by`: a column name, or vector of names, that identify separate series
  such as regions. Every combination of their values is put on the same
  date grid, so a series that lacks a date is padded rather than dropped.
  A fixed reporting interval is only detected when every series has the
  same one. Other columns are dropped, as without `by`. `nothing` (default)
  treats `data` as one series.

# Examples

```julia
using EpiNow2, DataFrames, Dates
weekly = DataFrame(
    date = Date(2024, 1, 1):Day(7):Date(2024, 1, 29),
    confirm = [50, 70, 65, 80, 60]
)
fill_missing(weekly; missing_dates = :accumulate)
```
"""
function fill_missing(
        data::DataFrame;
        missing_dates::Symbol = :ignore,
        missing_obs::Symbol = :ignore,
        initial_accumulate::Union{Int, Nothing} = nothing,
        obs_column::Symbol = :confirm,
        by::Union{Symbol, AbstractVector{Symbol}, Nothing} = nothing,
    )
    by_cols = _by_columns(by)
    :date in propertynames(data) ||
        throw(ArgumentError("`data` must have a `:date` column"))
    obs_column in propertynames(data) ||
        throw(ArgumentError("`data` must have a `:$obs_column` column"))
    _check_by_columns(data, by_cols)
    :accumulate in propertynames(data) &&
        throw(
        ArgumentError(
            "`data` already has an `accumulate` column"
        )
    )
    missing_dates in (:ignore, :accumulate, :zero) ||
        throw(
        ArgumentError(
            "`missing_dates` must be :ignore, :accumulate, or :zero"
        )
    )
    missing_obs in (:ignore, :accumulate, :zero) ||
        throw(
        ArgumentError(
            "`missing_obs` must be :ignore, :accumulate, or :zero"
        )
    )

    sorted = sort(data, :date)

    # A fixed reporting interval above one day means the padded start-up days
    # must accumulate into the first observation. Only detected when
    # accumulating missing dates, as in R. With `by`, every series must share
    # the interval.
    init = initial_accumulate
    if isnothing(init) && missing_dates == :accumulate && nrow(sorted) > 1
        diffs = unique(
            reduce(
                vcat,
                [
                    diff(g.date) for g in
                        groupby(sorted, by_cols; skipmissing = false)
                ]; init = Day[]
            )
        )
        if length(diffs) == 1 && Dates.value(diffs[1]) > 1
            init = Dates.value(diffs[1])
        end
    end
    init_n = isnothing(init) ? 1 : init
    init_n >= 1 ||
        throw(ArgumentError("`initial_accumulate` must be ≥ 1"))

    start = sorted.date[1] - Day(init_n - 1)
    full_dates = collect(start:Day(1):sorted.date[end])
    levels = [sort(unique(sorted[!, c])) for c in by_cols]
    combos = vec(collect(Iterators.product(levels...)))

    key(row) = (row.date, Tuple(row[c] for c in by_cols)...)
    obs_lookup = Dict(key(r) => r[obs_column] for r in eachrow(sorted))

    obs_eltype = eltype(sorted[!, obs_column])
    n = length(full_dates) * length(combos)

    out = DataFrame(date = repeat(full_dates; inner = length(combos)))
    for (j, c) in enumerate(by_cols)
        out[!, c] = [
            combos[k][j] for _ in full_dates for k in eachindex(combos)
        ]
    end
    out[!, obs_column] = Vector{Union{obs_eltype, Missing}}(undef, n)
    out.accumulate = falses(n)

    for (i, row) in enumerate(eachrow(out))
        k = key(row)
        if haskey(obs_lookup, k)
            v = obs_lookup[k]
            out[i, obs_column] = v
            if ismissing(v)
                if missing_obs == :zero
                    out[i, obs_column] = zero(obs_eltype)
                elseif missing_obs == :accumulate
                    out.accumulate[i] = true
                end
            end
        elseif missing_dates == :zero
            out[i, obs_column] = zero(obs_eltype)
        elseif missing_dates == :accumulate
            out[i, obs_column] = missing
            out.accumulate[i] = true
        else  # :ignore: the row is already added, so restore it as missing
            out[i, obs_column] = missing
        end
    end

    # The padded start-up days roll into the first observation rather than
    # being dropped from the likelihood.
    if !isnothing(init)
        out.accumulate .|= out.date .< sorted.date[1]
    end

    return out
end

_by_columns(::Nothing) = Symbol[]
_by_columns(by::Symbol) = [by]
_by_columns(by::AbstractVector{Symbol}) = collect(by)

function _check_by_columns(data::DataFrame, by_cols::Vector{Symbol})
    for c in by_cols
        c in propertynames(data) ||
            throw(ArgumentError("`data` must have a `:$c` column"))
    end
    return
end

"""
    filter_leading_zeros(data; obs_column = :confirm, by = nothing)

Drop the rows before the first non-zero count. Mirrors EpiNow2's
`filter_leading_zeros()`.

# Arguments
- `data`: a `DataFrame` with a `:date` column and the `obs_column`.

# Keyword Arguments
- `obs_column`: name of the column holding the counts (default `:confirm`).
- `by`: a column name, or vector of names, that identify separate series.
  As in R, they are only checked to exist. The cut-off is the first date
  with a non-zero count in any series, so every series keeps the same dates
  and rows of zeros after that date stay.

# Examples

```julia
using EpiNow2, DataFrames, Dates
data = DataFrame(date = Date(2024, 1, 1) .+ Day.(0:4), confirm = [0, 0, 3, 0, 5])
filter_leading_zeros(data)
```
"""
function filter_leading_zeros(
        data::DataFrame;
        obs_column::Symbol = :confirm,
        by::Union{Symbol, AbstractVector{Symbol}, Nothing} = nothing,
    )
    :date in propertynames(data) ||
        throw(ArgumentError("`data` must have a `:date` column"))
    obs_column in propertynames(data) ||
        throw(ArgumentError("`data` must have a `:$obs_column` column"))
    _check_by_columns(data, _by_columns(by))
    sorted = sort(data, :date)
    first_pos = findfirst(
        x -> !ismissing(x) && x > 0,
        sorted[!, obs_column]
    )
    isnothing(first_pos) && return DataFrame(sorted[1:0, :])
    return DataFrame(sorted[sorted.date .>= sorted.date[first_pos], :])
end

"""
    map_prob_change(prob_decrease)

Describe the posterior probability that Rt is below 1 in words, as
EpiNow2's `map_prob_change()` does:

- below 0.05: "Increasing"
- below 0.4: "Likely increasing"
- below 0.6: "Stable"
- below 0.95: "Likely decreasing"
- otherwise: "Decreasing"

# Arguments
- `prob_decrease`: probability that Rt is below 1, e.g. from
  [`prob_decrease`](@ref).

# Examples

```julia
using EpiNow2
map_prob_change(0.8)
```
"""
function map_prob_change(prob_decrease::Float64)
    return if prob_decrease < 0.05
        "Increasing"
    elseif prob_decrease < 0.4
        "Likely increasing"
    elseif prob_decrease < 0.6
        "Stable"
    elseif prob_decrease < 0.95
        "Likely decreasing"
    else
        "Decreasing"
    end
end

"""
    prob_decrease(result; date = nothing)

Posterior probability that Rt is below 1 on a given date.

# Arguments
- `result`: a fit from [`estimate_infections`](@ref) or [`epinow`](@ref).

# Keyword Arguments
- `date`: the date to evaluate; `nothing` (default) uses the last date of
  the data. Returns `NaN` if the date has no Rt estimate.

# Examples

```julia
using EpiNow2
fit = estimate_infections(
    example_confirmed()[1:30, :];
    generation_time = gt_opts(example_generation_time()),
    delays = delay_opts(example_reporting_delay()),
    inference = inference_opts(samples = 50, warmup = 50, chains = 1, progress = false),
    verbose = false
)
prob_decrease(fit)
```
"""
function prob_decrease(result::EstimateInfectionsResult; date = nothing)
    samples = get_samples(result; variable = :R)
    target_date = isnothing(date) ? result.observations.date[end] : date
    rt_samples = filter(r -> r.date == target_date, samples)
    isempty(rt_samples) && return NaN
    return mean(rt_samples.value .< 1.0)
end

prob_decrease(result::EpinowResult; kwargs...) =
    prob_decrease(result.estimates; kwargs...)

"""
    simulate_infections(R_trajectory; generation_time, delays, truncation, obs,
                        day_of_week_effect = nothing, initial_infections = 100.0,
                        seeding_time = nothing, pop = 0.0,
                        pop_period = pop_forecast, pop_floor = 1.0,
                        seed = nothing)

Simulate infections and reported cases from a given Rt trajectory. Infections
follow the renewal equation deterministically; reports are then drawn from
the observation model. No inference is done. Arguments follow R's
`simulate_infections()`.

# Arguments
- `R_trajectory`: a `DataFrame` with `:date` and `:R` columns. Missing days
  carry the last Rt forward, as in R.

# Keyword Arguments
- `generation_time`: generation time options from [`gt_opts`](@ref)
  (default: a lognormal with meanlog 1.6 and sdlog 0.5).
- `delays`: delay options from [`delay_opts`](@ref) (default: no delay). The
  parameters must be fixed.
- `truncation`: right truncation from [`trunc_opts`](@ref) (default: none).
  Each day's reports are scaled by the share reported by the end of the
  trajectory, so that simulated data look like data still being reported. The
  parameters must be fixed.
- `obs`: observation model options from [`obs_opts`](@ref) (default:
  Poisson). With `negbin`, the overdispersion `phi` is fixed at 5. A fixed
  `scale` multiplies the reports.
- `day_of_week_effect`: non-negative weights for each day of the week, from
  the weekday of the first date (default: no effect). They are rescaled to
  average one, as R does. The length must equal `obs.week_length`, or 1 when
  `obs.week_effect` is `false`, so that a mismatch cannot silently change the
  week.
- `initial_infections`: number of infections on the last seeding day
  (default 100).
- `seeding_time`: number of days of exponentially growing infections that
  seed the renewal equation (default: one less than the generation time
  length). Longer seeding gives the first days more infectiousness.
- `pop`: susceptible population size for depletion; 0 (default) means none.
- `pop_period`: [`pop_forecast`](@ref) (default) or [`pop_all`](@ref). As in
  R, a simulation has no forecast period, so `pop_forecast` applies no
  depletion and only `pop_all` depletes the trajectory.
- `pop_floor`: lower bound on the susceptibles (default 1), which stops the
  pool reaching zero.
- `seed`: random seed, or `nothing` (default).

# Returns
A `DataFrame` with `:date`, `:infections` and `:reports` columns.

# Examples

```julia
using EpiNow2, DataFrames, Dates
R = DataFrame(date = Date(2024, 1, 1) .+ Day.(0:29), R = [fill(1.3, 15); fill(0.8, 15)])
simulate_infections(
    R;
    generation_time = gt_opts(example_generation_time()),
    delays = delay_opts(example_reporting_delay()),
    seed = 1
)
```
"""
function simulate_infections(
        R_trajectory::DataFrame;
        generation_time::GTOpts = gt_opts(LogNormal(1.6, 0.5)),
        delays::DelayOpts = delay_opts(),
        truncation::TruncOpts = trunc_opts(),
        obs::ObsOpts = obs_opts(family = poisson),
        day_of_week_effect::Union{Nothing, AbstractVector{<:Real}} = nothing,
        initial_infections::Float64 = 100.0,
        seeding_time::Union{Int, Nothing} = nothing,
        pop::Float64 = 0.0,
        pop_period::PopPeriod = pop_forecast,
        pop_floor::Float64 = 1.0,
        seed::Union{Int, Nothing} = nothing
    )
    initial_infections >= 0 || throw(
        ArgumentError("`initial_infections` must be non-negative")
    )
    pop >= 0 || throw(ArgumentError("`pop` must be non-negative"))
    pop_floor >= 0 || throw(ArgumentError("`pop_floor` must be non-negative"))
    (pop_period == pop_all && pop == 0) && throw(
        ArgumentError("`pop_period = pop_all` but `pop` is 0")
    )
    isnothing(seeding_time) || seeding_time >= 1 || throw(
        ArgumentError("`seeding_time` must be at least 1")
    )
    !isnothing(seed) && Random.seed!(seed)

    dates, R_vals = _daily_series(R_trajectory.date, R_trajectory.R, :R)
    all(>=(0), R_vals) || throw(ArgumentError("`R` must be non-negative"))
    n = length(dates)

    gt_pmf = _drop_zero_delay(
        discretise(_require_fixed(generation_time.dist, "`generation_time`")).pmf
    )
    delay_pmf = discretise(_require_fixed(delays.dist, "`delays`")).pmf
    weekly = _simulation_week_effect(day_of_week_effect, obs, dates)
    share = _truncation_share(truncation, n)
    scale = _fixed_scale(obs.scale)

    seeding_time = something(seeding_time, max(length(gt_pmf) - 1, 1))
    r = R_to_growth(R_vals[1], gt_pmf)
    initial = exponential_history(initial_infections, r, seeding_time)

    free_days = pop_period == pop_all ? 0 : n
    new_infections = _renewal(gt_pmf, R_vals, initial; pop, pop_floor, free_days).y
    expected_reports = Convolution(delay_pmf)(new_infections; history = initial)
    expected_reports = scale .* share .* weekly .* expected_reports

    reports = if obs.family == negbin
        [
            max(0, rand(NegativeBinomial2(max(r, 1.0e-6), 5.0)))
                for r in expected_reports
        ]
    else
        [max(0, rand(Poisson(max(r, 1.0e-6)))) for r in expected_reports]
    end

    return DataFrame(date = dates, infections = new_infections, reports = reports)
end

# The days from the first to the last of `dates`, with `values` carried
# forward over any gap (as R does for Rt) or, with `fill`, set to `fill`.
function _daily_series(dates, values, name::Symbol; fill = nothing)
    sorted = sortperm(Date.(dates))
    d = Date.(dates)[sorted]
    v = Float64.(values)[sorted]
    all_dates = collect(d[1]:Day(1):d[end])
    last_seen = searchsortedlast.(Ref(d), all_dates)
    exact = d[last_seen] .== all_dates
    out = isnothing(fill) ? v[last_seen] : ifelse.(exact, v[last_seen], fill)
    return all_dates, out
end

# Weights for each of `dates` from `effect` (R's `day_of_week_effect`): one per
# day of the week from the weekday of the first date, normalised to mean one.
# A mismatch with the observation model's week errors, as in R.
function _simulation_week_effect(effect, obs::ObsOpts, dates)
    week = obs.week_effect ? obs.week_length : 1
    if !isnothing(effect)
        length(effect) == week || throw(
            ArgumentError(
                "`day_of_week_effect` has length $(length(effect)) but the " *
                    "observation model expects a length of $week; set " *
                    "`week_length` and `week_effect` in `obs_opts` to match"
            )
        )
        (all(>=(0), effect) && sum(effect) > 0) || throw(
            ArgumentError(
                "`day_of_week_effect` must be non-negative with a positive sum"
            )
        )
    end
    weights = isnothing(effect) ? ones(week) : Float64.(effect) .* (week / sum(effect))
    return weights[mod1.(Dates.dayofweek(dates[1]) .+ (0:(length(dates) - 1)), week)]
end

# The share of each day's reports made by the last day, for a fixed
# truncation delay (ones without truncation).
_truncation_share(truncation::TruncOpts, n::Int) = _reported_share(
    discretise(_require_fixed(truncation.dist, "`truncation`")).pmf, n
)

# A fixed observation scale; simulation cannot draw an uncertain one.
_fixed_scale(scale::Real) = Float64(scale)
_fixed_scale(scale::Dirac) = Float64(scale.value)
_fixed_scale(::Distribution) = throw(
    ArgumentError("Cannot simulate from uncertain observation scaling; use a fixed `scale`")
)

"""
    forecast_infections(result, R = nothing; generation_time, delays,
                        CrIs = [0.2, 0.5, 0.9], samples = nothing)

Forecast reported cases under a given Rt trajectory, starting from the
infections in each posterior sample of a fitted model. Infections follow the
renewal equation and are convolved with the delay; observation noise is not
added.

# Arguments
- `result`: a fit from [`estimate_infections`](@ref) or [`epinow`](@ref).
- `R`: the reproduction numbers from the day after the data ends, as in R's
  `forecast_infections()`. Either `nothing` (default), which re-uses the
  posterior Rt over the horizon the model was fitted with; a numeric vector;
  or a `DataFrame` with `:date` and `:R` (or R's `:value`) columns, and
  optionally `:sample` to give each posterior sample its own trajectory.
  `NaN` or `missing` entries keep the posterior Rt at that position, as R
  keeps its `NA`s. Dates must follow on from the data; gaps carry the last
  value forward.

# Keyword Arguments
- `generation_time`: generation time options from [`gt_opts`](@ref)
  (default: a lognormal with meanlog 1.6 and sdlog 0.5). Use the options the
  model was fitted with. Uncertain parameters take their prior means.
- `delays`: delay options from [`delay_opts`](@ref) (default: no delay).
  Uncertain parameters take their prior means.
- `CrIs`: credible intervals to summarise (default `[0.2, 0.5, 0.9]`).
- `samples`: number of posterior samples to forecast from. Fewer than the
  posterior uses the first draws, more resamples them with replacement, as
  in R. Default: all draws (or one per `sample` of `R`).

# Returns
A summary `DataFrame` of expected reports by date, with `mean`, `median`,
`sd` and the credible interval columns.

# Examples

```julia
using EpiNow2, DataFrames, Dates
gt = gt_opts(example_generation_time())
delays = delay_opts(example_reporting_delay())
data = example_confirmed()[1:30, :]
fit = estimate_infections(
    data;
    generation_time = gt, delays = delays,
    inference = inference_opts(samples = 50, warmup = 50, chains = 1, progress = false),
    verbose = false
)
R = DataFrame(date = data.date[end] .+ Day.(1:7), R = fill(0.9, 7))
forecast_infections(fit, R; generation_time = gt, delays = delays)
```
"""
function forecast_infections(
        result::EstimateInfectionsResult,
        R = nothing;
        generation_time::GTOpts = gt_opts(LogNormal(1.6, 0.5)),
        delays::DelayOpts = delay_opts(),
        CrIs::Vector{Float64} = [0.2, 0.5, 0.9],
        samples::Union{Int, Nothing} = nothing
    )
    isnothing(samples) || samples >= 1 || throw(
        ArgumentError("`samples` must be at least 1")
    )
    meta = result.fit.metadata
    n_obs = length(meta.dates)
    gqs = result.fit.generated_quantities
    n_post = length(gqs)

    # The posterior Rt over the fitted horizon, one row per posterior sample.
    posterior_R = permutedims(
        reduce(hcat, (Float64.(gq.R_unadjusted[(n_obs + 1):end]) for gq in gqs))
    )
    forecast_dates, R_mat, per_sample = _forecast_R(
        R, posterior_R, meta.dates[end]
    )

    n = if per_sample
        size(R_mat, 1)
    else
        something(samples, n_post)
    end
    draws = if per_sample || isnothing(samples) || samples <= n_post
        mod1.(1:n, n_post)
    else
        rand(1:n_post, n)
    end
    R_use = per_sample ? R_mat : repeat(R_mat, n)
    R_use = _fallback_to_posterior(R_use, posterior_R[draws, :])

    gt_pmf = _drop_zero_delay(_discretise_at_prior_means(generation_time.dist).pmf)
    delay_pmf = _discretise_at_prior_means(delays.dist).pmf

    # One run for all posterior samples, as strata of the same recurrence. The
    # history stops at the end of the data, so a fitted horizon is replaced by
    # the forecast.
    history = permutedims(
        reduce(hcat, (Float64.(gqs[i].infections[1:n_obs]) for i in draws))
    )
    new_infections = _renewal(gt_pmf, R_use, history).y
    expected = Convolution(delay_pmf)(new_infections; history)
    mat = permutedims(expected[:, 1:length(forecast_dates)])

    return _matrix_to_summary(mat, forecast_dates, CrIs)
end

forecast_infections(result::EpinowResult, args...; kwargs...) =
    forecast_infections(result.estimates, args...; kwargs...)

# The forecast dates and Rt matrix (one row, or one per sample) for `R`, with `NaN` where
# the posterior Rt is to be used, and whether each row is its own sample.
function _forecast_R(::Nothing, posterior_R, last_date)
    size(posterior_R, 2) > 0 || throw(
        ArgumentError(
            "The fit has no forecast horizon to re-use Rt from; supply `R`"
        )
    )
    dates = last_date .+ Day.(1:size(posterior_R, 2))
    return dates, fill(NaN, 1, size(posterior_R, 2)), false
end
function _forecast_R(R::AbstractVector, posterior_R, last_date)
    vals = Float64[ismissing(v) ? NaN : Float64(v) for v in R]
    _check_forecast_R(vals)
    dates = last_date .+ Day.(eachindex(vals))
    return dates, reshape(vals, 1, :), false
end
function _forecast_R(R::DataFrame, posterior_R, last_date)
    col = :R in propertynames(R) ? :R : :value
    col in propertynames(R) || throw(
        ArgumentError("`R` needs a `:R` or `:value` column")
    )
    :date in propertynames(R) || throw(ArgumentError("`R` needs a `:date` column"))
    groups = :sample in propertynames(R) ?
        [g for g in groupby(R, :sample; sort = true)] : [R]
    rows = map(groups) do g
        dates, vals = _daily_series(g.date, coalesce.(g[!, col], NaN), col)
        _check_forecast_R(vals)
        dates[1] == last_date + Day(1) || throw(
            ArgumentError(
                "`R` must start the day after the data ends " *
                    "($(last_date + Day(1))), not on $(dates[1])"
            )
        )
        (dates, vals)
    end
    all(r -> r[1] == rows[1][1], rows) || throw(
        ArgumentError("Every sample of `R` must cover the same dates")
    )
    return rows[1][1], permutedims(reduce(hcat, last.(rows))), length(groups) > 1
end
_check_forecast_R(vals) = all(v -> isnan(v) || v >= 0, vals) || throw(
    ArgumentError("`R` must be non-negative")
)

# Fill `NaN` entries of `R` from the posterior Rt, which must reach them.
function _fallback_to_posterior(R, posterior_R)
    gap = isnan.(R)
    any(gap) || return R
    covered = size(posterior_R, 2)
    any(gap[:, (covered + 1):end]) && throw(
        ArgumentError(
            "`R` has `NaN` beyond the fitted forecast horizon, " *
                "where there is no posterior Rt"
        )
    )
    filled = copy(R)
    head = 1:min(size(R, 2), covered)
    filled[:, head] = ifelse.(gap[:, head], posterior_R[:, head], R[:, head])
    return filled
end

function _extract_delays(data::DataFrame; max_delay::Int)
    delays = if :delay in propertynames(data)
        Float64.(data.delay)
    elseif :date_onset in propertynames(data) && :date_report in propertynames(data)
        Float64.(Dates.value.(data.date_report .- data.date_onset))
    else
        throw(ArgumentError("Data must have :delay column or :date_onset/:date_report columns"))
    end
    valid = filter(d -> d > 0 && d <= max_delay, delays)
    isempty(valid) && throw(ArgumentError("No valid delays found"))
    return valid
end

function _fit_family(family::Symbol, data::AbstractVector{Float64})
    return if family == :lognormal
        fit(LogNormal, data)
    elseif family == :gamma
        fit(Gamma, data)
    else
        throw(ArgumentError("Unsupported family: $family. Use :lognormal or :gamma"))
    end
end

"""
    calc_CrI(samples; by = nothing, CrI = 0.9, value_col = :value)

Calculate a credible interval from long-format samples. Returns a
`DataFrame` with the grouping columns and `lower_X` and `upper_X`, where `X`
is `CrI` as a percentage. Mirrors EpiNow2's `calc_CrI()`.

# Arguments
- `samples`: a `DataFrame` of samples, e.g. from [`get_samples`](@ref).

# Keyword Arguments
- `by`: column name or names to group by; `nothing` (default) summarises all
  rows.
- `CrI`: the credible interval, between 0 and 1 (default 0.9).
- `value_col`: column holding the sample values (default `:value`).

# Examples

```julia
using EpiNow2, DataFrames
samples = DataFrame(group = repeat(["a", "b"], 50), value = randn(100))
calc_CrI(samples; by = :group, CrI = 0.5)
```
"""
function calc_CrI(
        samples::DataFrame;
        by::Union{Symbol, Vector{Symbol}, Nothing} = nothing,
        CrI::Float64 = 0.9,
        value_col::Symbol = :value,
    )
    half = CrI / 2
    lo, hi = 0.5 - half, 0.5 + half
    pct = round(Int, 100 * CrI)
    lo_col, hi_col = Symbol("lower_$pct"), Symbol("upper_$pct")

    if isnothing(by)
        return DataFrame(
            (
                lo_col => quantile(samples[!, value_col], lo),
                hi_col => quantile(samples[!, value_col], hi),
            )...
        )
    end
    by_vec = by isa Symbol ? [by] : by
    return combine(
        groupby(samples, by_vec),
        value_col => (v -> quantile(v, lo)) => lo_col,
        value_col => (v -> quantile(v, hi)) => hi_col,
    )
end

"""
    calc_CrIs(samples; by = nothing, CrIs = [0.2, 0.5, 0.9], value_col = :value)

Calculate several credible intervals from long-format samples. Returns a
`DataFrame` with the grouping columns and a `lower_X`/`upper_X` pair for each
interval. Mirrors EpiNow2's `calc_CrIs()`.

# Arguments
- `samples`: a `DataFrame` of samples, e.g. from [`get_samples`](@ref).

# Keyword Arguments
- `by`: column name or names to group by; `nothing` (default) summarises all
  rows.
- `CrIs`: the credible intervals, between 0 and 1 (default
  `[0.2, 0.5, 0.9]`).
- `value_col`: column holding the sample values (default `:value`).

# Examples

```julia
using EpiNow2, DataFrames
samples = DataFrame(group = repeat(["a", "b"], 50), value = randn(100))
calc_CrIs(samples; by = :group)
```
"""
function calc_CrIs(
        samples::DataFrame;
        by::Union{Symbol, Vector{Symbol}, Nothing} = nothing,
        CrIs::Vector{Float64} = [0.2, 0.5, 0.9],
        value_col::Symbol = :value,
    )
    sorted_CrIs = sort(CrIs)
    pieces = [
        calc_CrI(samples; by = by, CrI = cri, value_col = value_col)
            for cri in sorted_CrIs
    ]
    if isnothing(by)
        return hcat(pieces...)
    end
    by_vec = by isa Symbol ? [by] : by
    out = pieces[1]
    for p in pieces[2:end]
        out = innerjoin(out, p, on = by_vec)
    end
    return out
end

"""
    calc_summary_stats(samples; by = nothing, value_col = :value)

Calculate the median, mean and standard deviation of long-format samples.
Mirrors EpiNow2's `calc_summary_stats()`.

# Arguments
- `samples`: a `DataFrame` of samples, e.g. from [`get_samples`](@ref).

# Keyword Arguments
- `by`: column name or names to group by; `nothing` (default) summarises all
  rows.
- `value_col`: column holding the sample values (default `:value`).

# Examples

```julia
using EpiNow2, DataFrames
samples = DataFrame(group = repeat(["a", "b"], 50), value = randn(100))
calc_summary_stats(samples; by = :group)
```
"""
function calc_summary_stats(
        samples::DataFrame;
        by::Union{Symbol, Vector{Symbol}, Nothing} = nothing,
        value_col::Symbol = :value,
    )
    if isnothing(by)
        v = samples[!, value_col]
        return DataFrame(median = median(v), mean = mean(v), sd = std(v))
    end
    by_vec = by isa Symbol ? [by] : by
    return combine(
        groupby(samples, by_vec),
        value_col => median => :median,
        value_col => mean => :mean,
        value_col => std => :sd,
    )
end

"""
    calc_summary_measures(samples; by = nothing, CrIs = [0.2, 0.5, 0.9],
                          value_col = :value)

Calculate summary statistics and credible intervals of long-format samples,
joining [`calc_summary_stats`](@ref) and [`calc_CrIs`](@ref). Mirrors
EpiNow2's `calc_summary_measures()`.

# Arguments
- `samples`: a `DataFrame` of samples, e.g. from [`get_samples`](@ref).

# Keyword Arguments
- `by`: column name or names to group by; `nothing` (default) summarises all
  rows.
- `CrIs`: the credible intervals, between 0 and 1 (default
  `[0.2, 0.5, 0.9]`).
- `value_col`: column holding the sample values (default `:value`).

# Examples

```julia
using EpiNow2, DataFrames
samples = DataFrame(group = repeat(["a", "b"], 50), value = randn(100))
calc_summary_measures(samples; by = :group)
```
"""
function calc_summary_measures(
        samples::DataFrame;
        by::Union{Symbol, Vector{Symbol}, Nothing} = nothing,
        CrIs::Vector{Float64} = [0.2, 0.5, 0.9],
        value_col::Symbol = :value,
    )
    stats = calc_summary_stats(samples; by, value_col)
    cris = calc_CrIs(samples; by, CrIs, value_col)
    if isnothing(by)
        return hcat(stats, cris)
    end
    by_vec = by isa Symbol ? [by] : by
    return innerjoin(stats, cris; on = by_vec)
end

"""
    bootstrapped_dist_fit(data; family = :lognormal, max_delay = 30,
                          n_bootstraps = 100)

Fit a delay distribution by maximum likelihood on bootstrap resamples of
the data, to quantify the uncertainty in its parameters.

# Arguments
- `data`: a `DataFrame` with either a `:delay` column or `:date_onset` and
  `:date_report` columns. Only delays above 0 and up to `max_delay` are used.

# Keyword Arguments
- `family`: the distribution to fit, `:lognormal` (default) or `:gamma`.
- `max_delay`: delays up to and including this are fitted (default 30). The
  returned distribution covers `0` to `max_delay`.
- `n_bootstraps`: number of bootstrap resamples (default 100).

# Returns
An [`UncertainDistribution`](@ref) with normal priors on the parameters,
taken from the mean and standard deviation of the bootstrap estimates.

# Examples

```julia
using EpiNow2, DataFrames, Distributions
data = DataFrame(delay = round.(Int, rand(LogNormal(1.5, 0.5), 100)))
bootstrapped_dist_fit(data; n_bootstraps = 20)
```
"""
function bootstrapped_dist_fit(
        data::DataFrame;
        family::Symbol = :lognormal,
        max_delay::Int = 30,
        n_bootstraps::Int = 100
    )
    valid = _extract_delays(data; max_delay)
    n = length(valid)

    param_samples = Vector{Vector{Float64}}(undef, n_bootstraps)
    for b in 1:n_bootstraps
        resample = valid[rand(1:n, n)]
        d = _fit_family(family, resample)
        param_samples[b] = collect(params(d))
    end

    n_params = length(param_samples[1])
    param_means = [mean(param_samples[b][i] for b in 1:n_bootstraps) for i in 1:n_params]
    param_sds = [std([param_samples[b][i] for b in 1:n_bootstraps]) for i in 1:n_params]

    constructor = if family == :lognormal
        (μ, σ) -> LogNormal(μ, σ)
    else
        (α, θ) -> Gamma(α, θ)
    end

    priors = Distribution[
        Normal(param_means[i], max(param_sds[i], 1.0e-4))
            for i in 1:n_params
    ]

    return UncertainDistribution(constructor, priors, Float64(max_delay + 1))
end

"""
    get_regional_results(folder; regions = nothing, date = "latest")

Read the results that [`regional_epinow`](@ref) saved with `target_folder`.

# Arguments
- `folder`: directory holding one subdirectory per region.

# Keyword Arguments
- `regions`: names of the regions to read; `nothing` (default) reads every
  subdirectory.
- `date`: the subfolder of each region to read, `"latest"` (default) or the
  `target_date` of a run. A `Date` is accepted.

# Returns
A `Dict` from region name to a `Dict` of `DataFrame`s with keys
`:infections`, `:reports`, `:rt` and `:growth_rate`.

# Examples

```julia
using EpiNow2, DataFrames
cases = example_confirmed()[1:30, :]
data = vcat(
    insertcols(cases, :region => "north"), insertcols(cases, :region => "south")
)
folder = mktempdir()
regional_epinow(
    data;
    generation_time = gt_opts(example_generation_time()),
    delays = delay_opts(example_reporting_delay()),
    inference = inference_opts(samples = 50, warmup = 50, chains = 1, progress = false),
    target_folder = folder
)
results = get_regional_results(folder)
results["north"][:rt]
```
"""
function get_regional_results(
        folder::String;
        regions::Union{Vector{String}, Nothing} = nothing,
        date::Union{Date, String} = "latest"
    )
    isdir(folder) || throw(ArgumentError("Directory not found: $folder"))

    available = filter(d -> isdir(joinpath(folder, d)), readdir(folder))
    load_regions = isnothing(regions) ? available : regions

    results = Dict{String, Dict{Symbol, DataFrame}}()
    for region in load_regions
        region_dir = joinpath(folder, region, string(date))
        isdir(region_dir) || continue

        region_data = Dict{Symbol, DataFrame}()
        for (name, file) in [
                (:infections, "infections.csv"),
                (:reports, "reports.csv"),
                (:rt, "rt.csv"),
                (:growth_rate, "growth_rate.csv"),
            ]
            path = joinpath(region_dir, file)
            if isfile(path)
                region_data[name] = DataFrame(
                    CSV.File(path; dateformat = "yyyy-mm-dd")
                )
            end
        end
        results[region] = region_data
    end

    return results
end

"""
    opts_list(regions, opts)
    opts_list(opts::Dict)

Create a `Dict` from region names to options, for options that differ by
region.

# Arguments
- `regions`: region names that all get the same `opts`.
- `opts`: the options shared by all regions, e.g. from [`rt_opts`](@ref); or
  a `Dict` from region to options, whose keys are converted to strings.

# Examples

```julia
using EpiNow2
opts_list(["north", "south"], rt_opts(rw = 7))
```

```julia
opts_list(Dict("north" => rt_opts(rw = 7), "south" => rt_opts()))
```
"""
function opts_list(regions::AbstractVector, opts; kwargs...)
    return Dict(string(r) => opts for r in regions)
end
function opts_list(d::Dict)
    return Dict(string(k) => v for (k, v) in d)
end
