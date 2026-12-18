# ── Data validation and preparation ──────────────────────────────────────
#
# EpiNow2 expects a DataFrame with :date and :confirm columns.
# We validate early and convert to internal representations.

"""
    EpiData

Validated epidemiological time series data for use with `estimate_infections`
and `epinow`.

# Required columns
- `date::Vector{Date}` — observation dates (must be contiguous)
- `confirm::Vector{Int}` — confirmed case counts

# Optional columns
- `accumulate::Vector{Bool}` — whether to accumulate to next data point

Construct via `EpiData(df::DataFrame)` which validates and sorts.
"""
struct EpiData
    date::Vector{Date}
    confirm::Vector{Int}
    accumulate::Vector{Bool}
    breakpoints::Vector{Int}

    function EpiData(df::DataFrame)
        :date in propertynames(df) || throw(ArgumentError("Data must have a :date column"))
        :confirm in propertynames(df) || throw(ArgumentError("Data must have a :confirm column"))

        sorted = sort(df, :date)
        dates = Date.(sorted.date)
        confirm = Int.(sorted.confirm)

        diffs = diff(Dates.value.(dates))
        if !all(diffs .== 1)
            if :accumulate in propertynames(sorted) || :breakpoints in propertynames(sorted)
                throw(
                    ArgumentError(
                        "Non-contiguous dates with accumulate/breakpoints columns " *
                            "are not supported. Fill gaps before constructing EpiData."
                    )
                )
            end
            @warn "Non-contiguous dates detected; missing dates will be " *
                "filled with zeros"
            dates, confirm = _fill_missing_dates(dates, confirm)
        end

        accumulate = if :accumulate in propertynames(sorted)
            Bool.(sorted.accumulate)
        else
            fill(false, length(dates))
        end

        breakpoints = if :breakpoints in propertynames(sorted)
            Int.(sorted.breakpoints)
        else
            fill(0, length(dates))
        end

        return new(dates, confirm, accumulate, breakpoints)
    end
end

Base.length(d::EpiData) = length(d.date)

"""
    SecondaryData

Data for `estimate_secondary`: primary and secondary time series.

# Required columns
- `date::Vector{Date}`
- `primary::Vector{Int}` — primary observations (e.g., cases)
- `secondary::Vector{Int}` — secondary observations (e.g., deaths)
"""
struct SecondaryData
    date::Vector{Date}
    primary::Vector{Int}
    secondary::Vector{Int}

    function SecondaryData(df::DataFrame)
        :date in propertynames(df) || throw(ArgumentError("Must have :date column"))
        :primary in propertynames(df) || throw(ArgumentError("Must have :primary column"))
        :secondary in propertynames(df) || throw(ArgumentError("Must have :secondary column"))

        sorted = sort(df, :date)
        return new(Date.(sorted.date), Int.(sorted.primary), Int.(sorted.secondary))
    end
end

# ── Example data ─────────────────────────────────────────────────────────

"""
    example_confirmed() -> DataFrame

Example case data: 60 days of synthetic daily case counts from a renewal
process with a slowly oscillating Rt, starting on 1 March 2024. Columns:
`:date` and `:confirm`.

# Examples

```julia
using EpiNow2
first(example_confirmed(), 5)
```
"""
function example_confirmed()
    n_days = 60
    dates = Date(2024, 3, 1):Day(1):(Date(2024, 3, 1) + Day(n_days - 1))
    rt = [1.0 + 0.3 * sin(2π * t / 40) for t in 1:n_days]
    infections = zeros(Float64, n_days)
    infections[1] = 100.0
    gt_pmf = [0.0, 0.3, 0.4, 0.2, 0.1]
    for t in 2:n_days
        λ = rt[t] * sum(
            infections[max(t - s, 1)] * gt_pmf[min(s + 1, length(gt_pmf))]
                for s in 1:min(t - 1, length(gt_pmf) - 1)
        )
        infections[t] = max(λ, 1.0)
    end
    cases = [max(1, round(Int, x)) for x in infections]
    return DataFrame(date = collect(dates), confirm = cases)
end

# ── Example delay distributions (matching R's example_* functions) ───

"""
    example_generation_time()

Example generation time for COVID-19 (Ganyani et al. 2020): a lognormal
distribution with mean 3.6 days and standard deviation 3.1 days.

# Examples

```julia
using EpiNow2
gt_opts(example_generation_time())
```
"""
function example_generation_time()
    return LogNormal(_moments_to_lognormal(3.6, 3.1)...)
end

"""
    example_incubation_period()

Example incubation period for COVID-19 (Lauer et al. 2020): a lognormal
distribution with mean 5.2 days and standard deviation 2.8 days.

# Examples

```julia
using EpiNow2
delay_opts(example_incubation_period())
```
"""
function example_incubation_period()
    return LogNormal(_moments_to_lognormal(5.2, 2.8)...)
end

"""
    example_reporting_delay()

Example delay from symptom onset to report for COVID-19: a lognormal
distribution with mean 2 days and standard deviation 1 day.

# Examples

```julia
using EpiNow2
delay_opts(example_reporting_delay())
```
"""
function example_reporting_delay()
    return LogNormal(_moments_to_lognormal(2.0, 1.0)...)
end

# ── Helpers ──────────────────────────────────────────────────────────────

# The accumulation flags for the data followed by the forecast days, as R's
# `add_horizon()` builds them. Forecast reports have to be accumulated on the
# same schedule as the data they are compared with, so the period is taken
# from the gaps between the unaccumulated days when it is not given. Days
# already accumulated at the end of the data count towards the first window.
function _forecast_accumulate(
        accumulate::AbstractVector{Bool}, horizon::Int,
        period::Union{Int, Nothing}
    )
    if isnothing(period)
        gaps = unique(diff(findall(!, accumulate)))
        period = length(gaps) == 1 && gaps[1] > 1 ? gaps[1] : 1
    end
    period == 1 && return vcat(accumulate, fill(false, horizon))
    trailing = findfirst(!, reverse(accumulate))
    already = isnothing(trailing) ? length(accumulate) : trailing - 1
    future = [mod(k + already, period) != 0 for k in 1:horizon]
    return vcat(accumulate, future)
end

function _fill_missing_dates(dates, confirm)
    full_range = dates[1]:Day(1):dates[end]
    full_confirm = zeros(Int, length(full_range))
    for (d, c) in zip(dates, confirm)
        idx = Dates.value(d - dates[1]) + 1
        full_confirm[idx] = c
    end
    return (collect(full_range), full_confirm)
end
