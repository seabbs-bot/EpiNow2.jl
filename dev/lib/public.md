# Public API — EpiNow2.jl

    EpiNow2

Estimate real-time case counts and time-varying epidemiological parameters.

A Julia implementation of the EpiNow2 methodology, providing an opinionated,
batteries-included interface for Rt estimation using Turing.jl for inference.

# Examples

```julia
using EpiNow2
result = epinow(
    example_confirmed()[1:30, :];
    generation_time = gt_opts(example_generation_time()),
    delays = delay_opts(
        discretise(example_incubation_period() + example_reporting_delay())
    ),
    inference = inference_opts(samples = 50, warmup = 50, chains = 1, progress = false),
    verbose = false
)
summary(result)
```

## `AutoForwardDiff`

    AutoForwardDiff{chunksize,T}

Struct used to select the [ForwardDiff.jl](https://github.com/JuliaDiff/ForwardDiff.jl) backend for automatic differentiation.

Defined by [ADTypes.jl](https://github.com/SciML/ADTypes.jl).

# Constructors

    AutoForwardDiff(; chunksize=nothing, tag=nothing)

# Type parameters

  - `chunksize`: the preferred [chunk size](https://juliadiff.org/ForwardDiff.jl/stable/user/advanced/#Configuring-Chunk-Size) to evaluate several derivatives at once

# Fields

  - `tag::T`: a [custom tag](https://juliadiff.org/ForwardDiff.jl/release-0.10/user/advanced.html#Custom-tags-and-tag-checking-1) to handle nested differentiation calls (usually not necessary)

## `AutoMooncake`

    AutoMooncake

Struct used to select the [Mooncake.jl](https://github.com/compintell/Mooncake.jl) backend for automatic differentiation in reverse mode.

Defined by [ADTypes.jl](https://github.com/SciML/ADTypes.jl).

!!! info

    When forward mode became available in Mooncake.jl v0.4.147, another struct called [`AutoMooncakeForward`](@ref) was introduced.
    It was kept separate to avoid a breaking release of ADTypes.jl.
    [`AutoMooncake`](@ref) remains for reverse mode only.

# Constructors

    AutoMooncake(; config=nothing)

# Fields

  - `config`: either `nothing` or an instance of `Mooncake.Config` -- see the docstring of `Mooncake.Config` for more information. `AutoMooncake(; config=nothing)` is equivalent to `AutoMooncake(; config=Mooncake.Config())`, i.e. the default configuration.

## `AutoReverseDiff`

    AutoReverseDiff{compile}

Struct used to select the [ReverseDiff.jl](https://github.com/JuliaDiff/ReverseDiff.jl) backend for automatic differentiation.

Defined by [ADTypes.jl](https://github.com/SciML/ADTypes.jl).

# Constructors

    AutoReverseDiff(; compile::Union{Val, Bool} = Val(false))

# Fields

  - `compile::Union{Val, Bool}`: whether to allow pre-recording and reusing a tape (which speeds up the differentiation process).

      + If `compile=false` or `compile=Val(false)`, a new tape must be recorded at every call to the differentiation operator.
      + If `compile=true` or `compile=Val(true)`, a tape can be pre-recorded on an example input and then reused at every differentiation call.

    The boolean version of this keyword argument is taken as the type parameter.

!!! warning

    Pre-recording a tape only captures the path taken by the differentiated function _when executed on the example input_.
    If said function has value-dependent branching behavior, reusing pre-recorded tapes can lead to incorrect results.
    In such situations, you should keep the default setting `compile=Val(false)`.
    For more details, please refer to ReverseDiff's [`AbstractTape` API documentation](https://juliadiff.org/ReverseDiff.jl/dev/api/#The-AbstractTape-API).

!!! info

    Despite what its name may suggest, the `compile` setting does not prescribe whether or not the tape is compiled with [`ReverseDiff.compile`](https://juliadiff.org/ReverseDiff.jl/dev/api/#ReverseDiff.compile) after being recorded.
    This is left as a private implementation detail.

## `BackcalcPrior`

    BackcalcPrior

Prior used when deconvolving without an Rt model, passed as `prior` to
[`backcalc_opts`](@ref). Values: [`bc_infections`](@ref) (the default),
[`bc_none`](@ref) and [`bc_growth_rate`](@ref).

## `CompositeDelay`

    CompositeDelay(components)

Several delay distributions convolved in sequence, e.g. incubation period
plus reporting delay. Created by adding delay distributions with `+`;
[`discretise`](@ref) turns it into a single [`NonParametricDist`](@ref).

# Fields
- `components`: the delay distributions, in the order they are convolved.

# Examples

```julia
using EpiNow2
delay = example_incubation_period() + example_reporting_delay()
discretise(delay)
```

## `DelayDistribution`

    DelayDistribution

Union type for all delay distribution specifications:
- `Distribution` — a fixed Distributions.jl distribution
- `NonParametricDist` — a discretised PMF
- `UncertainDistribution` — distribution with priors on parameters

## `ForecastMode`

    ForecastMode

How Rt is treated beyond the data, passed as `future` to [`rt_opts`](@ref).
Values: [`latest`](@ref) (hold the last estimate, the default),
[`project`](@ref) (continue the Gaussian process) and [`estimate`](@ref)
(hold the estimate from a number of days before the end).

## `GPKernel`

    GPKernel

Kernel of the approximate Gaussian process, passed as `kernel` to
[`gp_opts`](@ref). Values: [`matern`](@ref) (Matérn kernel, the default),
[`se`](@ref) (squared exponential) and [`periodic`](@ref).

## `GPTarget`

    GPTarget

What the Gaussian process is applied to, passed as `gp_on` to
[`rt_opts`](@ref). Values: [`gp_Rt`](@ref) (the previous Rt, the default)
and [`gp_R0`](@ref) (a global mean).

## `InferenceSampler`

    InferenceSampler

Sampler used for inference, passed as `sampler` to
[`inference_opts`](@ref). The only value is [`nuts`](@ref).

## `NonParametricDist`

    NonParametricDist(pmf)

Non-parametric distribution specified as a probability mass function.
`pmf[1]` is the probability of delay 0, `pmf[2]` of delay 1, etc.

Supports `+` for convolution:
```julia
discretise(LogNormal(1.6, 0.5); max=14) + discretise(LogNormal(0.5, 0.3); max=7)
```

## `ObsFamily`

    ObsFamily

Distribution of the observation model, passed as `family` to
[`obs_opts`](@ref). Values: [`negbin`](@ref) (negative binomial, the
default) and [`poisson`](@ref).

## `PopPeriod`

    PopPeriod

When the susceptible population adjustment applies, passed as `pop_period`
to [`rt_opts`](@ref). Values: [`pop_forecast`](@ref) (forecasts only, the
default) and [`pop_all`](@ref) (data and forecasts).

## `R_to_growth`

    R_to_growth(R, gt_pmf; newton_steps = 2)

Convert a reproduction number to an exponential growth rate by solving
`M(-r) = 1 / R`, where `M` is the moment generating function of the
generation time. The inverse of [`growth_to_R`](@ref).

A fixed number of Newton steps from a small-growth-rate approximation keeps
the calculation differentiable with automatic differentiation.

# Arguments
- `R`: the reproduction number.
- `gt_pmf`: generation time probability mass function, with `gt_pmf[i]` the
  probability of a generation time of `i` days.

# Keyword Arguments
- `newton_steps`: number of Newton steps (default 2).

# Examples

```julia
using EpiNow2
R_to_growth(1.5, [0.2, 0.5, 0.3])
```

## `SecondaryType`

    SecondaryType

Type of secondary observation, passed to [`secondary_opts`](@ref). Values:
[`incidence`](@ref) (the default) and [`prevalence`](@ref).

## `UncertainDistribution`

    UncertainDistribution(constructor, param_priors, max)

A delay distribution with priors on its parameters, used when the delay is
itself uncertain and its parameters are estimated alongside the rest of the
model.

# Fields
- `constructor`: function taking the parameter values and returning a
  `Distribution`, e.g. `(μ, σ) -> LogNormal(μ, σ)`.
- `param_priors`: prior distributions on the parameters, in the order
  `constructor` takes them.
- `max`: number of delays covered when discretising (delays `0` to
  `max - 1`).

# Examples

```julia
using EpiNow2, Distributions
UncertainDistribution(
    (μ, σ) -> LogNormal(μ, σ),
    [Normal(1.6, 0.2), truncated(Normal(0.5, 0.1); lower = 0.0)],
    14.0
)
```

## `add_breakpoints`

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

## `backcalc_opts`

    backcalc_opts(; prior = bc_infections, prior_window = 14, rt_window = 1)

Back-calculation options, used when infections are deconvolved without an
Rt model (`rt_opts(use_rt = false)`).

# Keyword Arguments
- `prior`: the prior used when deconvolving, a [`BackcalcPrior`](@ref):
  `bc_infections` (default), `bc_none` or `bc_growth_rate`.
- `prior_window`: the centred smoothing window, in days, for the
  delay-shifted reports used as a prior (default 14).
- `rt_window`: the size of the centred rolling average used when
  calculating Rt from the back-calculated infections (default 1).

# Returns
A `BackcalcOpts` object.

# Examples

```julia
using EpiNow2
backcalc_opts(prior_window = 7)
```

## `bc_growth_rate`

    bc_growth_rate

Back-calculation in which the Gaussian process acts on the growth rate, so
infections follow a random walk on the log scale seeded from delay-shifted
reported cases (a [`BackcalcPrior`](@ref) value).

# Examples

```julia
using EpiNow2
backcalc_opts(prior = bc_growth_rate)
```

## `bc_infections`

    bc_infections

Back-calculation prior that multiplies reported cases, shifted back by the
mean delay, by the Gaussian process (a [`BackcalcPrior`](@ref) value), the default.

# Examples

```julia
using EpiNow2
backcalc_opts(prior = bc_infections)
```

## `bc_none`

    bc_none

Back-calculation with no prior from reported cases: infections follow the
Gaussian process alone (a [`BackcalcPrior`](@ref) value). Real-time
performance is poor.

# Examples

```julia
using EpiNow2
backcalc_opts(prior = bc_none)
```

## `bootstrapped_dist_fit`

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

## `calc_CrI`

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

## `calc_CrIs`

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

## `calc_summary_measures`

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

## `calc_summary_stats`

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

## `convert_to_logmean`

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

## `convert_to_logsd`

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

## `convolve_pmfs`

    convolve_pmfs(a, b) -> NonParametricDist or Vector{Float64}

Convolve two discretised distributions or raw PMF vectors. For
[`NonParametricDist`](@ref) arguments this is the same as `a + b`.

# Arguments
- `a`, `b`: two `NonParametricDist`s, or two PMF vectors indexed from delay
  0.

# Examples

```julia
using EpiNow2
convolve_pmfs([0.5, 0.5], [0.2, 0.8])
```

## `delay_opts`

    delay_opts(dist = Dirac(0.0); weight_prior = true)

Delay distribution options, for the delays between infection and report.

# Arguments
- `dist`: the delay distribution, any [`DelayDistribution`](@ref). To use
  several delays in sequence, e.g. incubation period plus reporting delay,
  add them with `+`; the parts can be fixed or have uncertain parameters.
  The default is a fixed distribution with all mass at 0, i.e. no delay.

# Keyword Arguments
- `weight_prior`: if `true` (default), priors on the parameters of `dist` are
  weighted by the number of observations; if `false` they are treated as a
  single parameter.

# Returns
A `DelayOpts` object.

# Examples

```julia
using EpiNow2
delay_opts(example_incubation_period() + example_reporting_delay())
```

## `discretise`

    discretise(d::Distribution; max = nothing, cdf_cutoff = 0.001) -> NonParametricDist

Discretise a continuous distribution into a probability mass function using
double interval censoring (matching R's `discretise()`). The result is a
[`NonParametricDist`](@ref), which supports `+` for convolution.

The PMF is 0-indexed: `pmf[1]` = P(delay = 0), `pmf[2]` = P(delay = 1), etc.

# Arguments
- `d`: the delay distribution to discretise.

# Keyword Arguments
- `max`: number of delays covered (delays 0 to `max - 1`). If `nothing`
  (default), it is the `1 - cdf_cutoff` quantile of `d`, rounded up.
- `cdf_cutoff`: tail probability dropped when `max` is not given (default
  0.001).

# Examples

```julia
using EpiNow2, Distributions
discretise(LogNormal(1.6, 0.5); max = 14)
```

```julia
discretise(LogNormal(1.0, 0.5); max = 14) + discretise(LogNormal(0.5, 0.3); max = 7)
```

    discretise(d::NonParametricDist) -> NonParametricDist

Return a copy (already discretised).

    discretise(d::UncertainDistribution; kwargs...)

Throw an `ArgumentError`, as R EpiNow2 does: a PMF needs fixed parameters.
Pass the distribution to [`gt_opts`](@ref) or [`delay_opts`](@ref) as it is,
and the model samples its parameters.

    discretise(d::Dirac) -> NonParametricDist

Discretise a point mass distribution.

    discretise(d::CompositeDelay; kwargs...) -> NonParametricDist

Discretise a composite delay by convolving component PMFs.

## `epinow`

    epinow(data; generation_time, delays, truncation, rt, backcalc, gp, obs,
           forecast, inference, CrIs, target_folder = nothing,
           target_date = nothing, verbose)

Estimate infections, the time-varying reproduction number and the growth
rate, and forecast reported cases. A wrapper around
[`estimate_infections`](@ref) that can also save the results.

# Arguments
- `data`: a `DataFrame` with `:date` and `:confirm` columns, as for
  [`estimate_infections`](@ref).

# Keyword Arguments
- `generation_time`, `delays`, `truncation`, `rt`, `backcalc`, `gp`, `obs`,
  `forecast`, `inference`, `CrIs`, `verbose`: as for
  [`estimate_infections`](@ref).
- `target_folder`: directory in which to save the summaries of infections,
  reports, Rt and growth rate as CSV files; `nothing` (default) saves
  nothing.
- `target_date`: the `Date` the forecast horizon counts from. When it lies
  after the last date in `data`, the horizon is extended so the forecast
  still reaches `forecast.horizon` days beyond it, as in R. `nothing`
  (default) counts from the last date in `data`.

# Returns
An `EpinowResult` whose `estimates` field holds the
`EstimateInfectionsResult`.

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

## `estimate`

    estimate

Hold Rt fixed from `fixed_from` days before the end of the data onwards (a
[`ForecastMode`](@ref) value), by default the seeding time. Useful when the
most recent estimates are unreliable because of right truncation.

# Examples

```julia
using EpiNow2
rt_opts(future = estimate, fixed_from = 4)
```

## `estimate_dist`

    estimate_dist(data; dist = :lognormal, priors = nothing, primary = :uniform,
                  primary_params = Float64[], obs_time_threshold = 2.0,
                  inference = inference_opts(), verbose = false)

Estimate a delay distribution from censored and possibly right-truncated
delay data by MCMC, accounting for the interval censoring of both the
primary and the secondary event. Mirrors EpiNow2's `estimate_dist()`.

# Arguments
- `data`: a `DataFrame` in one of two formats. The R format has date columns
  `pdate_lwr` (and optionally `pdate_upr`) for the primary event,
  `sdate_lwr` (and optionally `sdate_upr`) for the secondary event, and
  optionally `obs_date` (date of observation) and `n` (count). The simple
  format has a single `:delay` column of non-negative integer delays, with
  daily censoring windows and no truncation.

# Keyword Arguments
- `dist`: the distribution family, `:lognormal` (default) or `:gamma`.
- `priors`: priors on the distribution parameters, as a vector in the order
  the constructor takes them (e.g. `[meanlog_prior, sdlog_prior]` for a
  lognormal); `nothing` (default) uses built-in priors.
- `primary`: distribution of the primary event within its window, `:uniform`
  (default) or `:expgrowth` (exponential growth).
- `primary_params`: the growth rate, as a one-element vector, when
  `primary = :expgrowth`.
- `obs_time_threshold`: observations whose observation time exceeds
  `obs_time_threshold` times the maximum delay are treated as not
  truncated, following the epidist convention (default 2).
- `inference`: inference options from [`inference_opts`](@ref).
- `verbose`: print progress messages (default `false`).

# Returns
An `EstimateDistResult` whose `fitted` field is an
[`UncertainDistribution`](@ref) with normal priors from the posterior mean
and standard deviation of each parameter, ready for [`delay_opts`](@ref),
[`gt_opts`](@ref) or [`trunc_opts`](@ref). Its `chain` field holds the
posterior samples.

# Examples

```julia
using EpiNow2, DataFrames, Distributions
data = DataFrame(delay = round.(Int, rand(LogNormal(1.5, 0.5), 100)))
fit = estimate_dist(
    data;
    inference = inference_opts(samples = 50, warmup = 50, chains = 1, progress = false)
)
fit.fitted
```

## `estimate_infections`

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

## `estimate_secondary`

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

## `estimate_truncation`

    estimate_truncation(data; truncation, obs = obs_opts(),
                        noise = Normal(0, 1), inference,
                        CrIs = [0.2, 0.5, 0.9], verbose = true)

Estimate a right-truncation distribution from several snapshots of the same
data taken at different times. Recent counts are incomplete in earlier
snapshots; comparing them with later snapshots gives the delay until counts
are complete, as a lognormal distribution.

# Arguments
- `data`: a vector of at least two `DataFrame` snapshots, each with `:date`
  and `:confirm` columns. Snapshots that end later should be more complete.

# Keyword Arguments
- `truncation`: truncation options from [`trunc_opts`](@ref), usually with an
  [`UncertainDistribution`](@ref) whose parameters are estimated. Defaults to
  a lognormal with `meanlog ~ Normal(0, 1)`, `sdlog ~ Normal(1, 1)` and a
  maximum of 10 days, as in R.
- `obs`: observation model options from [`obs_opts`](@ref): the `family`,
  the `dispersion` prior and whether to evaluate the `likelihood`.
- `noise`: prior on the additive noise `sigma`, truncated to be positive
  (default `Normal(0, 1)`).
- `inference`: inference options from [`inference_opts`](@ref).
- `CrIs`: credible intervals to summarise (default `[0.2, 0.5, 0.9]`).
- `verbose`: print progress messages (default `true`).

# Returns
An `EstimateTruncationResult` whose `dist` field holds the estimated
truncation distribution, to pass to [`trunc_opts`](@ref) for
[`epinow`](@ref) or [`estimate_infections`](@ref). For a composite
`truncation`, the fixed parts are kept alongside the fitted one.

# Examples

```julia
using EpiNow2, DataFrames
full = example_confirmed()[1:30, :]
snapshots = map([20, 25, 30]) do last_day
    snap = full[1:last_day, :]
    # The most recent five days are only partly reported
    for d in 1:5
        snap.confirm[last_day - d + 1] = max(1, round(Int, snap.confirm[last_day - d + 1] * d / 6))
    end
    snap
end
fit = estimate_truncation(
    snapshots;
    inference = inference_opts(samples = 50, warmup = 50, chains = 1, progress = false),
    verbose = false
)
fit.dist
```

## `example_confirmed`

    example_confirmed() -> DataFrame

Example case data: 60 days of synthetic daily case counts from a renewal
process with a slowly oscillating Rt, starting on 1 March 2024. Columns:
`:date` and `:confirm`.

# Examples

```julia
using EpiNow2
first(example_confirmed(), 5)
```

## `example_generation_time`

    example_generation_time()

Example generation time for COVID-19 (Ganyani et al. 2020): a lognormal
distribution with mean 3.6 days and standard deviation 3.1 days.

# Examples

```julia
using EpiNow2
gt_opts(example_generation_time())
```

## `example_incubation_period`

    example_incubation_period()

Example incubation period for COVID-19 (Lauer et al. 2020): a lognormal
distribution with mean 5.2 days and standard deviation 2.8 days.

# Examples

```julia
using EpiNow2
delay_opts(example_incubation_period())
```

## `example_reporting_delay`

    example_reporting_delay()

Example delay from symptom onset to report for COVID-19: a lognormal
distribution with mean 2 days and standard deviation 1 day.

# Examples

```julia
using EpiNow2
delay_opts(example_reporting_delay())
```

## `fill_missing`

    fill_missing(data; missing_dates = :ignore, missing_obs = :ignore,
                 initial_accumulate = nothing, obs_column = :confirm)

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
  accumulated into it. If `nothing` (default) and the data have a single
  fixed interval of more than one day, that interval is used.
- `obs_column`: name of the column holding the counts (default `:confirm`).

# Examples

```julia
using EpiNow2, DataFrames, Dates
weekly = DataFrame(
    date = Date(2024, 1, 1):Day(7):Date(2024, 1, 29),
    confirm = [50, 70, 65, 80, 60]
)
fill_missing(weekly; missing_dates = :accumulate)
```

## `filter_leading_zeros`

    filter_leading_zeros(data; obs_column = :confirm)

Drop the rows before the first non-zero count. Mirrors EpiNow2's
`filter_leading_zeros()`, without its `by` argument for grouped data.

# Arguments
- `data`: a `DataFrame` with a `:date` column and the `obs_column`.

# Keyword Arguments
- `obs_column`: name of the column holding the counts (default `:confirm`).

# Examples

```julia
using EpiNow2, DataFrames, Dates
data = DataFrame(date = Date(2024, 1, 1) .+ Day.(0:4), confirm = [0, 0, 3, 0, 5])
filter_leading_zeros(data)
```

## `forecast_infections`

    forecast_infections(result, R_trajectory; generation_time, delays,
                        CrIs = [0.2, 0.5, 0.9])

Forecast reported cases under a given Rt trajectory, starting from the
infections in each posterior sample of a fitted model. Infections follow the
renewal equation and are convolved with the delay; observation noise is not
added.

# Arguments
- `result`: a fit from [`estimate_infections`](@ref) or [`epinow`](@ref).
- `R_trajectory`: a `DataFrame` with `:date` and `:R` columns covering the
  forecast period.

# Keyword Arguments
- `generation_time`: generation time options from [`gt_opts`](@ref)
  (default: a lognormal with meanlog 1.6 and sdlog 0.5). Use the options the
  model was fitted with. Uncertain parameters take their prior means.
- `delays`: delay options from [`delay_opts`](@ref) (default: no delay).
  Uncertain parameters take their prior means.
- `CrIs`: credible intervals to summarise (default `[0.2, 0.5, 0.9]`).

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

## `forecast_opts`

    forecast_opts(; horizon = 7)

Forecast options.

# Keyword Arguments
- `horizon`: number of days into the future to forecast (default 7).

# Returns
A `ForecastOpts` object.

# Examples

```julia
using EpiNow2
forecast_opts(horizon = 14)
```

## `forecast_secondary`

    forecast_secondary(sec_result, inf_result; delays, secondary,
                       CrIs = [0.2, 0.5, 0.9])

Forecast secondary observations by applying the fraction estimated by
[`estimate_secondary`](@ref) to the forecast of reported cases from
[`estimate_infections`](@ref).

# Arguments
- `sec_result`: a fit from [`estimate_secondary`](@ref).
- `inf_result`: a fit from [`estimate_infections`](@ref) with a forecast
  horizon.

# Keyword Arguments
- `delays`: delay from primary to secondary observation, from
  [`delay_opts`](@ref) (default: a lognormal with meanlog 2.5 and sdlog
  0.47). Uncertain parameters take their prior means. Use the delay the
  secondary model was fitted with.
- `secondary`: the secondary model, from [`secondary_opts`](@ref) (default:
  incidence).
- `CrIs`: credible intervals to summarise (default `[0.2, 0.5, 0.9]`).

# Returns
A summary `DataFrame` of expected secondary observations over the forecast
horizon, or an empty `DataFrame` if `inf_result` has no forecast.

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
    inference, verbose = false
)
forecast_secondary(sec, inf)
```

## `get_imputed_reports`

    get_imputed_reports(result; CrIs = [0.2, 0.5, 0.9])

Summarise integer-valued draws of reported cases from the fitted observation
model (negative binomial or Poisson) for each posterior sample. This is the
posterior predictive in `result.reports`, recomputed here for other credible
intervals.

# Arguments
- `result`: a fit from [`estimate_infections`](@ref) or [`epinow`](@ref).

# Keyword Arguments
- `CrIs`: credible intervals to summarise (default `[0.2, 0.5, 0.9]`).

# Returns
A summary `DataFrame` in the format of `result.reports`.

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
last(get_imputed_reports(fit; CrIs = [0.95]), 5)
```

## `get_parameters`

    get_parameters(result) -> Dict{Symbol, Any}

Get the posterior samples of the scalar parameters of a fitted model, such
as the Gaussian process hyperparameters and the overdispersion, as a `Dict`
from parameter name to vector of samples. Vector-valued parameters are left
out.

# Arguments
- `result`: a fit from [`estimate_infections`](@ref), [`epinow`](@ref),
  [`estimate_secondary`](@ref) or [`estimate_truncation`](@ref).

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
keys(get_parameters(fit))
```

## `get_predictions`

    get_predictions(result; format = :summary, CrIs = [0.2, 0.5, 0.9],
                    quantiles = [0.05, 0.25, 0.5, 0.75, 0.95])

Get predictions of reported cases from a fitted model, including the
forecast horizon.

# Arguments
- `result`: a fit from [`estimate_infections`](@ref) or [`epinow`](@ref).

# Keyword Arguments
- `format`: the output format. `:summary` (default) returns the posterior
  predictive summary in `result.reports`. `:sample` returns posterior
  predictive samples in long format, with columns `forecast_date`, `date`,
  `horizon`, `sample` and `predicted`, as expected by
  `scoringutils::as_forecast_sample()`. `:quantile` returns quantiles with
  columns `forecast_date`, `date`, `horizon`, `quantile_level` and
  `predicted`, as expected by `scoringutils::as_forecast_quantile()`.
- `CrIs`: credible intervals (default `[0.2, 0.5, 0.9]`). The `:summary`
  format returns the intervals computed at fitting time.
- `quantiles`: quantile levels for the `:quantile` format (default
  `[0.05, 0.25, 0.5, 0.75, 0.95]`).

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
last(get_predictions(fit; format = :quantile), 5)
```

    get_predictions(result::EstimateSecondaryResult)

Return the posterior predictive of secondary observations (matching R's
`get_predictions()`). For the latent expectation without observation noise,
use `result.predictions_expected`.

## `get_regional_results`

    get_regional_results(folder; regions = nothing)

Read the results that [`regional_epinow`](@ref) saved with `target_folder`.

# Arguments
- `folder`: directory holding one subdirectory per region.

# Keyword Arguments
- `regions`: names of the regions to read; `nothing` (default) reads every
  subdirectory.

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

## `get_samples`

    get_samples(result; variable = nothing, predictive = false) -> DataFrame

Get posterior samples of the generated quantities (e.g. `:infections`,
`:reports`, `:R`) in long format, with columns `date`, `variable`, `sample`
and `value`.

# Arguments
- `result`: a fit from [`estimate_infections`](@ref) or [`epinow`](@ref).

# Keyword Arguments
- `variable`: name of the variable to return, as a `Symbol`; `nothing`
  (default) returns all.
- `predictive`: if `true`, `:reports` samples are drawn through the fitted
  observation model, giving the posterior predictive of reported cases
  rather than their expectation. Other variables are unchanged. Default
  `false`.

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
first(get_samples(fit; variable = :R), 5)
```

## `gp_R0`

    gp_R0

Apply the Gaussian process to a global mean, i.e. `Rt = R0 * GP` (a
[`GPTarget`](@ref) value). Real-time estimates revert towards the global
mean, which may not be desirable.

# Examples

```julia
using EpiNow2
rt_opts(gp_on = gp_R0)
```

## `gp_Rt`

    gp_Rt

Apply the Gaussian process to the previous Rt, i.e. `Rt = Rt-1 * GP` (a
[`GPTarget`](@ref) value), the default.

# Examples

```julia
using EpiNow2
rt_opts(gp_on = gp_Rt)
```

## `gp_opts`

    gp_opts(; basis_prop = nothing, boundary_scale = nothing, ls, alpha,
            kernel = matern, matern_order = 1.5, w0 = 1.0)

Approximate Gaussian process options, for the Hilbert space approximation
used to smooth Rt (or infections when back-calculating). Pass `gp = nothing`
to the estimation functions to switch the Gaussian process off.

# Keyword Arguments
- `basis_prop`: proportion of time points to use as basis functions. Lower
  values are faster but less accurate. The default, `nothing`, chooses the
  number of basis functions from the 5% quantile of the lengthscale prior
  `ls`, as in R.
- `boundary_scale`: boundary factor of the approximation relative to the
  half-range of the time points. The default, `nothing`, chooses it from the
  95% quantile of `ls` (and uses 1.5 for the periodic kernel), as in R.
- `ls`: prior on the lengthscale in days. Defaults to a lognormal with mean
  21 and standard deviation 7, truncated at 60.
- `alpha`: prior on the magnitude, roughly the expected standard deviation
  of the process. Defaults to a half-normal with standard deviation 0.01.
- `kernel`: a [`GPKernel`](@ref): `matern` (default), `se` or `periodic`.
- `matern_order`: order of the Matérn kernel: 0.5, 1.5 (default) or 2.5.
- `w0`: fundamental frequency of the periodic kernel (default 1.0).

# Returns
A `GPOpts` object.

# Examples

```julia
using EpiNow2
gp_opts(basis_prop = 0.1, kernel = se)
```

## `growth_to_R`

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

## `gt_opts`

    gt_opts(dist = Dirac(1.0); weight_prior = true)

Generation time distribution options.

# Arguments
- `dist`: the generation time distribution, any
  [`DelayDistribution`](@ref). If none is given a fixed generation time of 1
  day is assumed. Zero generation times are not
  supported, so the probability mass at zero is dropped and the rest
  renormalised.

# Keyword Arguments
- `weight_prior`: if `true` (default), priors on the parameters of `dist` are
  weighted by the number of observations, approximately placing an
  independent prior at each time step. If `false`, they are treated as a
  single parameter.

# Returns
A `GTOpts` object.

# Examples

```julia
using EpiNow2
gt_opts(example_generation_time())
```

## `incidence`

    incidence

Secondary observations that equal a convolution of previous primary
observations, e.g. deaths predicted from reported cases (a
[`SecondaryType`](@ref) value), the default.

# Examples

```julia
using EpiNow2
secondary_opts(incidence)
```

## `inference_opts`

    inference_opts(; sampler = nuts, samples = 2000, warmup = 500, chains = 4,
                   seed = nothing, target_acceptance = 0.9,
                   max_treedepth = 12, progress = true,
                   adtype = AutoForwardDiff())

Options for the Turing.jl inference backend, in place of EpiNow2's
`stan_opts()`.

# Keyword Arguments
- `sampler`: the sampler, an [`InferenceSampler`](@ref) (only `nuts`).
- `samples`: total number of posterior samples across all chains (default
  2000), as in R; each chain draws `ceil(samples / chains)`.
- `warmup`: number of warmup (adaptation) iterations per chain (default
  500).
- `chains`: number of MCMC chains (default 4), run in parallel across Julia
  threads.
- `seed`: random seed, or `nothing` (default) for none.
- `target_acceptance`: target acceptance rate of NUTS (default 0.9).
- `max_treedepth`: maximum tree depth of NUTS (default 12).
- `progress`: show a progress bar (default `true`).
- `adtype`: automatic differentiation backend used by NUTS, any
  `ADTypes.AbstractADType`. The default `AutoForwardDiff()` is the fastest
  for the parameter dimensions typical of EpiNow2 models. Without a
  `chunksize`, it differentiates all parameters in one pass, or in equal
  chunks of at most 64 parameters for larger models.
  `AutoReverseDiff(compile = true)` can fail with a `DomainError` when
  sampling moves outside the domain recorded on its tape. `AutoMooncake()`
  is also supported.

# Returns
An `InferenceOpts` object.

# Examples

```julia
using EpiNow2
inference_opts(samples = 500, warmup = 250, chains = 2, seed = 1)
```

## `latest`

    latest

Hold Rt at its last estimated value over the forecast horizon (a
[`ForecastMode`](@ref) value), the default.

# Examples

```julia
using EpiNow2
rt_opts(future = latest)
```

## `map_prob_change`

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

## `matern`

    matern

Matérn kernel for the Gaussian process (a [`GPKernel`](@ref) value), the
default. Its order is set by `matern_order` in [`gp_opts`](@ref).

# Examples

```julia
using EpiNow2
gp_opts(kernel = matern, matern_order = 2.5)
```

## `negbin`

    negbin

Negative binomial observation model (an [`ObsFamily`](@ref) value), the
default. Its overdispersion has the prior set by `dispersion` in
[`obs_opts`](@ref).

# Examples

```julia
using EpiNow2
obs_opts(family = negbin)
```

## `nuts`

    nuts

The No-U-Turn sampler (an [`InferenceSampler`](@ref) value), the default and
only sampler.

# Examples

```julia
using EpiNow2
inference_opts(sampler = nuts)
```

## `obs_opts`

    obs_opts(; family = negbin, dispersion = Normal(0, 0.25), weight = 1.0,
             week_effect = true, week_length = 7, scale = 1.0,
             likelihood = true)

Observation model options.

# Keyword Arguments
- `family`: the observation model, an [`ObsFamily`](@ref): `negbin`
  (default) or `poisson`.
- `dispersion`: prior on the reporting overdispersion, used only when
  `family = negbin`. It is one over the square root of the negative binomial
  `phi`. Defaults to a half-normal with standard deviation 0.25.
- `weight`: weight given to the observed data in the log density (default
  1).
- `week_effect`: should a day-of-week effect be used (default `true`)?
- `week_length`: assumed length of the week in days (default 7); change it
  for data with a non-weekly periodicity.
- `scale`: scaling from latent infections (convolved to date of report) to
  reports, as a fixed number or a prior distribution (default 1, i.e. no
  scaling).
- `likelihood`: should the likelihood be included in the model (default
  `true`)? Set to `false` to sample from the prior.

# Returns
An `ObsOpts` object.

# Examples

```julia
using EpiNow2
obs_opts(family = poisson, week_effect = false)
```

## `opts_list`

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

## `periodic`

    periodic

Periodic kernel for the Gaussian process (a [`GPKernel`](@ref) value), with
fundamental frequency `w0` set in [`gp_opts`](@ref).

# Examples

```julia
using EpiNow2
gp_opts(kernel = periodic, w0 = 1.0)
```

## `plot_summary`

    plot_summary(result; CrI = 0.9, forecast_date = nothing)

Plot Rt and reported cases (with the observed data) of a fitted model side
by side in one figure. Requires CairoMakie to be loaded.

# Arguments
- `result`: a fit from [`estimate_infections`](@ref) or [`epinow`](@ref).

# Keyword Arguments
- `CrI`: the credible interval to shade (default 0.9).
- `forecast_date`: date separating estimates from forecasts; `nothing`
  (default) uses the last date of the data.

# Returns
A `Figure`.

# Examples

```julia
using EpiNow2, CairoMakie
fit = estimate_infections(
    example_confirmed()[1:30, :];
    generation_time = gt_opts(example_generation_time()),
    delays = delay_opts(example_reporting_delay()),
    inference = inference_opts(samples = 50, warmup = 50, chains = 1, progress = false),
    verbose = false
)
plot_summary(fit)
```

## `poisson`

    poisson

Poisson observation model (an [`ObsFamily`](@ref) value), with no
overdispersion.

# Examples

```julia
using EpiNow2
obs_opts(family = poisson)
```

## `pop_all`

    pop_all

Apply the susceptible population adjustment to both the data period and
forecasts (a [`PopPeriod`](@ref) value).

# Examples

```julia
using EpiNow2
rt_opts(pop = 1.0e6, pop_period = pop_all)
```

## `pop_forecast`

    pop_forecast

Apply the susceptible population adjustment to forecasts only (a
[`PopPeriod`](@ref) value), the default.

# Examples

```julia
using EpiNow2
rt_opts(pop = 1.0e6, pop_period = pop_forecast)
```

## `prevalence`

    prevalence

Secondary observations that are cumulative: current primary observations
minus a convolution of secondary observations, e.g. hospital bed occupancy
predicted from admissions (a [`SecondaryType`](@ref) value).

# Examples

```julia
using EpiNow2
secondary_opts(prevalence)
```

## `prob_decrease`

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

## `project`

    project

Project Rt over the forecast horizon by continuing the Gaussian process (a
[`ForecastMode`](@ref) value).

# Examples

```julia
using EpiNow2
rt_opts(future = project)
```

## `regional_epinow`

    regional_epinow(data; non_zero_points = 7, target_folder = nothing,
                    verbose = false, kwargs...)

Run [`epinow`](@ref) for each region in the data, in parallel across Julia
threads (start Julia with `--threads` to use more than one). A region whose
fit fails is reported with a warning and does not stop the others.

# Arguments
- `data`: a `DataFrame` with `:date`, `:confirm` and `:region` columns.

# Keyword Arguments
- `non_zero_points`: minimum number of days with non-zero cases for a region
  to be fitted (default 7); regions with fewer are skipped.
- `target_folder`: directory in which to save each region's results, one
  subdirectory per region; `nothing` (default) saves nothing. Read them back
  with [`get_regional_results`](@ref).
- `verbose`: print progress messages (default `false`).
- `kwargs...`: passed to [`epinow`](@ref) for every region, e.g.
  `generation_time`, `delays` or `inference`.

# Returns
A `RegionalEpinowResult` whose `regional` field maps each region name to
its `EpinowResult` (or the error it raised). `summary(result)` gives the
latest estimates of every region with the probability that Rt is
decreasing.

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

## `report_plots`

    report_plots(result; CrI = 0.9, forecast_date = nothing)

Plot the estimates of a fitted model, one figure per quantity: infections,
reported cases (with the observed data), Rt and growth rate. Requires
CairoMakie to be loaded.

# Arguments
- `result`: a fit from [`estimate_infections`](@ref) or [`epinow`](@ref).

# Keyword Arguments
- `CrI`: the credible interval to shade (default 0.9).
- `forecast_date`: date separating estimates from forecasts; `nothing`
  (default) uses the last date of the data.

# Returns
A `Dict` from `:infections`, `:reports`, `:rt` and `:growth_rate` to a
`Figure`.

# Examples

```julia
using EpiNow2, CairoMakie
fit = estimate_infections(
    example_confirmed()[1:30, :];
    generation_time = gt_opts(example_generation_time()),
    delays = delay_opts(example_reporting_delay()),
    inference = inference_opts(samples = 50, warmup = 50, chains = 1, progress = false),
    verbose = false
)
report_plots(fit)[:rt]
```

## `rt_opts`

    rt_opts(; prior, use_rt = true, rw = 0, future = latest, fixed_from = nothing,
            gp_on = gp_Rt, pop = 0.0, pop_period = pop_forecast,
            pop_floor = 1.0)

Time-varying reproduction number options.

# Keyword Arguments
- `prior`: prior on the initial reproduction number. Defaults to a lognormal
  distribution with mean 1 and standard deviation 1.
- `use_rt`: should Rt be used to generate infections and hence reported
  cases (default `true`)? `false` selects back-calculation (see
  [`backcalc_opts`](@ref)).
- `rw`: step size of a random walk on Rt in days; 0 (default) means no random
  walk, 7 a weekly random walk. The random walk is combined with the Gaussian
  process unless `gp = nothing` is passed to the estimation function, as in
  R.
- `future`: how Rt is treated beyond the data, a [`ForecastMode`](@ref):
  `latest` (default), `project` or `estimate`.
- `fixed_from`: when `future = estimate`, the number of days before the end
  of the data from which Rt is held fixed. `nothing` (default) uses the
  seeding time, as R does: the rounded sum of the delay means, but at least
  the maximum generation time. Ignored for `latest` and `project`.
- `gp_on`: what the Gaussian process is applied to, a [`GPTarget`](@ref):
  `gp_Rt` (default) or `gp_R0`.
- `pop`: initial susceptible population size, as a number or a prior
  distribution. Used to adjust Rt for susceptible depletion; 0 (default)
  means no adjustment.
- `pop_period`: when the population adjustment applies, a
  [`PopPeriod`](@ref): `pop_forecast` (default) or `pop_all`.
- `pop_floor`: minimum susceptible population used when adjusting for
  depletion, to keep it numerically stable (default 1.0).

# Returns
An `RtOpts` object.

# Examples

```julia
using EpiNow2
rt_opts(rw = 7)
```

## `se`

    se

Squared exponential kernel for the Gaussian process (a [`GPKernel`](@ref)
value).

# Examples

```julia
using EpiNow2
gp_opts(kernel = se)
```

## `secondary_opts`

    secondary_opts(type = incidence; kwargs...)

Secondary observation model options. The secondary observations are modelled
as a convolution of primary observations, optionally combined with current
primary observations (additively or subtractively) and optionally
cumulative.

# Arguments
- `type`: the type of secondary observation, a [`SecondaryType`](@ref).
  `incidence` (default) assumes secondary reports equal a convolution of
  previous primary reports, e.g. deaths from cases. `prevalence` assumes
  they are cumulative and equal current primary reports minus a convolution
  of secondary reports, e.g. hospital bed use from admissions.

# Keyword Arguments
Override the flags set by `type`:
- `cumulative`: should the secondary report be cumulative?
- `historic`: should a convolution of primary reports be used to predict
  secondary reports?
- `primary_hist_additive`: should that convolution be added (`true`) or
  subtracted (`false`)?
- `current`: should current primary reports contribute to current secondary
  reports?
- `primary_current_additive`: should current primary reports be added
  (`true`) or subtracted (`false`)?

# Returns
A `SecondaryOpts` object.

# Examples

```julia
using EpiNow2
secondary_opts(prevalence)
```

## `simulate_infections`

    simulate_infections(R_trajectory; generation_time, delays, obs,
                        initial_infections = 100.0, pop = 0.0, seed = nothing)

Simulate infections and reported cases from a given Rt trajectory. Infections
follow the renewal equation deterministically; reports are then drawn from
the observation model. No inference is done.

# Arguments
- `R_trajectory`: a `DataFrame` with `:date` and `:R` columns.

# Keyword Arguments
- `generation_time`: generation time options from [`gt_opts`](@ref)
  (default: a lognormal with meanlog 1.6 and sdlog 0.5).
- `delays`: delay options from [`delay_opts`](@ref) (default: no delay). The
  parameters must be fixed.
- `obs`: observation model options from [`obs_opts`](@ref) (default:
  Poisson). With `negbin`, the overdispersion `phi` is fixed at 5.
- `initial_infections`: number of infections on the last seeding day
  (default 100).
- `pop`: susceptible population size for depletion; 0 (default) means none.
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

## `simulate_secondary`

    simulate_secondary(primary; delays, obs, secondary, frac = 0.1)

Simulate secondary observations from primary observations, using the model
of [`estimate_secondary`](@ref) with fixed parameters.

# Arguments
- `primary`: a `DataFrame` with `:date` and `:primary` columns.

# Keyword Arguments
- `delays`: delay from primary to secondary observation, from
  [`delay_opts`](@ref) (default: a lognormal with meanlog 2.5 and sdlog
  0.47). The parameters must be fixed.
- `obs`: observation model options from [`obs_opts`](@ref). Secondary
  observations are currently always drawn from a Poisson distribution.
- `secondary`: the secondary model, from [`secondary_opts`](@ref) (default:
  incidence).
- `frac`: fraction of primary observations that become secondary
  observations (default 0.1).

# Returns
A `DataFrame` with `:date`, `:primary` and `:secondary` columns.

# Examples

```julia
using EpiNow2, DataFrames
cases = example_confirmed()
primary = DataFrame(date = cases.date, primary = cases.confirm)
last(simulate_secondary(primary; frac = 0.05), 5)
```

## `trunc_opts`

    trunc_opts(dist = Dirac(0.0); weight_prior = false)

Right-truncation distribution options.

# Arguments
- `dist`: a delay distribution reflecting the truncation, for example the
  `dist` returned by [`estimate_truncation`](@ref). The default is a fixed
  distribution at 0, i.e. no truncation.

# Keyword Arguments
- `weight_prior`: if `true`, priors on the truncation parameters are weighted
  by the number of observations; if `false` (default) they are treated as a
  single parameter.

# Returns
A `TruncOpts` object.

# Examples

```julia
using EpiNow2
trunc_opts(discretise(example_reporting_delay(); max = 10))
```
