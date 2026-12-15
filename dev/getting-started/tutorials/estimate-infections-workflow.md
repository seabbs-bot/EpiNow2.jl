# Workflow for Rt estimation and forecasting

This tutorial demonstrates the typical workflow for estimating reproduction numbers and performing short-term forecasts using EpiNow2.jl.

## Setup

```julia
using EpiNow2
using CairoMakie
using CSV, DataFrames, Dates, Distributions, Statistics
```

## Data

EpiNow2 expects a `DataFrame` with columns `:date` and `:confirm` (representing reported counts).

```julia
pkgdir = dirname(dirname(pathof(EpiNow2)))
reported_cases = CSV.read(
    joinpath(pkgdir, "test", "reference", "example_confirmed_full.csv"),
    DataFrame
)
reported_cases.date = Date.(reported_cases.date)
reported_cases = first(reported_cases, 30)
first(reported_cases, 6)
```

6×2 DataFrameRowdateconfirmDateInt6412020-02-221422020-02-236232020-02-245342020-02-259752020-02-269362020-02-2778

## Parameters

### Delay distributions

Distributions can be **fixed** (known parameters) or **uncertain** (priors on parameters, estimated jointly with Rt).

A fixed Gamma distribution:

```julia
plot(Gamma(9.0, 1 / 3); max = 10)
```

An uncertain Gamma (priors on shape and rate):

```julia
uncertain_gamma = UncertainDistribution(
    (shape, rate) -> Gamma(max(1.0e-6, shape), max(1.0e-6, 1 / rate)),
    [Normal(3.0, 2.0), truncated(Normal(1.0, 0.1); lower = 0.01)],
    10.0
)
plot(uncertain_gamma)
```

### Generation time

```julia
generation_time = UncertainDistribution(
    (shape, rate) -> Gamma(max(1.0e-6, shape), max(1.0e-6, 1 / rate)),
    [
        truncated(Normal(1.4, 0.48); lower = 0.01),
        truncated(Normal(0.38, 0.25); lower = 0.01),
    ],
    14.0
)
generation_time
```

```
- gamma distribution (max: 14):
  shape:
    - normal distribution:
      mean:
        1.4
      sd:
        0.48
  rate:
    - normal distribution:
      mean:
        0.38
      sd:
        0.25

```

```julia
plot(generation_time)
```

### Reporting delays

Multiple delays are composed with `+`.

```julia
incubation_period = UncertainDistribution(
    (μ, σ) -> LogNormal(μ, σ),
    [Normal(1.62, 0.064), truncated(Normal(0.418, 0.069); lower = 0.01)],
    14.0
)
reporting_delay = LogNormal(0.5, 0.5)

delay = incubation_period + reporting_delay
delay
```

```
Composite distribution:
- lognormal distribution (max: 14):
  meanlog:
    - normal distribution:
      mean:
        1.62
      sd:
        0.064
  sdlog:
    - normal distribution:
      mean:
        0.418
      sd:
        0.069
- lognormal distribution:
  meanlog:
    0.5
  sdlog:
    0.5

```

```julia
plot(delay)
```

### Truncation

```julia
trunc_opts(LogNormal(0.5, 0.5))
```

```
Truncation options:
  - lognormal distribution:
    meanlog:
      0.5
    sdlog:
      0.5

```

### Observation scaling

```julia
obs_opts(scale = truncated(Normal(0.4, 0.01); lower = 0.0, upper = 1.0))
```

```
Observation model options:
  family: negbin
  week_effect: true
  scale: truncated(Normal(0.4, 0.01), 0.0, 1.0)

```

### Rt prior

```julia
rt_opts()
```

```
Rt options:
  prior: lognormal(mean=1.0, sd=1.0)
  use_rt: true
  gp_on: gp_Rt
  future: latest

```

## Estimation

```julia
result = estimate_infections(
    reported_cases;
    generation_time = gt_opts(generation_time),
    delays = delay_opts(delay),
    forecast = forecast_opts(horizon = 7),
    inference = inference_opts(samples = 250, warmup = 250, chains = 1),
    verbose = false
)
result
```

```
EpiNow2 estimate_infections result
  Data: 30 days (2020-02-22 to 2020-03-22)
  Forecast: 7 days
  Timing: 55.4s

  Latest Rt: 1.29 (90% CrI: 1.07-1.61)
  Latest infections: 18348.81 (90% CrI: 8094.29-51931.99)
  Latest reports: 11957.5 (90% CrI: 6077.15-23830.2)

```

## Interpretation

```julia
plot(result)
```

### Reproduction number (last 7 days)

```julia
cols = [:date, :median, :lower_50, :upper_50, :lower_90, :upper_90]
last(result.rt[!, cols], 7)
```

7×6 DataFrameRowdatemedianlower_50upper_50lower_90upper_90DateFloat64Float64Float64Float64Float6412020-03-231.289841.200791.416421.067631.6120322020-03-241.289841.200791.416421.067631.6120332020-03-251.289841.200791.416421.067631.6120342020-03-261.289841.200791.416421.067631.6120352020-03-271.289841.200791.416421.067631.6120362020-03-281.289841.200791.416421.067631.6120372020-03-291.289841.200791.416421.067631.61203

### Estimated infections (last 7 days)

```julia
last(result.infections[!, cols], 7)
```

7×6 DataFrameRowdatemedianlower_50upper_50lower_90upper_90DateFloat64Float64Float64Float64Float6412020-03-2311925.99404.5315946.77001.0622896.822020-03-2412819.59885.8117666.07228.926391.232020-03-2513708.310412.419527.77368.2930543.942020-03-2614714.510930.321450.67522.1135198.752020-03-2715916.911614.623604.97702.1440223.762020-03-2817131.412185.226063.77899.0545678.372020-03-2918348.812840.728843.78094.2951932.0

### Forecasts

```julia
forecast_start = result.observations.date[end]
filter(r -> r.date > forecast_start, result.reports)[!, cols]
```

7×6 DataFrameRowdatemedianlower_50upper_50lower_90upper_90DateFloat64Float64Float64Float64Float6412020-03-237698.06493.59465.755211.5512834.722020-03-247921.06127.759934.54207.9513171.632020-03-256434.55145.07960.53627.010923.542020-03-267710.56024.259525.54125.513827.152020-03-2710865.08384.2513706.55759.221308.162020-03-288786.06963.511646.54862.517857.672020-03-2911957.59308.016252.86077.1523830.2

### Fitted parameters

```julia
params = get_parameters(result)
param_summary = DataFrame(
    parameter = Symbol[], median = Float64[],
    lower_90 = Float64[], upper_90 = Float64[]
)
for (k, v) in sort(collect(params), by = first)
    any(ismissing, v) && continue
    push!(
        param_summary, (
            parameter = k, median = round(median(v), digits = 4),
            lower_90 = round(quantile(v, 0.05), digits = 4),
            upper_90 = round(quantile(v, 0.95), digits = 4),
        )
    )
end
param_summary
```

5×4 DataFrameRowparametermedianlower_90upper_90SymbolFloat64Float64Float641R_mean1.64061.51631.82772gp_alpha0.01520.00790.02543gp_rho20.713211.851134.5354log_initial_infections5.32635.20015.45675reporting_overdispersion0.23980.17850.3275
