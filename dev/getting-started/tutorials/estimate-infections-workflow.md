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
- gamma distribution (max: 13):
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
- lognormal distribution (max: 13):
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
  Timing: 55.9s

  Latest Rt: 1.3 (90% CrI: 1.03-1.63)
  Latest infections: 19163.93 (90% CrI: 6359.27-59845.95)
  Latest reports: 12208.0 (90% CrI: 5819.25-23877.3)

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

7×6 DataFrameRowdatemedianlower_50upper_50lower_90upper_90DateFloat64Float64Float64Float64Float6412020-03-231.303871.192691.410861.030581.6339322020-03-241.303871.192691.410861.030581.6339332020-03-251.303871.192691.410861.030581.6339342020-03-261.303871.192691.410861.030581.6339352020-03-271.303871.192691.410861.030581.6339362020-03-281.303871.192691.410861.030581.6339372020-03-291.303871.192691.410861.030581.63393

### Estimated infections (last 7 days)

```julia
last(result.infections[!, cols], 7)
```

7×6 DataFrameRowdatemedianlower_50upper_50lower_90upper_90DateFloat64Float64Float64Float64Float6412020-03-2312378.39316.1616082.06159.9624272.122020-03-2413431.59745.7317805.26248.9928154.032020-03-2514390.410243.019908.16241.1632866.142020-03-2615391.310831.721961.06213.1938338.552020-03-2716570.711463.424058.86240.444472.262020-03-2817833.912102.826614.56299.8951588.972020-03-2919163.912702.229463.06359.2759846.0

### Forecasts

```julia
forecast_start = result.observations.date[end]
filter(r -> r.date > forecast_start, result.reports)[!, cols]
```

7×6 DataFrameRowdatemedianlower_50upper_50lower_90upper_90DateFloat64Float64Float64Float64Float6412020-03-237745.56438.259736.54896.313480.922020-03-247765.56335.259710.754455.8513084.132020-03-256695.05284.258153.253745.7511446.742020-03-267711.06022.09842.254472.4515015.652020-03-2710369.08197.7514494.55527.0520138.962020-03-289033.06802.7512130.24506.0518776.872020-03-2912208.09272.516095.05819.2523877.3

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

5×4 DataFrameRowparametermedianlower_90upper_90SymbolFloat64Float64Float641R_mean1.63441.50091.82532gp_alpha0.01460.00740.02483gp_rho20.547412.413532.93934log_initial_infections5.31825.20715.42955reporting_overdispersion0.23870.17910.3208
