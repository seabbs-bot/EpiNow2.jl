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
  Timing: 38.5s

  Latest Rt: 1.28 (90% CrI: 1.06-1.56)
  Latest infections: 18039.0 (90% CrI: 6766.86-45355.96)
  Latest reports: 12173.0 (90% CrI: 6118.1-22313.5)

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

7×6 DataFrameRowdatemedianlower_50upper_50lower_90upper_90DateFloat64Float64Float64Float64Float6412020-03-231.284821.20811.404311.060541.5553822020-03-241.284821.20811.404311.060541.5553832020-03-251.284821.20811.404311.060541.5553842020-03-261.284821.20811.404311.060541.5553852020-03-271.284821.20811.404311.060541.5553862020-03-281.284821.20811.404311.060541.5553872020-03-291.284821.20811.404311.060541.55538

### Estimated infections (last 7 days)

```julia
last(result.infections[!, cols], 7)
```

7×6 DataFrameRowdatemedianlower_50upper_50lower_90upper_90DateFloat64Float64Float64Float64Float6412020-03-2311996.89609.5715615.26299.6221097.522020-03-2412929.310157.117165.16297.3224086.032020-03-2513926.710751.018914.36353.3527529.142020-03-2614762.211373.421012.26458.6131251.052020-03-2715759.012028.523238.06564.535457.462020-03-2816860.612720.825780.26666.4540101.272020-03-2918039.013452.728509.86766.8645356.0

### Forecasts

```julia
forecast_start = result.observations.date[end]
filter(r -> r.date > forecast_start, result.reports)[!, cols]
```

7×6 DataFrameRowdatemedianlower_50upper_50lower_90upper_90DateFloat64Float64Float64Float64Float6412020-03-237526.56419.08924.04385.811924.122020-03-247918.56462.510001.84714.113124.332020-03-256468.55080.57993.53466.310673.742020-03-267681.05973.759668.254044.913444.452020-03-2710572.58621.7513652.25611.020060.162020-03-289046.06984.511983.54740.316005.572020-03-2912173.09199.2516109.26118.122313.5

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

5×4 DataFrameRowparametermedianlower_90upper_90SymbolFloat64Float64Float641R_mean1.64141.52061.80282gp_alpha0.01430.00870.02323gp_rho20.921912.878933.54184log_initial_infections5.32455.22715.44095reporting_overdispersion0.2380.17970.3269
