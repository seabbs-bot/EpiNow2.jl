# Internal Documentation

Documentation for `EpiNow2`'s internal interface.

## Contents
- [Internal Documentation](internals#Internal-Documentation)
    - [Contents](internals#contents)
    - [Index](internals#index)
    - [Internal API](internals#Internal-API)

## Index
- [`EpiNow2.BackcalcOpts`](#EpiNow2.BackcalcOpts)
- [`EpiNow2.DelayOpts`](#EpiNow2.DelayOpts)
- [`EpiNow2.EpiData`](#EpiNow2.EpiData)
- [`EpiNow2.EpiNow2Fit`](#EpiNow2.EpiNow2Fit)
- [`EpiNow2.EpinowResult`](#EpiNow2.EpinowResult)
- [`EpiNow2.EstimateDistArgs`](#EpiNow2.EstimateDistArgs)
- [`EpiNow2.EstimateDistResult`](#EpiNow2.EstimateDistResult)
- [`EpiNow2.EstimateInfectionsArgs`](#EpiNow2.EstimateInfectionsArgs)
- [`EpiNow2.EstimateInfectionsResult`](#EpiNow2.EstimateInfectionsResult)
- [`EpiNow2.EstimateSecondaryArgs`](#EpiNow2.EstimateSecondaryArgs)
- [`EpiNow2.EstimateSecondaryResult`](#EpiNow2.EstimateSecondaryResult)
- [`EpiNow2.EstimateTruncationArgs`](#EpiNow2.EstimateTruncationArgs)
- [`EpiNow2.EstimateTruncationResult`](#EpiNow2.EstimateTruncationResult)
- [`EpiNow2.ForecastOpts`](#EpiNow2.ForecastOpts)
- [`EpiNow2.GPOpts`](#EpiNow2.GPOpts)
- [`EpiNow2.GTOpts`](#EpiNow2.GTOpts)
- [`EpiNow2.InferenceOpts`](#EpiNow2.InferenceOpts)
- [`EpiNow2.ModelMetadata`](#EpiNow2.ModelMetadata)
- [`EpiNow2.ObsOpts`](#EpiNow2.ObsOpts)
- [`EpiNow2.RtOpts`](#EpiNow2.RtOpts)
- [`EpiNow2.SecondaryData`](#EpiNow2.SecondaryData)
- [`EpiNow2.SecondaryOpts`](#EpiNow2.SecondaryOpts)
- [`EpiNow2.TruncOpts`](#EpiNow2.TruncOpts)
- [`EpiNow2.NegativeBinomial2`](#EpiNow2.NegativeBinomial2)
- [`EpiNow2._chain_vector`](#EpiNow2._chain_vector)
- [`EpiNow2._dneg_mgf_dr`](#EpiNow2._dneg_mgf_dr)
- [`EpiNow2._draw_obs`](#EpiNow2._draw_obs)
- [`EpiNow2._draw_obs_predictive`](#EpiNow2._draw_obs_predictive)
- [`EpiNow2._drop_zero_delay`](#EpiNow2._drop_zero_delay)
- [`EpiNow2._extract_generated_quantities`](#EpiNow2._extract_generated_quantities)
- [`EpiNow2._extract_uncertain`](#EpiNow2._extract_uncertain)
- [`EpiNow2._gq_matrix`](#EpiNow2._gq_matrix)
- [`EpiNow2._neg_mgf`](#EpiNow2._neg_mgf)
- [`EpiNow2._negbin2_loglik`](#EpiNow2._negbin2_loglik)
- [`EpiNow2._negbin2_logpmf`](#EpiNow2._negbin2_logpmf)
- [`EpiNow2._r_bridge_convert_samples_df`](#EpiNow2._r_bridge_convert_samples_df)
- [`EpiNow2._r_bridge_get_secondary_samples`](#EpiNow2._r_bridge_get_secondary_samples)
- [`EpiNow2._renewal_negbin_loglik`](#EpiNow2._renewal_negbin_loglik)
- [`EpiNow2._shifted_cases`](#EpiNow2._shifted_cases)
- [`EpiNow2._show_tree`](#EpiNow2._show_tree)
- [`EpiNow2._summarise_gq`](#EpiNow2._summarise_gq)
- [`EpiNow2._summarise_gq_predictive`](#EpiNow2._summarise_gq_predictive)
- [`EpiNow2._truncate_obs`](#EpiNow2._truncate_obs)
- [`EpiNow2.apply_day_of_week`](#EpiNow2.apply_day_of_week)
- [`EpiNow2.assemble_model`](#EpiNow2.assemble_model)
- [`EpiNow2.calculate_secondary`](#EpiNow2.calculate_secondary)
- [`EpiNow2.check_gp_lengthscale`](#EpiNow2.check_gp_lengthscale)
- [`EpiNow2.convolve`](#EpiNow2.convolve)
- [`EpiNow2.diagSPD_EQ`](#EpiNow2.diagSPD_EQ)
- [`EpiNow2.diagSPD_Matern12`](#EpiNow2.diagSPD_Matern12)
- [`EpiNow2.diagSPD_Matern32`](#EpiNow2.diagSPD_Matern32)
- [`EpiNow2.diagSPD_Matern52`](#EpiNow2.diagSPD_Matern52)
- [`EpiNow2.diagSPD_Periodic`](#EpiNow2.diagSPD_Periodic)
- [`EpiNow2.discretise_ad`](#EpiNow2.discretise_ad)
- [`EpiNow2.gp_basis_settings`](#EpiNow2.gp_basis_settings)
- [`EpiNow2.gp_ls_range`](#EpiNow2.gp_ls_range)
- [`EpiNow2.hsgp_basis`](#EpiNow2.hsgp_basis)
- [`EpiNow2.hsgp_coefficients`](#EpiNow2.hsgp_coefficients)
- [`EpiNow2.hsgp_periodic_basis`](#EpiNow2.hsgp_periodic_basis)
- [`EpiNow2.infections_model`](#EpiNow2.infections_model)
- [`EpiNow2.renewal_infections`](#EpiNow2.renewal_infections)
- [`EpiNow2.run_inference`](#EpiNow2.run_inference)
- [`EpiNow2.truncation_model`](#EpiNow2.truncation_model)

## Internal API

EpiNow2.BackcalcOpts

```julia
BackcalcOpts(; prior, prior_window, rt_window)
```

Back-calculation options. Construct with [`backcalc_opts`](/lib/public#EpiNow2.backcalc_opts).

EpiNow2.DelayOpts

```julia
DelayOpts(; dist, weight_prior)
```

Reporting delay options. Construct with [`delay_opts`](/lib/public#EpiNow2.delay_opts).

EpiNow2.EpiData

```julia
EpiData
```

Validated epidemiological time series data for use with `estimate_infections` and `epinow`.

**Required columns**
- `date::Vector{Date}` — observation dates (must be contiguous)

- `confirm::Vector{Int}` — confirmed case counts

**Optional columns**
- `accumulate::Vector{Bool}` — whether to accumulate to next data point

Construct via `EpiData(df::DataFrame)` which validates and sorts.

EpiNow2.EpiNow2Fit

```julia
EpiNow2Fit
```

Container for inference results. Holds the MCMC chain, generated quantities (infections, R, reports from model return values), and metadata for date mapping.

EpiNow2.EpinowResult

```julia
EpinowResult
```

Result of `epinow()`.

EpiNow2.EstimateDistArgs

```julia
EstimateDistArgs
```

Configuration arguments for `estimate_dist()`. Mirrors EpiNow2 R v1.8's `epinowfit` `args` field.

EpiNow2.EstimateDistResult

```julia
EstimateDistResult
```

Result of `estimate_dist()`. Holds the underlying FlexiChains `chain`, the configuration `args`, the (preprocessed) `observations`, and a posterior-mean `UncertainDistribution` for downstream use in `delay_opts()` / `gt_opts()` / `trunc_opts()`.

EpiNow2.EstimateInfectionsArgs

```julia
EstimateInfectionsArgs
```

Captures the configuration arguments passed to `estimate_infections()`. Mirrors the `args` field of EpiNow2 R's v1.8 `epinowfit` S3 class so that a fitted result can be inspected (and in principle replayed) without referring back to the original call.

EpiNow2.EstimateInfectionsResult

```julia
EstimateInfectionsResult
```

Result of `estimate_infections()`. Fields:
- `fit`: the underlying `EpiNow2Fit` (chain + generated quantities + metadata)

- `args`: the `EstimateInfectionsArgs` capturing the call configuration

- `observations`: the input data as an `EpiData`

- `infections`, `reports`, `rt`, `growth_rate`: pre-computed posterior summaries. `reports` is the posterior predictive (includes observation noise); the latent expectation is in `reports_expected`.

- `timing`: elapsed inference seconds

EpiNow2.EstimateSecondaryArgs

```julia
EstimateSecondaryArgs
```

Captures the configuration arguments passed to `estimate_secondary()`. Mirrors the `args` field of EpiNow2 R's v1.8 `epinowfit` S3 class.

EpiNow2.EstimateSecondaryResult

```julia
EstimateSecondaryResult
```

Result of `estimate_secondary()`.

EpiNow2.EstimateTruncationArgs

```julia
EstimateTruncationArgs
```

Captures the configuration arguments passed to `estimate_truncation()`. Mirrors the `args` field of EpiNow2 R's v1.8 `epinowfit` S3 class.

EpiNow2.EstimateTruncationResult

```julia
EstimateTruncationResult
```

Result of `estimate_truncation()`.

EpiNow2.ForecastOpts

```julia
ForecastOpts(; horizon)
```

Forecast options. Construct with [`forecast_opts`](/lib/public#EpiNow2.forecast_opts).

EpiNow2.GPOpts

```julia
GPOpts(; basis_prop, boundary_scale, ls, alpha, kernel, matern_order, w0)
```

Options for the approximate Gaussian process. Construct with [`gp_opts`](/lib/public#EpiNow2.gp_opts).

EpiNow2.GTOpts

```julia
GTOpts(; dist, weight_prior)
```

Generation time options. Construct with [`gt_opts`](/lib/public#EpiNow2.gt_opts).

EpiNow2.InferenceOpts

```julia
InferenceOpts(; sampler, samples, warmup, chains, seed, target_acceptance,
              max_treedepth, progress, adtype)
```

Turing.jl inference options. Construct with [`inference_opts`](/lib/public#EpiNow2.inference_opts).

EpiNow2.ModelMetadata

```julia
ModelMetadata
```

Bookkeeping for mapping posterior samples back to dated epidemiological quantities.

EpiNow2.NegativeBinomial2

```julia
NegativeBinomial2(μ, φ)
```

Negative binomial parameterised by mean `μ` and precision `φ`. Var = μ + μ²/φ. Equivalent to Stan's neg_binomial_2. Only for use with non-AD-tracked arguments (e.g. for sampling).

EpiNow2.ObsOpts

```julia
ObsOpts(; family, dispersion, weight, week_effect, week_length, scale,
        likelihood)
```

Observation model options. Construct with [`obs_opts`](/lib/public#EpiNow2.obs_opts).

EpiNow2.RtOpts

```julia
RtOpts(; prior, use_rt, rw, future, fixed_from, gp_on, pop, pop_period,
       pop_floor)
```

Options for the time-varying reproduction number. Construct with [`rt_opts`](/lib/public#EpiNow2.rt_opts).

EpiNow2.SecondaryData

```julia
SecondaryData
```

Data for `estimate_secondary`: primary and secondary time series.

**Required columns**
- `date::Vector{Date}`

- `primary::Vector{Int}` — primary observations (e.g., cases)

- `secondary::Vector{Int}` — secondary observations (e.g., deaths)

EpiNow2.SecondaryOpts

```julia
SecondaryOpts(; type, cumulative, historic, primary_hist_additive,
              current, primary_current_additive)
```

Secondary observation model options. Construct with [`secondary_opts`](/lib/public#EpiNow2.secondary_opts).

EpiNow2.TruncOpts

```julia
TruncOpts(; dist, weight_prior)
```

Right-truncation options. Construct with [`trunc_opts`](/lib/public#EpiNow2.trunc_opts).

EpiNow2._chain_vector

Extract a scalar chain parameter as a per-sample vector, or `nothing`.

EpiNow2._dneg_mgf_dr

```julia
_dneg_mgf_dr(r, w)
```

Derivative of the negative MGF w.r.t. r.

EpiNow2._draw_obs

Draw one integer observation from the fitted observation model: NegBin when `family == negbin` and an overdispersion is given, Poisson otherwise. `μ` is clamped to a safe positive range, and extreme overdispersion falls back to Poisson to avoid degenerate NegBin draws.

EpiNow2._draw_obs_predictive

```julia
_draw_obs_predictive(expected, family, phi_samples)
```

Draw an integer posterior-predictive matrix from a matrix of latent expectations by sampling the fitted observation model per posterior sample. `phi_samples[i]` is the overdispersion for sample `i` (NegBin only). A fixed local RNG makes the draws reproducible for a given fit.

EpiNow2._drop_zero_delay

```julia
_drop_zero_delay(pmf)
```

Drop the P(delay=0) element from a PMF and renormalise.

EpiNow2._extract_generated_quantities

Extract generated quantities by replaying the model for each posterior draw.

Uses `Turing.returned(model, chain)` so that array-valued parameters (e.g. `gp_z[1..N]`, `rw_noise[1..N]`) are correctly conditioned on their per-sample values. The previous hand-rolled approach (`VarName{Symbol("gp_z[1]")}() => …`) constructed VarNames with the literal symbol `:gp_z[1]` rather than the proper `VarName{:gp_z}` + `IndexLens((1,))`, which silently re-sampled the array params from the prior on replay and produced summaries inconsistent with the chain's posterior (most visibly: a flat posterior median Rt that didn't track the data, even though the chain itself sampled correctly).

EpiNow2._extract_uncertain

Extract UncertainDistribution components from any delay specification.

EpiNow2._gq_matrix

Collect a generated-quantities field into an `(n_dates × n_samples)` matrix. Returns `(nothing, dates)` when the field is absent (model variant).

EpiNow2._neg_mgf

```julia
_neg_mgf(r, w)
```

Negative moment generating function of the generation interval: Σ w[i] * exp(-r*i).

EpiNow2._negbin2_loglik

```julia
_negbin2_loglik(cases, reports, φ, n)
```

Sum of `_negbin2_logpmf` over the first `n` observations, with the mean floored at 1e-6.

EpiNow2._negbin2_logpmf

```julia
_negbin2_logpmf(y, μ, φ)
```

Log-PMF of NegativeBinomial2(μ, φ) at y. AD-compatible: avoids constructing a NegativeBinomial distribution with tracked parameters. Uses the standard formula: log p(y|μ,φ) = logΓ(y+φ) - logΓ(φ) - logΓ(y+1)     + φ log(φ/(μ+φ)) + y log(μ/(μ+φ))

EpiNow2._r_bridge_convert_samples_df

```julia
_r_bridge_convert_samples_df(result)
```

Render `get_samples(result)` with `Date` and `Symbol` columns coerced to `String`. JuliaConnectoR can serialise strings cleanly but stumbles on `Date` / `Symbol`; doing the coercion on the Julia side avoids brittle post-hoc fixups in R.

EpiNow2._r_bridge_get_secondary_samples

```julia
_r_bridge_get_secondary_samples(result)
```

Flatten the `expected` field of each generated quantity in an `EstimateSecondaryResult` into a long-format DataFrame with columns (date, variable, sample, value). Called from R's `get_samples.estimate_secondary()`.

EpiNow2._renewal_negbin_loglik

```julia
_renewal_negbin_loglik(log_R, initial_infections, gt_pmf, delay_pmf,
                       multiplier, φ, cases, n)
```

Negative binomial log likelihood of the first `n` cases, with means from the renewal equation with Rt `exp.(_log_rt(log_R))`, the delay convolution and a per-day `multiplier` (day of week, fraction observed, truncation): the same as composing `renewal_infections`, `convolve` and `_negbin2_loglik`.

EpiNow2._shifted_cases

```julia
_shifted_cases(confirm, shift, window, horizon)
```

Reported cases moved earlier by `shift` days, smoothed over `window` days and extended by a log-linear fit, following R's `create_shifted_cases()`. Returns values for the `shift` seeding days, the observations and `horizon` forecast days.

EpiNow2._show_tree

Print a delay distribution in R's indented tree format.

EpiNow2._summarise_gq

Extract a named field from generated quantities across all samples, compute summary statistics.

EpiNow2._summarise_gq_predictive

Summarise the posterior predictive of a generated-quantities field: add observation noise to the latent expectation before computing summary stats.

EpiNow2._truncate_obs

```julia
_truncate_obs(reports, rev_cmf, reconstruct) -> Vector
```

Apply (or, when `reconstruct`, reverse) right-truncation to the final `length(rev_cmf)` entries of `reports`, mirroring EpiNow2's Stan `truncate_obs`. `rev_cmf` is the reversed cumulative truncation mass, so the most recent entry is scaled by the smallest reporting fraction.

EpiNow2.apply_day_of_week

```julia
apply_day_of_week(expected, effect, start_day, n)
```

Scale expected values by day-of-week effects. AD-safe (no mutation).

EpiNow2.assemble_model

```julia
assemble_model(data, gt, delays, truncation, rt, backcalc, gp, obs,
               forecast)
```

Translate EpiNow2 options into a configured Turing model with all structural choices baked in.

EpiNow2.calculate_secondary

```julia
calculate_secondary(scaled_primary, conv_primary, cumulative, historic,
                    primary_hist_additive, current, primary_current_additive;
                    eps=1e-6)
```

Combine a scaled primary series and its delay-convolution into an expected secondary series, following EpiNow2 R's `calculate_secondary` logic. The boolean flags come from [`secondary_opts`](/lib/public#EpiNow2.secondary_opts):
- `cumulative`     — carry the previous value forward (stock, e.g. prevalence)

- `historic`       — add (`primary_hist_additive`) or subtract the convolved history

- `current`        — add (`primary_current_additive`) or subtract the current primary

For `incidence` this returns `conv_primary`; for `prevalence` it returns the running balance `prev − outflow + inflow` (i.e. occupancy), not merely the cumulative outflow. AD-safe (works with ForwardDiff dual numbers).

EpiNow2.check_gp_lengthscale

```julia
check_gp_lengthscale(rho, metadata)
```

Warn when the posterior median GP lengthscale `rho` falls outside the range the Hilbert space approximation represents accurately, as R's `check_gp_lengthscale()` does.

EpiNow2.convolve

```julia
convolve(signal, kernel)
```

Discrete convolution of a time series with a delay kernel (PMF). Returns a vector of the same length as `signal`. Compatible with ForwardDiff.

EpiNow2.diagSPD_EQ

```julia
diagSPD_EQ(alpha, rho, L, n_basis)
```

Diagonal spectral density for squared exponential (exponentiated quadratic) kernel.

EpiNow2.diagSPD_Matern12

```julia
diagSPD_Matern12(alpha, rho, L, n_basis)
```

Diagonal spectral density for Matérn 1/2 kernel (Ornstein-Uhlenbeck). Matches Stan: `alpha * sqrt(2 / (rho * (1/rho² + ω²)))`.

EpiNow2.diagSPD_Matern32

```julia
diagSPD_Matern32(alpha, rho, L, n_basis)
```

Diagonal spectral density for Matérn 3/2 kernel. Matches Stan: `2 * alpha * (sqrt(3)/rho)^1.5 / ((sqrt(3)/rho)^2 + ω²)`.

EpiNow2.diagSPD_Matern52

```julia
diagSPD_Matern52(alpha, rho, L, n_basis)
```

Diagonal spectral density for Matérn 5/2 kernel. Matches Stan: `alpha * sqrt(16 * (sqrt(5)/rho)^5 / (3 * ((sqrt(5)/rho)² + ω²)³))`.

EpiNow2.diagSPD_Periodic

```julia
diagSPD_Periodic(alpha, rho, n_basis)
```

Diagonal spectral density for periodic kernel. Uses modified Bessel function of the first kind. Matches Stan: `q[j] = exp(log(alpha) + 0.5*(log(2) - a + log_besselI(j, a)))`. Returns vector of length 2*n_basis (cos + sin components).

EpiNow2.discretise_ad

```julia
discretise_ad(d::Distribution, max_val::Int)
```

Discretise a continuous distribution into a PMF over delays `0:(max_val - 1)` using double interval censoring, normalised to sum to one. AD-compatible for use inside Turing `@model` functions.

Gamma and lognormal delays have closed-form methods. Other distributions go through CensoredDistributions.jl.

EpiNow2.gp_basis_settings

```julia
gp_basis_settings(gp::GPOpts, n::Int) -> (L, M)
```

Boundary factor `L` and number of basis functions `M` of the Hilbert space approximation to a GP over `n` time points. Values left as `nothing` in `gp` are chosen from the lengthscale prior so that lengthscales between its 5% and 95% quantiles are approximated well, as in R's `gp_basis_settings()`.

EpiNow2.gp_ls_range

```julia
gp_ls_range(gp::GPOpts, n, L, M) -> (lower, upper)
```

Range of lengthscales (in days) that a Hilbert space GP approximation with boundary factor `L` and `M` basis functions over `n` time points represents accurately.

EpiNow2.hsgp_basis

```julia
hsgp_basis(n_basis, boundary, n_times)
```

Compute HSGP basis functions matching Stan's implementation. Returns matrix of shape (n_times, n_basis).

Stan normalisation: x = 2*(x - mean(x)) / (max(x) - 1), giving x ∈ [-1, 1]. L = boundary * (max(x) - min(x)) / 2 (half-range scaled by boundary).

EpiNow2.hsgp_coefficients

```julia
hsgp_coefficients(n_basis, boundary, alpha, rho, kernel, matern_order)
```

Compute spectral density weights for HSGP basis functions using kernel-specific closed forms matching Stan.

EpiNow2.hsgp_periodic_basis

```julia
hsgp_periodic_basis(n_basis, w0, n_times)
```

Compute periodic HSGP basis functions: [cos(m_w0_x), sin(m_w0_x)] for m = 1..n_basis. Returns matrix of shape (n_times, 2*n_basis).

EpiNow2.infections_model

```julia
infections_model(data, gt_pmf, delay_pmf, ...)
```

The core Turing model for EpiNow2's `estimate_infections`.

Generative process:
1. Sample Rt trajectory (GP / random walk / fixed)

2. Generate infections via renewal equation

3. Convolve with reporting delay

4. Apply day-of-week effects

5. Observe with NegBin/Poisson likelihood

EpiNow2.renewal_infections

```julia
renewal_infections(R, initial_infections, gt_pmf, n_times)
```

Generate infections via the renewal equation. Pre-allocates the output vector and fills sequentially. Compatible with ForwardDiff.

EpiNow2.run_inference

```julia
run_inference(model, opts::InferenceOpts) -> EpiNow2Fit
```

Run Bayesian inference on the assembled Turing model.

EpiNow2.truncation_model

```julia
truncation_model(obs, obs_dist, trunc, trunc_fixed_pmf, family,
                 dispersion_prior, noise_prior, likelihood, prior_weight)
```

Turing model for `estimate_truncation()`, following R's `estimate_truncation.stan`. The most complete (last) snapshot is reconstructed without truncation, truncation is re-applied to map it onto each earlier snapshot, and the earlier snapshots are observed with negative binomial or Poisson noise around that, plus an additive `sigma`.

`trunc` is the uncertain truncation distribution, or `nothing` when the truncation PMF `trunc_fixed_pmf` (from delay 0) is fixed.
