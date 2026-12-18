# ── Turing model implementations ─────────────────────────────────────────
#
# Direct Turing.jl implementations of EpiNow2's epidemiological models.
# Helper functions are AD-compatible with ForwardDiff.

# ══════════════════════════════════════════════════════════════════════════
# Core mathematical components (AD-safe)
# ══════════════════════════════════════════════════════════════════════════

# ── Susceptible depletion ────────────────────────────────────────────────

# The infections drawn from the susceptible pool `s` by a step asking for
# `v` are `S (1 - exp(-v / S))` with `S = max(floor, s)`. The floor avoids
# `0 / 0` once the pool is spent. The pool is `pop` less the cumulative
# infections.
struct SusceptibleDraw{T}
    floor::T
end
function ComposableRecurrences.step(::SusceptibleDraw, θ, v, s)
    S = max(θ.floor, s)
    infections = -S * expm1(-v / S)
    return infections, s - infections
end

# Renewal infections after `seed` with `pop` susceptibles, undepleted for the
# first `free_days` days. Returns the infections and infectiousness of the
# days after the seed.
function _depleted_renewal(gt_pmf, R, seed, pop, pop_floor, free_days = 0)
    free = Recurrence(gt_pmf)(R[1:free_days]; history = seed, record = Pressure())
    seen = vcat(seed, free.y)
    pool = Depletion(
        pop, SusceptibleDraw(pop_floor); pools = (; S = max(pop - sum(seen), 0))
    )
    depleted = Recurrence(gt_pmf; modifiers = (pool,))(
        R[(free_days + 1):end]; history = seen, record = Pressure()
    )
    return (;
        y = vcat(free.y, depleted.y), pressure = vcat(free.pressure, depleted.pressure),
    )
end

# ── HSGP: Hilbert space Gaussian process approximation ───────────────────

# ── HSGP approximation settings ──────────────────────────────────────────

# Half the range of the time points the GP is defined on.
gp_half_range(n::Int) = max(n - 1, 1) / 2

# Constants (m_factor, c_factor) from Riutort-Mayol et al. (2023) relating
# the lengthscale to the number of basis functions and the boundary that
# approximate it well; c_factor is unused for the periodic kernel.
function gp_approx_constants(kernel::GPKernel, matern_order::Float64)
    kernel == periodic && return (m_factor = 3.72, c_factor = NaN)
    (kernel == se || isinf(matern_order)) &&
        return (m_factor = 1.75, c_factor = 3.2)
    matern_order == 2.5 && return (m_factor = 2.65, c_factor = 4.1)
    matern_order == 0.5 && return (m_factor = 8.6, c_factor = 4.5)
    return (m_factor = 3.42, c_factor = 4.5)
end

# Quantiles of the lengthscale prior restricted to positive values.
function gp_ls_quantiles(ls::Distribution, probs = (0.05, 0.95))
    p_lower = cdf(ls, 0.0)
    return [quantile(ls, p_lower + p * (1 - p_lower)) for p in probs]
end

"""
    gp_basis_settings(gp::GPOpts, n::Int) -> (L, M)

Boundary factor `L` and number of basis functions `M` of the Hilbert space
approximation to a GP over `n` time points. Values left as `nothing` in `gp`
are chosen from the lengthscale prior so that lengthscales between its 5% and
95% quantiles are approximated well, as in R's `gp_basis_settings()`.
"""
function gp_basis_settings(gp::GPOpts, n::Int)
    S = gp_half_range(n)
    is_periodic = gp.kernel == periodic
    constants = gp_approx_constants(gp.kernel, gp.matern_order)
    q = gp_ls_quantiles(gp.ls)
    L = if is_periodic
        something(gp.boundary_scale, 1.5)
    else
        something(gp.boundary_scale, max(1.2, constants.c_factor * q[2] / S))
    end
    M = if isnothing(gp.basis_prop)
        ceil(Int, constants.m_factor * (is_periodic ? 1.0 : L) * S / q[1])
    else
        ceil(Int, n * gp.basis_prop)
    end
    return (Float64(L), max(1, M))
end

"""
    gp_ls_range(gp::GPOpts, n, L, M) -> (lower, upper)

Range of lengthscales (in days) that a Hilbert space GP approximation with
boundary factor `L` and `M` basis functions over `n` time points represents
accurately.
"""
function gp_ls_range(gp::GPOpts, n::Int, L::Float64, M::Int)
    constants = gp_approx_constants(gp.kernel, gp.matern_order)
    S = gp_half_range(n)
    is_periodic = gp.kernel == periodic
    return (
        constants.m_factor * (is_periodic ? 1.0 : L) * S / M,
        is_periodic ? Inf : L * S / constants.c_factor,
    )
end

"""
    hsgp_basis(n_basis, boundary, n_times)

Compute HSGP basis functions matching Stan's implementation.
Returns matrix of shape (n_times, n_basis).

Stan normalisation: x = 2*(x - mean(x)) / (max(x) - 1), giving x ∈ [-1, 1].
L = boundary * (max(x) - min(x)) / 2 (half-range scaled by boundary).
"""
function hsgp_basis(n_basis::Int, boundary::Float64, n_times::Int)
    # Normalise x to [-1, 1] matching Stan
    x_raw = collect(1.0:n_times)
    x_mean = mean(x_raw)
    x_range = n_times > 1 ? (x_raw[end] - x_raw[1]) : 1.0
    x = 2.0 .* (x_raw .- x_mean) ./ x_range

    L = boundary  # boundary * half-range of normalised x (which is 1)

    basis = Matrix{Float64}(undef, n_times, n_basis)
    for j in 1:n_basis
        λ = j * π / (2.0 * L)
        @. basis[:, j] = sin(λ * (x + L)) / sqrt(L)
    end
    return basis
end

"""
    diagSPD_Matern32(alpha, rho, L, n_basis)

Diagonal spectral density for Matérn 3/2 kernel.
Matches Stan: `2 * alpha * (sqrt(3)/rho)^1.5 / ((sqrt(3)/rho)^2 + ω²)`.
"""
function diagSPD_Matern32(alpha, rho, L, n_basis)
    factor = 2.0 * alpha * (sqrt(3.0) / rho)^1.5
    return [
        factor / ((sqrt(3.0) / rho)^2 + (j * π / (2.0 * L))^2)
            for j in 1:n_basis
    ]
end

"""
    diagSPD_Matern12(alpha, rho, L, n_basis)

Diagonal spectral density for Matérn 1/2 kernel (Ornstein-Uhlenbeck).
Matches Stan: `alpha * sqrt(2 / (rho * (1/rho² + ω²)))`.
"""
function diagSPD_Matern12(alpha, rho, L, n_basis)
    return [
        alpha * sqrt(2.0 / (rho * (1.0 / rho^2 + (j * π / (2.0 * L))^2)))
            for j in 1:n_basis
    ]
end

"""
    diagSPD_Matern52(alpha, rho, L, n_basis)

Diagonal spectral density for Matérn 5/2 kernel.
Matches Stan: `alpha * sqrt(16 * (sqrt(5)/rho)^5 / (3 * ((sqrt(5)/rho)² + ω²)³))`.
"""
function diagSPD_Matern52(alpha, rho, L, n_basis)
    factor = 16.0 * (sqrt(5.0) / rho)^5
    return [
        alpha * sqrt(factor / (3.0 * ((sqrt(5.0) / rho)^2 + (j * π / (2.0 * L))^2)^3))
            for j in 1:n_basis
    ]
end

"""
    diagSPD_EQ(alpha, rho, L, n_basis)

Diagonal spectral density for squared exponential (exponentiated quadratic) kernel.
"""
function diagSPD_EQ(alpha, rho, L, n_basis)
    return [
        alpha * sqrt(sqrt(2.0 * π) * rho) *
            exp(-0.25 * (rho * j * π / (2.0 * L))^2)
            for j in 1:n_basis
    ]
end

"""
    diagSPD_Periodic(alpha, rho, n_basis)

Diagonal spectral density for periodic kernel.
Uses modified Bessel function of the first kind.
Matches Stan: `q[j] = exp(log(alpha) + 0.5*(log(2) - a + log_besselI(j, a)))`.
Returns vector of length 2*n_basis (cos + sin components).
"""
function diagSPD_Periodic(alpha, rho, n_basis)
    a = 1.0 / rho^2
    q = [
        exp(
            log(alpha) + 0.5 * (
                log(2.0) - a +
                    log(besseli(j, a))
            )
        ) for j in 1:n_basis
    ]
    return vcat(q, q)
end

"""
    hsgp_periodic_basis(n_basis, w0, n_times)

Compute periodic HSGP basis functions: [cos(m*w0*x), sin(m*w0*x)]
for m = 1..n_basis. Returns matrix of shape (n_times, 2*n_basis).
"""
function hsgp_periodic_basis(n_basis::Int, w0::Float64, n_times::Int)
    x_raw = collect(1.0:n_times)
    x_mean = mean(x_raw)
    x_range = n_times > 1 ? (x_raw[end] - x_raw[1]) : 1.0
    x = 2.0 .* (x_raw .- x_mean) ./ x_range

    basis = Matrix{Float64}(undef, n_times, 2 * n_basis)
    for m in 1:n_basis
        mw0x = w0 .* x .* m
        basis[:, m] = cos.(mw0x)
        basis[:, n_basis + m] = sin.(mw0x)
    end
    return basis
end

"""
    hsgp_coefficients(n_basis, boundary, alpha, rho, kernel, matern_order)

Compute spectral density weights for HSGP basis functions using
kernel-specific closed forms matching Stan.
"""
function hsgp_coefficients(
        n_basis::Int, boundary::Float64,
        alpha, rho, kernel::GPKernel, matern_order::Float64
    )
    return if kernel == se
        diagSPD_EQ(alpha, rho, boundary, n_basis)
    elseif kernel == matern
        if matern_order ≈ 0.5
            diagSPD_Matern12(alpha, rho, boundary, n_basis)
        elseif matern_order ≈ 1.5
            diagSPD_Matern32(alpha, rho, boundary, n_basis)
        elseif matern_order ≈ 2.5
            diagSPD_Matern52(alpha, rho, boundary, n_basis)
        else
            error("Unsupported Matérn order: $matern_order. Use 0.5, 1.5, or 2.5")
        end
    elseif kernel == periodic
        diagSPD_Periodic(alpha, rho, n_basis)
    else
        error("Unsupported GP kernel: $kernel")
    end
end

# ── Day-of-week effect ───────────────────────────────────────────────────

"""
    ObsData(y)

Observed counts with what the likelihoods need from them: the counts as
floats and the sum of their log factorials, which is data and so computed
once.
"""
struct ObsData
    y::Vector{Int}
    yf::Vector{Float64}
    log_factorials::Float64
end
ObsData(y::AbstractVector{<:Integer}) = ObsData(
    collect(Int, y), Float64.(y), sum(k -> loggamma(k + 1.0), y; init = 0.0)
)

"""
    UncertainDelays(dist, weight = 1.0; post = identity)

A delay specification split for the model: its uncertain components, their
joint prior (built once, `nothing` without any), the PMF of the fixed components, the weight of the
prior (the number of observed time points when `weight_prior` is set, as in
R, otherwise 1) and the function `post` applied to the PMF. The model samples
`prior`, then builds the PMF with `_delay_pmf`.
"""
struct UncertainDelays{U <: Tuple, P, F <: AbstractVector{Float64}, G}
    uncertain::U
    prior::P
    fixed_pmf::F
    weight::Float64
    post::G
end
function UncertainDelays(dist, weight = 1.0; post = identity)
    weight >= 1 || throw(ArgumentError("a delay prior weight must be at least 1"))
    uncertain = Tuple(_extract_uncertain(dist))
    return UncertainDelays(
        uncertain, isempty(uncertain) ? nothing : _joint_prior(uncertain),
        _fixed_pmf(dist), Float64(weight), post
    )
end

# ── Pieces of the model chosen at assembly ──────────────────────────────

# A quantity that varies over time, as R's state engine builds Rt and the
# back-calculation scaling: a level plus a GP, with design `gp` for its
# weighted basis coefficients, plus random walk steps at breakpoints, with
# design `rw`. A component that is not used has no columns.
struct LatentState
    gp::Matrix{Float64}
    rw::Matrix{Float64}
end
_state_path(s::LatentState, level, gp_w, rw_w) = level .+ s.gp * gp_w .+ s.rw * rw_w
# The state on the first day, without the rest of the path.
function _state_at_first(s::LatentState, level, gp_w, rw_w)
    return level + _first_row_dot(s.gp, gp_w) + _first_row_dot(s.rw, rw_w)
end
function _first_row_dot(M, w)
    return sum(M[1, j] * w[j] for j in eachindex(w); init = zero(eltype(w)))
end

# How infections arise: from Rt (the exponential of the state) by the
# renewal equation, or by back-calculation, scaling the shifted cases by the
# exponential of the state. Each is a type, so the model's branches fold
# away when it is compiled.
struct RenewalLatent
    state::LatentState
    seeding_time::Int
    # Days before depletion starts (`pop_forecast`), and the floor of the
    # susceptible pool.
    free_days::Int
    pop_floor::Float64
end

struct BackcalcLatent
    state::LatentState
    seeding_time::Int
    shifted_cases::Vector{Float64}
    prior::BackcalcPrior
    # Windows of the centred moving average of Rt and their widths.
    window_starts::Vector{Int}
    window_ends::Vector{Int}
    window_widths::Vector{Int}
end

# The day of the week of each reported day, as an index into the effect.
struct WeekEffect
    day::Vector{Int}
    length::Int
end

# Days whose reports are summed into the next reporting day: `ends` closes
# each window and `slot[t]` is the window that day `t` reports, or 0.
struct Accumulation
    ends::Vector{Int}
    slot::Vector{Int}
end
function Accumulation(accumulate::AbstractVector{Bool})
    ends = findall(!, accumulate)
    slot = zeros(Int, length(accumulate))
    slot[ends] .= eachindex(ends)
    return Accumulation(ends, slot)
end

struct NegBinObs end
struct PoissonObs end
_obs_family(family::ObsFamily) = family == negbin ? NegBinObs() : PoissonObs()

# ══════════════════════════════════════════════════════════════════════════
# Turing models
# ══════════════════════════════════════════════════════════════════════════

"""
    infections_model(cases, pop, pop_prior, setup)

The core Turing model for EpiNow2's `estimate_infections`.

Generative process:
1. Sample Rt trajectory (GP / random walk / fixed)
2. Generate infections via renewal equation
3. Convolve with reporting delay
4. Apply day-of-week effects
5. Observe with NegBin/Poisson likelihood

Every parameter is sampled first; `_observe` then maps them to the
expected reports and the likelihood in one call.
"""
@model function infections_model(
        cases::ObsData,
        pop::Float64,
        pop_prior::Union{Distribution, Nothing},
        # Everything else, in one `NamedTuple`: a model with more than 32
        # arguments is called through a dynamic splat, which Enzyme cannot
        # differentiate and Mooncake is slow on.
        setup::NamedTuple
    )
    (;
        gt_pmf,
        delay_pmf,
        initial_infections_guess,
        latent,
        use_gp,
        gp_n_basis,
        gp_boundary,
        gp_kernel,
        gp_matern_order,
        n_noise_terms,
        week,
        rt_prior,
        gp_alpha_prior,
        gp_ls_prior,
        obs_dispersion_prior,
        obs_scale_prior,
        gt,
        delay,
        trunc,
        obs_weight,
        bp_n,
        family,
    ) = setup

    # ── Uncertain delay parameters ────────────────────────────────────
    # When delay distributions have uncertain parameters, sample them and
    # recompute the PMF, convolved with any fixed components. Each delay's
    # prior is weighted as R's `weight_prior` does.
    if !isempty(gt.uncertain)
        gt_params ~ gt.prior
        Turing.@addlogprob! _prior_weight_logp(gt, gt_params)
        gt_pmf = _delay_pmf(gt, gt_params)
    end

    if !isempty(delay.uncertain)
        delay_params ~ delay.prior
        Turing.@addlogprob! _prior_weight_logp(delay, delay_params)
        delay_pmf = _delay_pmf(delay, delay_params)
    end

    # ── Time-varying state ───────────────────────────────────────────
    # As in R, Rt and the back-calculation scaling are one kind of state: a
    # level plus a GP and random walk steps at breakpoints (`LatentState`).
    # For Rt the level is sampled: the mean of log Rt over the observed
    # window, which keeps it from trading off against the GP and breakpoint
    # paths. The user's Rt prior applies to the derived initial Rt, R[1],
    # below.
    if latent isa RenewalLatent
        R_mean ~ Turing.FlatPos(0.0)
    end

    # Weights of the GP basis and random walk steps; zero-length vectors, not
    # `nothing`, without them, so that their types are the same whether or
    # not they are used (Enzyme rejects unions).
    gp_w = zeros(size(latent.state.gp, 2))
    if use_gp
        gp_alpha ~ truncated(gp_alpha_prior; lower = 0.0)
        gp_rho ~ truncated(gp_ls_prior; lower = 0.0)
        rescaled_rho = 2.0 * gp_rho / max(n_noise_terms - 1, 1)
        # Periodic kernel uses 2*n_basis terms (cos + sin components)
        n_gp_terms = gp_kernel == periodic ? 2 * gp_n_basis : gp_n_basis
        gp_z ~ filldist(Normal(0.0, 1.0), n_gp_terms)
        spd_weights = hsgp_coefficients(
            gp_n_basis, gp_boundary,
            gp_alpha, rescaled_rho, gp_kernel, gp_matern_order
        )
        gp_w = spd_weights .* gp_z
    end

    bp_w = zeros(bp_n)
    if bp_n > 0
        bp_sd ~ truncated(Normal(0.0, 0.1); lower = 0.0)
        bp_effects ~ filldist(Normal(0.0, bp_sd), bp_n)
        bp_w = bp_effects
    end

    if latent isa RenewalLatent
        # Prior on R[1]. The sampler moves on R_mean, whose positivity
        # transform already contributes log(R_mean), so the Jacobian of the
        # map to R[1] is log(R[1]) - log(R_mean).
        log_R1 = _state_at_first(latent.state, log(R_mean), gp_w, bp_w)
        Turing.@addlogprob! logpdf(rt_prior, exp(log_R1)) + log_R1 - log(R_mean)

        # ── Initial conditions (seeding) ─────────────────────────────
        log_initial_infections ~ Normal(initial_infections_guess, 2.0)
        if !isnothing(obs_scale_prior)
            frac_observed ~ obs_scale_prior
        end
        log_seed_scale = !isnothing(obs_scale_prior) ?
            log_initial_infections - log(frac_observed) :
            log_initial_infections

        # Sample population if uncertain
        if !isnothing(pop_prior)
            pop ~ pop_prior
        end
        latent_params = (;
            level = log(R_mean), gp_w, bp_w, log_seed_scale, pop,
        )
    else
        latent_params = (; level = 0.0, gp_w, bp_w)
    end

    # ── Day-of-week effect ───────────────────────────────────────────
    week_effect_scaled = nothing
    if !isnothing(week)
        week_effect ~ Dirichlet(fill(1.0, week.length))
        week_effect_scaled = week_effect .* week.length
    end

    # ── Observation scale (fraction reported) ────────────────────────
    if !isnothing(obs_scale_prior) && latent isa BackcalcLatent
        frac_observed ~ obs_scale_prior
    end
    frac = isnothing(obs_scale_prior) ? nothing : frac_observed

    # ── Truncation adjustment ─────────────────────────────────────
    trunc_pmf = nothing
    if !isnothing(trunc)
        trunc_params ~ trunc.prior
        Turing.@addlogprob! _prior_weight_logp(trunc, trunc_params)
        trunc_pmf = _delay_pmf(trunc, trunc_params)
    end

    # ── Likelihood ───────────────────────────────────────────────────
    φ = nothing
    if family isa NegBinObs
        reporting_overdispersion ~ truncated(
            obs_dispersion_prior; lower = 0.0
        )
        φ = 1.0 / reporting_overdispersion^2
    end

    ll, out = _observe(
        (;
            latent_params..., gt_pmf, delay_pmf, week = week_effect_scaled,
            frac, trunc_pmf, φ,
        ),
        setup, cases
    )
    Turing.@addlogprob! obs_weight * ll
    return out
end

"""
    _observe(params, setup, cases)

Log likelihood of `cases` and the returned quantities (`infections`,
`reports`, `R`, `R_unadjusted`, `log_R`) of the infections model at its
sampled parameters `params`, with the fixed parts of the model in `setup`.
The map from parameters to likelihood is one call, so that under
ForwardDiff it is differentiated in one reverse pass (`_via_reverse`).
"""
_observe(θ::NamedTuple, s, cases) = _observe(_dual_type(θ), θ, s, cases)
_observe(::Type{D}, θ, s, cases) where {D <: ForwardDiff.Dual} =
    _via_reverse(D, _observe, θ, s, cases)
function _observe(::Nothing, θ, s, cases)
    (; infections, seed, R, R_adjusted, log_R) = _latent(s.latent, θ, s)
    # Reports: the infections, seeding period included, convolved with the
    # delay and scaled by the day-of-week effect and the fraction observed.
    reports = Convolution(θ.delay_pmf)(
        infections; history = seed, gain = _obs_gain(s.week, θ.week, θ.frac)
    )
    # As in R, truncation only enters the likelihood: the reports returned
    # stay untruncated, and only observed days are truncated.
    obs_reports = _truncate(reports, s.trunc_share, θ.trunc_pmf, s.n_times)
    ll = _loglik(s.family, cases, _accumulate(s.accumulate, obs_reports), θ.φ)
    # `R` is the depletion-adjusted (effective) reproduction number when
    # `pop > 0`; `R_unadjusted` is the transmission Rt assuming a fully
    # susceptible population (mirrors EpiNow2 R v1.8 split). When pop is
    # off, both are identical.
    return ll, (;
            infections, reports = _accumulate(s.accumulate, reports),
            R = R_adjusted, R_unadjusted = R, log_R,
        )
end

function _latent(l::RenewalLatent, θ, s)
    log_R = _state_path(l.state, θ.level, θ.gp_w, θ.bp_w)
    R = exp.(log_R)
    # The seed grows at the rate implied by R[1] up to the day before the
    # first infections.
    r = R_to_growth(R[1], θ.gt_pmf)
    seed = exponential_history(exp(θ.log_seed_scale - r), r, l.seeding_time)
    if θ.pop > 0
        run = _depleted_renewal(
            θ.gt_pmf, R, seed, θ.pop, l.pop_floor, l.free_days
        )
        # The depletion-adjusted Rt is the ratio of new infections to
        # infectiousness, floored to avoid 0 / 0.
        infections = run.y
        R_adjusted = infections ./ (1.0e-5 .+ run.pressure)
    else
        infections = Recurrence(θ.gt_pmf)(R; history = seed)
        R_adjusted = R
    end
    return (; infections, seed, R, R_adjusted, log_R)
end

function _latent(l::BackcalcLatent, θ, s)
    exp_noise = exp.(_state_path(l.state, θ.level, θ.gp_w, θ.bp_w))
    all_infections = if l.prior == bc_infections
        1.0e-5 .+ l.shifted_cases .* exp_noise
    elseif l.prior == bc_none
        1.0e-5 .+ exp_noise
    else  # bc_growth_rate
        first_infections = 1.0e-5 + l.shifted_cases[1] * exp_noise[1]
        vcat(first_infections, first_infections .* cumprod(exp_noise[2:end]))
    end
    seed = all_infections[1:l.seeding_time]
    infections = all_infections[(l.seeding_time + 1):end]
    # Rt as the infections over their infectiousness, smoothed by a centred
    # moving average. No depletion adjustment in back-calculation.
    raw_R = infections ./
        (1.0e-5 .+ pressure(Recurrence(θ.gt_pmf), infections; history = seed))
    R = window_sums(raw_R, l.window_starts, l.window_ends) ./ l.window_widths
    return (; infections, seed, R, R_adjusted = R, log_R = log.(R))
end

# The gain of the delay convolution: day-of-week effect and fraction
# observed.
_obs_gain(::Nothing, effect, frac) = _frac_gain(frac)
_obs_gain(w::WeekEffect, effect, frac) = effect[w.day] .* _frac_gain(frac)
_frac_gain(::Nothing) = true
_frac_gain(frac) = frac

# Observed days scaled by the share of their reports made by the end of the
# data, a fixed share or one from the sampled truncation PMF.
_truncate(reports, ::Nothing, ::Nothing, n) = reports
_truncate(reports, share::AbstractVector, ::Nothing, n) = _scale_first(reports, share)
_truncate(reports, ::Nothing, pmf, n) = _scale_first(reports, _reported_share(pmf, n))
_scale_first(x, share) = vcat(x[1:length(share)] .* share, x[(length(share) + 1):end])

# Reports of days that are not reported are added to the next reported day.
_accumulate(::Nothing, x) = x
function _accumulate(a::Accumulation, x)
    sums = window_sums(x, a.ends)
    return [k == 0 ? zero(eltype(sums)) : sums[k] for k in a.slot]
end

_loglik(::NegBinObs, cases, reports, φ) = _negbin2_loglik(cases, reports, φ)
_loglik(::PoissonObs, cases, reports, φ) = _poisson_loglik(cases, reports)

# ── ForwardDiff through one reverse pass ─────────────────────────────────

# ForwardDiff carries one partial per model parameter through every step of
# `_observe`, so its cost grows with the length of the series times the
# number of parameters. For a scalar result one reverse pass on plain
# numbers is cheaper: Mooncake takes it, through the ComposableRecurrences
# rules, and the partials of the result follow by the chain rule from its
# gradient and the partials of the inputs. A candidate for
# EpiAwareADTools, as nothing in it is specific to this model.

# The dual number type of the first dual input in `θ`, or `nothing`.
_dual_of(::Type{D}) where {D <: ForwardDiff.Dual} = D
_dual_of(::Type{<:AbstractArray{D}}) where {D <: ForwardDiff.Dual} = D
_dual_of(::Type) = nothing
@generated function _dual_type(θ::NamedTuple)
    for F in fieldtypes(θ)
        D = _dual_of(F)
        isnothing(D) || return :($D)
    end
    return :(nothing)
end

_value(x::ForwardDiff.Dual) = ForwardDiff.value(x)
_value(x::AbstractVector{<:ForwardDiff.Dual}) = ForwardDiff.value.(x)
_value(x) = x

# The partials of a scalar `y` of the inputs `x`, given the gradient `ȳ`
# of `y` with respect to the values of `x`: the sum of `ȳ` times the
# partials of `x` over the dual inputs.
_chain(p, x::ForwardDiff.Dual, ȳ) = p + ȳ * ForwardDiff.partials(x)
function _chain(p, x::AbstractVector{<:ForwardDiff.Dual}, ȳ)
    for i in eachindex(x, ȳ)
        p += ȳ[i] * ForwardDiff.partials(x[i])
    end
    return p
end
_chain(p, x, ȳ) = p
_chain(p, ::Tuple{}, ::Tuple{}) = p
_chain(p, xs::Tuple, ȳs::Tuple) =
    _chain(_chain(p, first(xs), first(ȳs)), Base.tail(xs), Base.tail(ȳs))

"""
    _via_reverse(D, f, θ, args...)

`f(nothing, θ, args...)`, which returns a scalar and other quantities, at
inputs `θ` holding ForwardDiff dual numbers of type `D`: the scalar as a dual
number from one Mooncake reverse pass on the values of `θ`, and the other
quantities as plain numbers.
"""
function _via_reverse(::Type{D}, f, θ::NamedTuple, args...) where {D}
    y, extras, ȳ = _value_and_gradient(_Unaliased(f), map(_value, θ), args)
    partials = _chain(zero(ForwardDiff.partials(zero(D))), values(θ), values(ȳ))
    return D(y, partials), extras
end

_copied(x::NamedTuple) = map(_copied, x)
_copied(x::AbstractArray) = copy(x)
_copied(x) = x

# `f` with its other quantities copied: Mooncake refuses a result in which
# two arrays are the same.
struct _Unaliased{F}
    f::F
end
function (u::_Unaliased)(args...)
    y, extras = u.f(args...)
    return y, _copied(extras)
end

# The value of `f(nothing, θ, args...)` and the gradient of its scalar,
# from Mooncake's prepared pullback for `f` and the types of its inputs,
# kept per task with the last result, which the further chunks of a
# ForwardDiff gradient reuse.
function _value_and_gradient(f, θ, args)
    store = get!(() -> IdDict{Any, Any}(), task_local_storage(), :_epinow2_reverse)
    key = (f, typeof(θ), args)
    entry = get(store, key, nothing)
    if entry === nothing
        # The other quantities of the result, whose zero is their cotangent.
        extras = last(f(nothing, θ, args...))
        cache = Mooncake.prepare_pullback_cache(f, nothing, θ, args...)
        entry = Ref{Any}((; cache, extras, θ = nothing, result = nothing))
        store[key] = entry
    end
    e = entry[]
    if !isequal(e.θ, θ)
        ȳ = (1.0, Mooncake.zero_tangent(e.extras))
        (y, extras), pb = Mooncake.value_and_pullback!!(
            e.cache, ȳ, f, nothing, θ, args...
        )
        # The cache owns the arrays it returns, so they are copied.
        result = (y, _copied(extras), _copied(pb[3]))
        entry[] = (; e.cache, e.extras, θ = _copied(θ), result)
    end
    return entry[].result
end

"""
    NegativeBinomial2(μ, φ)

Negative binomial parameterised by mean `μ` and precision `φ`.
Var = μ + μ²/φ. Equivalent to Stan's neg_binomial_2.
Only for use with non-AD-tracked arguments (e.g. for sampling).
"""
function NegativeBinomial2(μ, φ)
    p = φ / (μ + φ)
    r = φ
    return NegativeBinomial(r, p)
end

# Mean of each observation, floored at 1e-6, for the first `length(obs.y)`
# reports.
_floored_means(obs::ObsData, reports) = max.(reports[1:length(obs.y)], 1.0e-6)

"""
    _negbin2_loglik(obs, reports, φ)

Log likelihood of the counts `obs` under NegativeBinomial2(μ, φ), with the
means `reports` floored at 1e-6. AD-compatible: avoids constructing a
distribution with tracked parameters. Uses
log p(y|μ,φ) = logΓ(y+φ) - logΓ(φ) - logΓ(y+1)
    + φ log(φ/(μ+φ)) + y log(μ/(μ+φ)).
"""
function _negbin2_loglik(obs::ObsData, reports::AbstractVector, φ)
    μ = _floored_means(obs, reports)
    y = obs.yf
    # log1p keeps the derivatives finite at very large means, where
    # reverse-mode AD of `log(φ / (μ + φ))` underflows to zero.
    return sum(@. loggamma(y + φ) - φ * log1p(μ / φ) - y * log1p(φ / μ)) -
        length(y) * loggamma(φ) - obs.log_factorials
end

"""
    _poisson_loglik(obs, reports)

Log likelihood of the counts `obs` under Poisson(μ), with the means
`reports` floored at 1e-6. Unlike `logpdf(Poisson(μ), y)`, a NaN mean gives a
NaN log density, which the sampler rejects, rather than an error.
"""
function _poisson_loglik(obs::ObsData, reports::AbstractVector)
    μ = _floored_means(obs, reports)
    return sum(@. obs.yf * log(μ) - μ) - obs.log_factorials
end

# ── Observation scaling ──────────────────────────────────────────────────

# ── Linear predictor of log Rt ──────────────────────────────────────────

# Design matrices of the GP and breakpoint terms of log Rt over
# `total_times` days. A non-stationary GP enters as the cumulative sum of
# daily increments from 0; GP paths shorter than `total_times` hold their
# last value. Both paths except the stationary GP are centred over the
# first `n_observed` days. A term that is not used has no columns.
function _rt_design(
        basis_matrix, stationary::Bool, total_times::Int, n_observed::Int,
        bp_n::Int, bps
    )
    centre(M) = M .- mean(M[1:n_observed, :]; dims = 1)
    gp = if isnothing(basis_matrix)
        zeros(total_times, 0)
    else
        raw = stationary ? basis_matrix :
            vcat(zeros(1, size(basis_matrix, 2)), cumsum(basis_matrix; dims = 1))
        held = raw[min.(1:total_times, size(raw, 1)), :]
        stationary ? held : centre(held)
    end
    bp = if bp_n > 0
        levels = vcat(zeros(1, bp_n), [Float64(j < i) for i in 1:bp_n, j in 0:(bp_n - 1)])
        centre(levels[bps, :])
    else
        zeros(total_times, 0)
    end
    return (; gp, bp)
end

# ── Secondary observation recursion ──────────────────────────────────────

"""
    calculate_secondary(scaled_primary, conv_primary, cumulative, historic,
                        primary_hist_additive, current, primary_current_additive;
                        eps=1e-6)

Combine a scaled primary series and its delay-convolution into an expected
secondary series, following EpiNow2 R's `calculate_secondary` logic. The
boolean flags come from [`secondary_opts`](@ref):

- `cumulative`     — carry the previous value forward (stock, e.g. prevalence)
- `historic`       — add (`primary_hist_additive`) or subtract the convolved history
- `current`        — add (`primary_current_additive`) or subtract the current primary

For `incidence` (a flow) this returns `conv_primary`; for `prevalence` (a
stock) it returns the running balance `prev − outflow + inflow`, i.e.
occupancy. Both are floored at `eps` by `Transform(max, eps)`, so the stock
never goes negative.
"""
function calculate_secondary(
        scaled_primary::AbstractVector,
        conv_primary::AbstractVector,
        cumulative::Bool,
        historic::Bool,
        primary_hist_additive::Bool,
        current::Bool,
        primary_current_additive::Bool;
        eps::Real = 1.0e-6
    )
    sign(additive) = additive ? 1 : -1
    hist_delta = (historic ? sign(primary_hist_additive) : 0) .* conv_primary
    current_delta = (current ? sign(primary_current_additive) : 0) .*
        scaled_primary
    # a stock carries its previous value (kernel 1), a flow does not (kernel 0).
    # Each term is followed by its own floor, as in R.
    stock = Recurrence(
        [Float64(cumulative)];
        modifiers = (
            Transform(+, TimeVarying(hist_delta)), Transform(max, eps),
            Transform(+, TimeVarying(current_delta)), Transform(max, eps),
        )
    )
    return stock(;
        history = [0.0], add = eps, stop = length(scaled_primary)
    )
end

# ── Secondary observations model ─────────────────────────────────────────

@model function secondary_model(
        primary::AbstractVector{Int},
        secondary::ObsData,
        delay::UncertainDelays,
        burn_in::Int,
        obs_family::ObsFamily,
        # Secondary model structure flags
        cumulative::Bool,
        historic::Bool,
        primary_hist_additive::Bool,
        current::Bool,
        primary_current_additive::Bool,
        # Day-of-week
        use_week_effect::Bool,
        week_length::Int,
        start_day::Int,
        # Frac prior
        frac_prior::Distribution
    )
    frac ~ frac_prior
    n_total = length(primary)

    delay_pmf = delay.fixed_pmf
    if !isempty(delay.uncertain)
        delay_params ~ delay.prior
        Turing.@addlogprob! _prior_weight_logp(delay, delay_params)
        delay_pmf = _delay_pmf(delay, delay_params)
    end
    scaled_primary = frac .* Float64.(primary)
    conv_primary = Convolution(delay_pmf)(scaled_primary)

    # Calculate secondary using the shared calculate_secondary recursion
    expected = calculate_secondary(
        scaled_primary, conv_primary,
        cumulative, historic, primary_hist_additive,
        current, primary_current_additive
    )

    # Day-of-week effects
    if use_week_effect
        week_effect ~ Dirichlet(fill(1.0, week_length))
        scaled_effect = week_effect .* week_length
        expected = apply_day_of_week(
            expected, scaled_effect, start_day, n_total
        )
    end

    if obs_family == negbin
        overdispersion ~ truncated(Normal(0.0, 0.25); lower = 0.0)
        φ = 1.0 / overdispersion^2
        Turing.@addlogprob! _negbin2_loglik(secondary, expected[(burn_in + 1):end], φ)
    else
        Turing.@addlogprob! _poisson_loglik(secondary, expected[(burn_in + 1):end])
    end

    return (expected = expected,)
end

# ── Truncation estimation model ──────────────────────────────────────────

# Share of each of the last `n` days' reports made by the end of the series:
# the transposed delay convolution of ones, which is `sum(pmf)` beyond the
# PMF's length.
_reported_share(pmf, n) = Convolution(pmf)'(ones(n))

"""
    truncation_model(final, counts, days, shifted, trunc, family,
                     dispersion_prior, noise_prior)

Turing model for `estimate_truncation()`, following R's
`estimate_truncation.stan`. The most complete (last) snapshot `final` is
reconstructed without truncation, truncation is re-applied to map it onto
each earlier snapshot, and the earlier snapshots are observed with negative
binomial or Poisson noise around that, plus an additive `sigma`.

The observations of the earlier snapshots are stacked in `counts`. `days`
gives the day of `final` that each maps to, and `shifted` the day of `final`
that is as far from the end of the series as the observation is from the end
of its snapshot, whose reported share applies to it.
`trunc` is the truncation delay, uncertain or fixed.
"""
@model function truncation_model(
        final::Vector{Float64},
        counts::ObsData,
        days::Vector{Int},
        shifted::Vector{Int},
        trunc::UncertainDelays,
        family::ObsFamily,
        dispersion_prior::Distribution,
        noise_prior::Distribution
    )
    trunc_pmf = if isempty(trunc.uncertain)
        trunc.fixed_pmf
    else
        trunc_params ~ trunc.prior
        Turing.@addlogprob! _prior_weight_logp(trunc, trunc_params)
        _delay_pmf(trunc, trunc_params)
    end

    if family == negbin
        reporting_overdispersion ~ truncated(dispersion_prior; lower = 0.0)
        φ = 1.0 / reporting_overdispersion^2
    end
    sigma ~ truncated(noise_prior; lower = 0.0)

    # Reconstruct the most complete (last) snapshot without truncation, then
    # re-apply truncation to map it back onto each earlier snapshot.
    share = _reported_share(trunc_pmf, length(final))
    expected = (final ./ share)[days] .* share[shifted] .+ sigma
    Turing.@addlogprob! family == negbin ?
        _negbin2_loglik(counts, expected, φ) : _poisson_loglik(counts, expected)

    return (
        trunc_params = isempty(trunc.uncertain) ? Float64[] : trunc_params,
        trunc_pmf = trunc_pmf,
    )
end

# ── Model assembly (options → Turing model) ──────────────────────────────

"""
    _shifted_cases(confirm, shift, window, horizon)

Reported cases moved earlier by `shift` days, smoothed over `window` days and
extended by a log-linear fit, following R's `create_shifted_cases()`. Returns values
for the `shift` seeding days, the observations and `horizon` forecast days.
"""
function _shifted_cases(confirm, shift::Int, window::Int, horizon::Int)
    x = vcat(
        zeros(window + shift), Float64.(confirm), fill(NaN, horizon)
    )
    n = length(x)
    moved = vcat(x[(shift + 1):end], fill(NaN, shift))
    known = .!isnan.(moved)
    ahead = window ÷ 2
    stops = (1:n) .+ ahead
    starts = stops .- window .+ 1
    # Mean of the known values in each window (NaN where there are none)
    smoothed = window_sums(replace(moved, NaN => 0.0), starts, stops) ./
        window_sums(Float64.(known), starts, stops)
    present = findall(!isnan, smoothed)
    final = present[max(1, length(present) - window):end]
    t = 1:length(final)
    y = log.(smoothed[final] .+ 1)
    slope = sum((t .- Statistics.mean(t)) .* (y .- Statistics.mean(y))) /
        sum((t .- Statistics.mean(t)) .^ 2)
    intercept = Statistics.mean(y) - slope * Statistics.mean(t)
    for (k, i) in enumerate(first(final):n)
        smoothed[i] = exp(intercept + slope * k) - 1
    end
    result = ceil.(smoothed)[(window + 1):end]
    any(isnan, result) && throw(
        ArgumentError(
            "Some values are missing after prior smoothing; increase " *
                "`prior_window` in `backcalc_opts()`"
        )
    )
    return result
end

"""
    assemble_model(data, gt, delays, truncation, rt, backcalc, gp, obs,
                   forecast)

Translate EpiNow2 options into a configured Turing model with all
structural choices baked in.
"""
function assemble_model(
        data::EpiData;
        generation_time::GTOpts,
        delays::DelayOpts,
        truncation::TruncOpts,
        rt::RtOpts,
        backcalc::BackcalcOpts,
        gp::Union{GPOpts, Nothing},
        obs::ObsOpts,
        forecast::ForecastOpts
    )
    n_times = length(data)
    n_forecast = forecast.horizon
    total_times = n_times + n_forecast

    # Fixed components are discretised now. With uncertain components the
    # PMFs below are placeholders at the prior means; the model recomputes
    # them from the sampled parameters, convolved with the fixed part.
    # The generation time PMF drops P(GT = 0) because gt_pmf[s] weights
    # infections[t - s] in the renewal equation.
    gt = UncertainDelays(
        generation_time.dist, generation_time.weight_prior ? n_times : 1.0;
        post = _drop_zero_delay
    )
    delay = UncertainDelays(delays.dist, delays.weight_prior ? n_times : 1.0)
    gt_pmf = _delay_pmf(gt, _prior_means(gt))
    delay_pmf = _delay_pmf(delay, _prior_means(delay))

    # Truncation: fixed, uncertain, or none. Uncertain parts are sampled in
    # the model and convolved with the fixed parts, as for the delays.
    length(_extract_uncertain(truncation.dist)) <= 1 || throw(
        ArgumentError("Only one uncertain truncation distribution is supported")
    )
    trunc = if !isempty(_extract_uncertain(truncation.dist))
        UncertainDelays(
            truncation.dist, truncation.weight_prior ? n_times : 1.0
        )
    end
    trunc_pmf = if !isnothing(trunc)
        nothing  # model will compute from sampled params
    elseif truncation.dist isa Dirac && truncation.dist.value == 0.0
        nothing  # no truncation
    else
        discretise(truncation.dist).pmf
    end

    # Seeding time as R's `get_seeding_time()`: the rounded sum of the delay
    # means, but at least 1 and, when Rt is estimated, at least the maximum
    # generation time (the length of `gt_pmf`, which starts at a delay of 1).
    seeding_time = max(
        round(Int, _delay_mean(delays.dist)),
        rt.use_rt ? length(gt_pmf) : 1
    )

    # GP configuration
    # `gp = nothing` switches the Gaussian process off; a random walk on
    # its own then needs `gp = nothing` as in R.
    use_gp = gp !== nothing
    gp = something(gp, gp_opts())
    stationary = rt.gp_on == gp_R0
    future_fixed = rt.use_rt && rt.future in (latest, estimate)
    # Offset of the last estimated Rt from the end of the data, as `from` in
    # R's `create_future_rt()`: 0 for `latest`, minus the hold-back for
    # `estimate`.
    fixed_offset = rt.future == estimate ?
        -something(rt.fixed_from, seeding_time) : 0
    # Number of GP noise terms (matches Stan's setup_noise)
    noise_terms = if !use_gp
        0
    elseif !rt.use_rt
        # Back-calculation: the GP covers the seeding period as well
        seeding_time + total_times
    else
        nt = stationary ? total_times : total_times - 1
        future_fixed ? nt - n_forecast + fixed_offset : nt
    end
    gp_boundary, gp_n_basis = use_gp ? gp_basis_settings(gp, noise_terms) :
        (1.5, 0)

    # Precompute HSGP basis on noise_terms dimensions
    # Periodic kernel uses cos/sin basis (2*n_basis columns)
    basis_matrix = if !use_gp
        nothing
    elseif gp.kernel == periodic
        hsgp_periodic_basis(gp_n_basis, gp.w0, noise_terms)
    else
        hsgp_basis(gp_n_basis, gp_boundary, noise_terms)
    end

    # Day of week
    start_day = Dates.dayofweek(data.date[1])

    # Observation scale
    use_obs_scale = obs.scale isa Distribution
    obs_scale_prior = use_obs_scale ? obs.scale : nothing

    shifted_cases = if rt.use_rt
        nothing
    else
        _shifted_cases(
            data.confirm, seeding_time, backcalc.prior_window, n_forecast
        ) ./ (use_obs_scale ? Statistics.mean(obs.scale) : 1.0)
    end

    # Breakpoints: bps[t] indexes the breakpoint levels
    # [0; cumsum(bp_effects)] for t = 1:total_times. A random walk is a
    # breakpoint every `rw` days, as in R's `create_rt_data()`.
    bps = if rt.use_rt && rt.rw > 0
        [div(t, rt.rw) for t in 1:total_times]
    else
        bp_cumsum = cumsum(data.breakpoints)
        vcat(bp_cumsum, fill(bp_cumsum[end], n_forecast))
    end
    # Breakpoints after the day from which `future` holds Rt are ignored, as
    # in R, whether they come from a random walk or from the data.
    max_bps = total_times - n_forecast + fixed_offset
    if rt.future != project && max_bps < total_times
        bps[(max_bps + 1):end] .= bps[max_bps]
    end
    # Back-calculation has no breakpoints.
    bp_n = rt.use_rt ? maximum(bps) : 0
    bps = bps .+ 1

    # Empirical prior on initial infections: log(mean(first 7 cases))
    # Matches Stan's initial_infections_guess
    n_early = min(7, n_times)
    initial_infections_guess = max(
        0.0,
        log(Statistics.mean(data.confirm[1:n_early]) + 1.0e-6)
    )

    # Fixed parts of the observation model, computed once.
    week = obs.week_effect ? WeekEffect(
            mod1.(start_day .+ (0:(total_times - 1)), 7), obs.week_length
        ) : nothing
    # Accumulation is extended with reported days over the forecast.
    accum_full = vcat(
        data.accumulate[1:min(end, total_times)],
        fill(false, max(total_times - length(data.accumulate), 0))
    )
    days = 1:total_times
    half_window = div(backcalc.rt_window - 1, 2)
    window_starts = max.(1, days .- half_window)
    window_ends = min.(total_times, days .+ half_window)
    latent = if rt.use_rt
        design = _rt_design(basis_matrix, stationary, total_times, n_times, bp_n, bps)
        RenewalLatent(
            LatentState(design.gp, design.bp), seeding_time,
            rt.pop_period == pop_all ? 0 : clamp(n_times + fixed_offset, 0, total_times),
            rt.pop_floor
        )
    else
        noise_times = seeding_time + total_times
        BackcalcLatent(
            LatentState(
                something(basis_matrix, zeros(noise_times, 0)), zeros(noise_times, 0)
            ),
            seeding_time, shifted_cases, backcalc.prior, window_starts, window_ends,
            window_ends .- window_starts .+ 1
        )
    end

    model = infections_model(
        ObsData(data.confirm),
        rt.pop isa Distribution ? 0.0 : Float64(rt.pop),
        rt.pop isa Distribution ? rt.pop : nothing,
        (;
            gt_pmf, delay_pmf, n_times, initial_infections_guess, latent,
            use_gp, gp_n_basis, gp_boundary, gp_kernel = gp.kernel,
            gp_matern_order = gp.matern_order, n_noise_terms = noise_terms,
            week, family = _obs_family(obs.family),
            accumulate = any(accum_full) ? Accumulation(accum_full) : nothing,
            rt_prior = _positive_prior(rt.prior), gp_alpha_prior = gp.alpha,
            gp_ls_prior = gp.ls, obs_dispersion_prior = obs.dispersion,
            obs_scale_prior, gt, delay, trunc,
            # A fixed truncation's share of reports made by the end of the
            # data; an uncertain one is sampled.
            trunc_share = isnothing(trunc_pmf) ? nothing :
                _reported_share(trunc_pmf, n_times),
            obs_weight = obs.likelihood ? obs.weight : 0.0, bp_n,
            # Kept for inspection: the breakpoint of each day and the day
            # depletion starts.
            bps, pop_start = n_times + fixed_offset,
        )
    )

    metadata = ModelMetadata(
        data.date, seeding_time, n_forecast,
        gt_pmf, delay_pmf, rt, obs,
        use_gp ? gp_ls_range(gp, noise_terms, gp_boundary, gp_n_basis) :
            nothing,
        gp_half_range(noise_terms)
    )

    return (model = model, metadata = metadata)
end

"""
    check_gp_lengthscale(rho, metadata)

Warn when the posterior median GP lengthscale `rho` falls outside the range
the Hilbert space approximation represents accurately, as R's
`check_gp_lengthscale()` does.
"""
function check_gp_lengthscale(rho::AbstractVector, metadata)
    range = metadata.gp_ls_range
    isnothing(range) && return nothing
    ls_median = median(rho)
    if ls_median + 0.01 * metadata.gp_half_range < range[1]
        @warn "The posterior median GP lengthscale " *
            "($(round(ls_median; sigdigits = 3)) days) is shorter than the " *
            "$(round(range[1]; sigdigits = 3)) days the approximate GP can " *
            "represent accurately. Increase `basis_prop` in `gp_opts()`, or " *
            "use a lengthscale prior with more weight on shorter lengthscales."
    end
    if ls_median > range[2]
        @warn "The posterior median GP lengthscale " *
            "($(round(ls_median; sigdigits = 3)) days) is longer than the " *
            "$(round(range[2]; sigdigits = 3)) days the approximate GP " *
            "boundary supports. Increase `boundary_scale` in `gp_opts()`, " *
            "or use a lengthscale prior with more weight on longer " *
            "lengthscales."
    end
    return range
end

"""
    ModelMetadata

Bookkeeping for mapping posterior samples back to dated epidemiological
quantities.
"""
struct ModelMetadata
    dates::Vector{Date}
    seeding_time::Int
    horizon::Int
    gt_pmf::Vector{Float64}
    delay_pmf::Vector{Float64}
    rt_opts::RtOpts
    obs_opts::ObsOpts
    # Lengthscale range the GP approximation represents accurately, and the
    # half-range of its time points; `nothing` without a GP.
    gp_ls_range::Union{Nothing, Tuple{Float64, Float64}}
    gp_half_range::Float64
end

# ── Helpers ──────────────────────────────────────────────────────────────

# R truncates the Rt prior to positive values (`T[0, ]`); a lognormal or
# gamma prior is already positive.
_positive_prior(d::Distribution) = minimum(d) < 0 ? truncated(d; lower = 0.0) : d

"""
    _drop_zero_delay(pmf)

Drop the P(delay=0) element from a PMF and renormalise.
"""
function _drop_zero_delay(pmf::AbstractVector)
    stripped = pmf[2:end]
    return stripped ./ sum(stripped)
end

"""
    R_to_growth(R, gt_pmf)

Convert a reproduction number to an exponential growth rate by solving
`M(-r) = 1 / R`, where `M` is the moment generating function of the
generation time. The inverse of [`growth_to_R`](@ref).

# Arguments
- `R`: the reproduction number.
- `gt_pmf`: generation time probability mass function, with `gt_pmf[i]` the
  probability of a generation time of `i` days.

# Examples

```julia
using EpiNow2
R_to_growth(1.5, [0.2, 0.5, 0.3])
```
"""
R_to_growth(R, gt_pmf) = growth(Recurrence(gt_pmf), R).rate

# The priors of several uncertain distributions as one product, parameters
# in order. The priors stay in tuples so that their types are known to the
# compiler, which reverse-mode AD relies on, and Bijectors builds the
# transform with a specialised method.
_joint_prior(uncertain::Tuple) = Distributions.ProductDistribution(
    _all_priors(uncertain)
)
_all_priors(::Tuple{}) = ()
function _all_priors(uncertain::Tuple)
    return (first(uncertain).param_priors..., _all_priors(Base.tail(uncertain))...)
end

# PMF (from delay 0) of the fixed components of a delay specification.
_fixed_pmf(d::UncertainDistribution) = [1.0]
function _fixed_pmf(d::CompositeDelay)
    fixed = [c for c in d.components if !(c isa UncertainDistribution)]
    isempty(fixed) && return [1.0]
    return discretise(CompositeDelay(fixed)).pmf
end
_fixed_pmf(d) = discretise(d).pmf

# The weight of the prior enters as extra log density.
function _prior_weight_logp(d::UncertainDelays, θ)
    return d.weight == 1 ? zero(eltype(θ)) : (d.weight - 1) * logpdf(d.prior, θ)
end

_near_means(d::UncertainDelays) = reduce(
    vcat, (collect(_near_prior_mean.(ud.param_priors)) for ud in d.uncertain);
    init = Float64[]
)
_prior_means(d::UncertainDelays) = reduce(
    vcat, ([mean(p) for p in ud.param_priors] for ud in d.uncertain);
    init = Float64[]
)

# PMF (from delay 0) of the uncertain components at the parameters `θ` of
# all of them in one vector, as they are sampled, convolved with the PMF of
# the fixed components and passed through `post`.
function _delay_pmf(d::UncertainDelays, θ::AbstractVector)
    pmf_at(x) = d.post(
        _composite_pmf(d.uncertain, _split_params(x, d.uncertain), d.fixed_pmf)
    )
    θ isa AbstractVector{<:ForwardDiff.Dual} || return pmf_at(θ)
    return _pmf_chain_rule(pmf_at, θ, d.uncertain, d.fixed_pmf, d.post)
end

_split_params(x, ::Tuple{}, o = 0) = ()
function _split_params(x, uncertain::Tuple{Any, Vararg}, o = 0)
    n = length(first(uncertain).param_priors)
    return (x[(o + 1):(o + n)], _split_params(x, Base.tail(uncertain), o + n)...)
end

# Recursion over the tuples keeps every type known to the compiler.
_composite_pmf(::Tuple{}, ::Tuple{}, pmf) = pmf
function _composite_pmf(uncertain::Tuple, θs::Tuple, pmf)
    ud = first(uncertain)
    θ = first(θs)
    # A tuple of known length keeps the constructor's return type known.
    args = ntuple(i -> θ[i], Val(length(ud.param_priors)))
    delay = discretise_ad(ud.constructor(args...), Int(ud.max))
    return _composite_pmf(
        Base.tail(uncertain), Base.tail(θs), convolve_pmfs(pmf, delay)
    )
end

# Evaluates `f` with one dual per delay parameter, so that discretisation
# and convolution have a few partials rather than one per model parameter,
# then applies the chain rule to the partials of the model parameters. Each
# task keeps the PMF and its Jacobian for the last parameter values of each
# delay, so the chunks of one gradient build them once. A delay is looked up
# by its fixed PMF, which each delay of a model has to itself.
function _pmf_chain_rule(
        f, θ::AbstractVector{<:ForwardDiff.Dual}, uncertain, fixed_pmf, post
    )
    x = ForwardDiff.value.(θ)
    cache = get!(() -> IdDict{Any, Any}(), task_local_storage(), :_epinow2_pmf_cache)
    entry = get(cache, fixed_pmf, nothing)
    if entry === nothing || entry.x != x || entry.post !== post ||
            length(entry.uncertain) != length(uncertain) ||
            !all(entry.uncertain .=== uncertain)
        entry = _pmf_cache_entry(f, x, uncertain, post)
        cache[fixed_pmf] = entry
    end
    # The cache holds untyped entries, so the result type is asserted.
    return _with_model_partials(entry.values, entry.jacobian, θ)::Vector{eltype(θ)}
end

function _pmf_cache_entry(f, x, uncertain, post)
    N = length(x)
    pmf = _pmf_with_partials(f, x, Val(N))
    return (;
        x, uncertain, post, values = ForwardDiff.value.(pmf),
        jacobian = [ForwardDiff.partials(pmf[k], j) for k in eachindex(pmf), j in 1:N],
    )
end

# The cache holds untyped entries, so the chain rule runs behind this call.
function _with_model_partials(
        values, jacobian, θ::AbstractVector{<:ForwardDiff.Dual{T}}
    ) where {T}
    partials = ForwardDiff.partials.(θ)
    return [
        ForwardDiff.Dual{T}(
            values[k],
            sum(jacobian[k, j] * partials[j] for j in eachindex(partials))
        ) for k in eachindex(values)
    ]
end

function _pmf_with_partials(f, x, ::Val{N}) where {N}
    tag = typeof(ForwardDiff.Tag(f, eltype(x)))
    duals = [
        ForwardDiff.Dual{tag}(
            x[j], ForwardDiff.Partials(ntuple(i -> i == j ? 1.0 : 0.0, Val(N)))
        ) for j in 1:N
    ]
    return f(duals)
end

# Mean of a delay ignoring parameter uncertainty, as R's
# `mean(delays, ignore_uncertainty = TRUE)`: uncertain parts at the mean of
# each parameter prior, composites as the sum of their parts. R applies
# parameter bounds separately from the prior, so a truncated prior counts
# with the mean of the distribution it truncates.
_delay_mean(d::Distribution) = mean(d)
_delay_mean(d::NonParametricDist) = sum((0:(length(d.pmf) - 1)) .* d.pmf)
_delay_mean(d::UncertainDistribution) = mean(
    d.constructor(
        [p isa Truncated ? mean(p.untruncated) : mean(p) for p in d.param_priors]...
    )
)
_delay_mean(d::CompositeDelay) = sum(_delay_mean, d.components)

function _require_fixed(d, what::AbstractString)
    isempty(_extract_uncertain(d)) || throw(
        ArgumentError(
            "$what has uncertain parameters, which cannot be used here; " *
                "pass a delay with fixed parameters"
        )
    )
    return d
end

"""Extract UncertainDistribution components from any delay specification."""
function _extract_uncertain(d::UncertainDistribution)
    return UncertainDistribution[d]
end
function _extract_uncertain(d::CompositeDelay)
    return UncertainDistribution[c for c in d.components if c isa UncertainDistribution]
end
function _extract_uncertain(d)
    return UncertainDistribution[]
end
