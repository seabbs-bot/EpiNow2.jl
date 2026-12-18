# ── Distribution system ───────────────────────────────────────────────────
#
# Uses Distributions.jl directly for fixed delay distributions.
# Only adds thin wrappers for PMF vectors and uncertain parameters.

"""
    NonParametricDist(pmf)

Non-parametric distribution specified as a probability mass function.
`pmf[1]` is the probability of delay 0, `pmf[2]` of delay 1, etc.

Supports `+` for convolution:
```julia
discretise(LogNormal(1.6, 0.5); max=14) + discretise(LogNormal(0.5, 0.3); max=7)
```
"""
struct NonParametricDist
    pmf::Vector{Float64}

    function NonParametricDist(pmf::AbstractVector{<:Real})
        p = Vector{Float64}(pmf)
        sum(p) ≈ 1.0 || throw(ArgumentError("PMF must sum to 1, got $(sum(p))"))
        all(p .>= 0) || throw(ArgumentError("PMF values must be non-negative"))
        return new(p)
    end
end

"""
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
"""
struct UncertainDistribution{F <: Function, P <: Tuple}
    constructor::F
    param_priors::P
    max::Float64
end

# The priors are kept in a tuple so that their types are known to the
# compiler, which reverse-mode AD relies on.
function UncertainDistribution(constructor, param_priors::AbstractVector, max)
    return UncertainDistribution(constructor, Tuple(param_priors), Float64(max))
end

"""
    DelayDistribution

Union type for all delay distribution specifications:
- `Distribution` — a fixed Distributions.jl distribution
- `NonParametricDist` — a discretised PMF
- `UncertainDistribution` — distribution with priors on parameters
"""
const DelayDistribution = Union{Distribution, NonParametricDist, UncertainDistribution}

"""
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
"""
struct CompositeDelay
    components::Vector{DelayDistribution}
end

# ── Show methods (matching R's tree format) ──────────────────────────────

_dist_family(::LogNormal) = "lognormal"
_dist_family(::Gamma) = "gamma"
_dist_family(::Normal) = "normal"
_dist_family(::Dirac) = "fixed"
_dist_family(d::Truncated) = _dist_family(d.untruncated)
_dist_family(d::Distribution) = lowercase(string(typeof(d).name.name))

_param_names(::LogNormal) = ["meanlog", "sdlog"]
_param_names(::Gamma) = ["shape", "rate"]
_param_names(::Normal) = ["mean", "sd"]
_param_names(d::Distribution) = ["param_$i" for i in 1:length(params(d))]

_param_values(d::LogNormal) = [d.μ, d.σ]
_param_values(d::Gamma) = [shape(d), 1 / scale(d)]
_param_values(d::Normal) = [d.μ, d.σ]
_param_values(d::Distribution) = collect(params(d))

"""Print a delay distribution in R's indented tree format."""
function _show_tree(io::IO, d::Distribution; indent = 0)
    prefix = "  "^indent
    return if d isa Dirac
        println(io, "$(prefix)- fixed (value: $(d.value))")
    elseif d isa Truncated
        _show_tree(io, d.untruncated; indent = indent)
    else
        println(io, "$(prefix)- $(_dist_family(d)) distribution:")
        for (name, val) in zip(_param_names(d), _param_values(d))
            println(io, "$(prefix)  $(name):")
            println(io, "$(prefix)    $(round(val, digits = 4))")
        end
    end
end

function _show_tree(io::IO, d::UncertainDistribution; indent = 0)
    prefix = "  "^indent
    mean_params = [mean(p) for p in d.param_priors]
    example = d.constructor(mean_params...)

    println(io, "$(prefix)- $(_dist_family(example)) distribution (max: $(Int(d.max) - 1)):")
    for (name, prior) in zip(_param_names(example), d.param_priors)
        println(io, "$(prefix)  $(name):")
        prior_inner = prior isa Truncated ? prior.untruncated : prior
        _show_tree(io, prior_inner; indent = indent + 2)
    end
    return
end

function _show_tree(io::IO, d::NonParametricDist; indent = 0)
    prefix = "  "^indent
    n = length(d.pmf)
    m = sum(i * d.pmf[i + 1] for i in 0:(n - 1) if i + 1 <= n)
    return println(io, "$(prefix)- non-parametric distribution (max: $(n - 1), mean: $(round(m, digits = 2)))")
end

# ── Base.show for each type ──

function Base.show(io::IO, d::NonParametricDist)
    n = length(d.pmf)
    m = sum(i * d.pmf[i + 1] for i in 0:(n - 1) if i + 1 <= n)
    return print(io, "NonParametricDist(max=$(n - 1), mean=$(round(m, digits = 2)))")
end

function Base.show(io::IO, ::MIME"text/plain", d::NonParametricDist)
    return _show_tree(io, d)
end

function Base.show(io::IO, d::UncertainDistribution)
    mean_params = [mean(p) for p in d.param_priors]
    example = d.constructor(mean_params...)
    return print(io, "Uncertain $(_dist_family(example))(max=$(Int(d.max) - 1))")
end

function Base.show(io::IO, ::MIME"text/plain", d::UncertainDistribution)
    return _show_tree(io, d)
end

function Base.show(io::IO, d::CompositeDelay)
    parts = [sprint(show, c) for c in d.components]
    return print(io, join(parts, " + "))
end

function _show_tree(io::IO, d::CompositeDelay; indent = 0)
    println(io, "  "^indent, "Composite distribution:")
    for c in d.components
        _show_tree(io, c; indent = indent)
    end
    return
end

function Base.show(io::IO, ::MIME"text/plain", d::CompositeDelay)
    return _show_tree(io, d)
end

# ── Operators ────────────────────────────────────────────────────────────

# NonParametricDist + NonParametricDist: convolve PMFs directly
function Base.:+(a::NonParametricDist, b::NonParametricDist)
    return NonParametricDist(convolve_pmfs(a.pmf, b.pmf))
end

# General DelayDistribution composition
Base.:+(a::DelayDistribution, b::DelayDistribution) =
    CompositeDelay(DelayDistribution[a, b])
Base.:+(a::CompositeDelay, b::DelayDistribution) =
    CompositeDelay(DelayDistribution[a.components; b])
Base.:+(a::DelayDistribution, b::CompositeDelay) =
    CompositeDelay(DelayDistribution[a; b.components])

# ── Discretisation ───────────────────────────────────────────────────────

"""
    discretise(d::Distribution; max = nothing, cdf_max = 0.999) -> NonParametricDist

Discretise a continuous distribution into a probability mass function using
double interval censoring (matching R's `discretise()`). The result is a
[`NonParametricDist`](@ref), which supports `+` for convolution.

The PMF is 0-indexed: `pmf[1]` = P(delay = 0), `pmf[2]` = P(delay = 1), etc.

# Arguments
- `d`: the delay distribution to discretise.

# Keyword Arguments
- `max`: number of delays covered (delays 0 to `max - 1`). If `nothing`
  (default), it is the `cdf_max` quantile of `d`, rounded up.
- `cdf_max`: CDF level kept when `max` is not given (default 0.999), as
  `cdf_max` in R's `discretise()`.
- `cdf_cutoff`: deprecated. A value `x` is equivalent to `cdf_max = 1 - x`.

# Examples

```julia
using EpiNow2, Distributions
discretise(LogNormal(1.6, 0.5); max = 14)
```

```julia
discretise(LogNormal(1.0, 0.5); max = 14) + discretise(LogNormal(0.5, 0.3); max = 7)
```
"""
function discretise(
        d::Distribution;
        max::Union{Int, Nothing} = nothing,
        cdf_max::Float64 = 0.999,
        cdf_cutoff::Union{Float64, Nothing} = nothing
    )
    if !isnothing(cdf_cutoff)
        Base.depwarn(
            "`cdf_cutoff` is deprecated; use `cdf_max = 1 - cdf_cutoff`.",
            :discretise; force = true
        )
        cdf_max = 1.0 - cdf_cutoff
    end
    max_val = if !isnothing(max)
        max
    else
        # `max_val` counts delays, including the one at the quantile
        Int(ceil(quantile(d, cdf_max))) + 1
    end

    pmf = discretise_ad(d, max_val)

    # Remove trailing near-zeros
    last_nonzero = findlast(x -> x > 1.0e-10, pmf)
    if !isnothing(last_nonzero)
        pmf = pmf[1:last_nonzero]
    end

    return NonParametricDist(pmf)
end

"""
    discretise(d::NonParametricDist) -> NonParametricDist

Return a copy (already discretised).
"""
discretise(d::NonParametricDist; kwargs...) = NonParametricDist(copy(d.pmf))

"""
    discretise(d::UncertainDistribution; kwargs...)

Throw an `ArgumentError`, as R EpiNow2 does: a PMF needs fixed parameters.
Pass the distribution to [`gt_opts`](@ref) or [`delay_opts`](@ref) as it is,
and the model samples its parameters.
"""
function discretise(d::UncertainDistribution; kwargs...)
    throw(
        ArgumentError(
            "cannot discretise a distribution with uncertain parameters; " *
                "pass it to `gt_opts()` or `delay_opts()` without discretising"
        )
    )
end

# PMF at the prior means of any uncertain parameters, for code that needs a
# single PMF rather than sampling the parameters.
_discretise_at_prior_means(d) = discretise(d)
function _discretise_at_prior_means(d::UncertainDistribution)
    dist = d.constructor((mean(p) for p in d.param_priors)...)
    return discretise(dist; max = Int(d.max))
end
function _discretise_at_prior_means(d::CompositeDelay)
    pmfs = [_discretise_at_prior_means(c).pmf for c in d.components]
    return NonParametricDist(reduce(convolve_pmfs, pmfs))
end

"""
    discretise(d::Dirac) -> NonParametricDist

Discretise a point mass distribution.
"""
function discretise(d::Dirac; kwargs...)
    v = Int(d.value)
    pmf = v == 0 ? [1.0] : [zeros(v); 1.0]
    return NonParametricDist(pmf)
end

"""
    discretise(d::CompositeDelay; kwargs...) -> NonParametricDist

Discretise a composite delay by convolving component PMFs.
"""
function discretise(d::CompositeDelay; kwargs...)
    pmfs = [discretise(c; kwargs...).pmf for c in d.components]
    return NonParametricDist(reduce(convolve_pmfs, pmfs))
end

# ── PMF convolution ──────────────────────────────────────────────────────

"""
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
"""
convolve_pmfs(a::NonParametricDist, b::NonParametricDist) = a + b
function convolve_pmfs(a::AbstractVector{<:Real}, b::AbstractVector{<:Real})
    return delay_masses((a, b), length(a) + length(b) - 1)
end

# ── AD-safe discretisation ───────────────────────────────────────────────

"""
    discretise_ad(d::Distribution, max_val::Int)

Discretise a continuous distribution into a PMF over delays `0:(max_val - 1)`
using double interval censoring, normalised to sum to one. AD-compatible
for use inside Turing `@model` functions.

The masses come from ComposableRecurrences.jl, which uses the analytical
primary-censored solvers of CensoredDistributions.jl where they exist.
"""
function discretise_ad(d::Distribution, max_val::Int)
    masses = ComposableRecurrences.delay_masses(d, max_val)
    return masses ./ sum(masses)
end

# ── Internal helpers ─────────────────────────────────────────────────────

function _moments_to_lognormal(mean, sd)
    σ² = log(1 + (sd / mean)^2)
    μ = log(mean) - σ² / 2
    return (μ, sqrt(σ²))
end
