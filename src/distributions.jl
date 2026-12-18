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
    BoundedDelay(dist, max, cdf_max)

A distribution with fixed parameters and a bound on its support, made by
[`bound_dist`](@ref). R keeps the bound as an attribute of the distribution
specification, so the family and parameters stay available. This does the
same, and [`discretise`](@ref) applies the bound.

# Fields
- `dist`: the `Distribution`.
- `max`: the largest delay kept, `Inf` for no maximum.
- `cdf_max`: the CDF level the tail is trimmed to, 1 for no trimming.
"""
struct BoundedDelay{D <: Distribution}
    dist::D
    max::Float64
    cdf_max::Float64

    function BoundedDelay(dist::D, max::Real, cdf_max::Real) where {D <: Distribution}
        return new{D}(dist, Float64(max), Float64(cdf_max))
    end
end

"""
    DelayDistribution

Union type for all delay distribution specifications:
- `Distribution` — a fixed Distributions.jl distribution
- `NonParametricDist` — a discretised PMF
- `UncertainDistribution` — distribution with priors on parameters
- `BoundedDelay` — a fixed distribution with a bound, from
  [`bound_dist`](@ref)
"""
const DelayDistribution = Union{
    Distribution, NonParametricDist, UncertainDistribution, BoundedDelay,
}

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

function Base.show(io::IO, d::BoundedDelay)
    bounds = String[]
    isfinite(d.max) && push!(bounds, "max=$(Int(d.max))")
    d.cdf_max < 1 && push!(bounds, "cdf_max=$(d.cdf_max)")
    return print(io, "Bounded ", d.dist, " (", join(bounds, ", "), ")")
end

_show_tree(io::IO, d::BoundedDelay; indent = 0) = _show_tree(io, d.dist; indent)

function Base.show(io::IO, ::MIME"text/plain", d::BoundedDelay)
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
    discretise(d::BoundedDelay) -> NonParametricDist

Discretise a distribution with the bound set by [`bound_dist`](@ref).
"""
function discretise(d::BoundedDelay; kwargs...)
    n_max = isfinite(d.max) ? Int(d.max) + 1 : typemax(Int)
    n_cdf = d.cdf_max < 1 ? Int(ceil(quantile(d.dist, d.cdf_max))) + 1 : typemax(Int)
    n = min(n_max, n_cdf)
    return n == typemax(Int) ? discretise(d.dist) : discretise(d.dist; max = n)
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

# ── Distribution helpers (distspec interface) ────────────────────────────
#
# R EpiNow2 re-exports these from distspec, where every delay is a
# `<dist_spec>`. Here a delay is a `Distribution`, a `NonParametricDist`, an
# `UncertainDistribution` or a `CompositeDelay`. A bound set with
# `bound_dist()` is applied by discretising, so the result is a
# `NonParametricDist`. The `max` arguments follow R: the largest delay, so
# `max = 13` keeps delays 0 to 13, as `discretise(d; max = 14)` does.

# distspec family names, which differ from the Julia type names for the
# exponential distribution.
_distspec_family(::Exponential) = "exp"
_distspec_family(d::Truncated) = _distspec_family(d.untruncated)
_distspec_family(d::Distribution) = _dist_family(d)
_distspec_family(::NonParametricDist) = "nonparametric"
_distspec_family(d::BoundedDelay) = _distspec_family(d.dist)
function _distspec_family(d::UncertainDistribution)
    return _distspec_family(d.constructor((mean(p) for p in d.param_priors)...))
end

_distspec_param_names(::Exponential) = ["rate"]
_distspec_param_names(::Weibull) = ["shape", "scale"]
_distspec_param_names(d::Truncated) = _distspec_param_names(d.untruncated)
_distspec_param_names(d::Distribution) = _param_names(d)
_distspec_param_values(d::Exponential) = [1 / scale(d)]
_distspec_param_values(d::Weibull) = [shape(d), scale(d)]
_distspec_param_values(d::Truncated) = _distspec_param_values(d.untruncated)
_distspec_param_values(d::Distribution) = _param_values(d)

# Pick one component of a composite delay, as R's `id` argument does.
_component(d, id) = isnothing(id) || id == 1 ? d :
    throw(ArgumentError("`id` must be 1 for a single distribution, got $id"))
function _component(d::CompositeDelay, id)
    isnothing(id) && throw(
        ArgumentError("`id` must be given when `d` is a composite delay")
    )
    1 <= id <= length(d.components) || throw(
        ArgumentError(
            "`id` must be between 1 and $(length(d.components)), got $id"
        )
    )
    return d.components[id]
end

"""
    get_distribution(d, id = nothing) -> String

Name of the distribution family of `d`, as in distspec: `"lognormal"`,
`"gamma"`, `"normal"`, `"exp"`, `"weibull"`, `"fixed"` (a [`Dirac`]) or
`"nonparametric"`. R users branch on this name, so it is kept the same.
For an [`UncertainDistribution`](@ref) it is the family of the distribution
at the prior means. For a [`CompositeDelay`](@ref), `id` picks the component.

# Examples

```julia
using EpiNow2, Distributions
get_distribution(LogNormal(1.6, 0.5))
get_distribution(example_incubation_period() + example_reporting_delay(), 2)
```
"""
get_distribution(d::DelayDistribution, id = nothing) = _distspec_family(_component(d, id))
function get_distribution(d::Dirac, id = nothing)
    _component(d, id)
    return "fixed"
end
get_distribution(d::CompositeDelay, id = nothing) =
    get_distribution(_component(d, id))

"""
    get_pmf(d, id = nothing) -> Vector{Float64}

Probability mass function of a [`NonParametricDist`](@ref), indexed from
delay 0. As in distspec it only works on a non-parametric distribution, so
[`discretise`](@ref) a parametric one first. For a
[`CompositeDelay`](@ref), `id` picks the component.

# Examples

```julia
using EpiNow2, Distributions
get_pmf(discretise(Gamma(3, 0.5); max = 10))
```
"""
function get_pmf(d::DelayDistribution, id = nothing)
    c = _component(d, id)
    c isa NonParametricDist && return copy(c.pmf)
    c isa UncertainDistribution && throw(
        ArgumentError(
            "an uncertain distribution has no fixed PMF; " *
                "resolve it first with `fix_parameters()`"
        )
    )
    throw(ArgumentError("to get a PMF the distribution must be \"nonparametric\""))
end
get_pmf(d::CompositeDelay, id = nothing) = get_pmf(_component(d, id))

"""
    get_parameters(d, id = nothing) -> NamedTuple

Parameters of a parametric or fixed distribution, named as in distspec
(`meanlog` and `sdlog` for a lognormal, `shape` and `rate` for a gamma). For
an [`UncertainDistribution`](@ref) the values are the priors. A
non-parametric distribution has no parameters, so this throws and points to
[`get_pmf`](@ref).

# Examples

```julia
using EpiNow2, Distributions
get_parameters(LogNormal(1.6, 0.5))
```
"""
function get_parameters(d::DelayDistribution, id = nothing)
    c = _component(d, id)
    c isa NonParametricDist && throw(
        ArgumentError(
            "parameters are available for parametric and fixed " *
                "distributions; use `get_pmf()` for a non-parametric one"
        )
    )
    if c isa UncertainDistribution
        example = c.constructor((mean(p) for p in c.param_priors)...)
        names = Symbol.(_distspec_param_names(example))
        return NamedTuple{Tuple(names)}(c.param_priors)
    end
    c isa BoundedDelay && return get_parameters(c.dist)
    c isa Dirac && return (value = c.value,)
    names = Symbol.(_distspec_param_names(c))
    return NamedTuple{Tuple(names)}(Tuple(_distspec_param_values(c)))
end
get_parameters(d::CompositeDelay, id = nothing) =
    get_parameters(_component(d, id))

"""
    is_constrained(d) -> Bool

Does `d` have a finite maximum, so that it can be discretised? Fixed values,
[`NonParametricDist`](@ref)s, truncated distributions with a finite upper
limit and [`UncertainDistribution`](@ref)s with a finite `max` are
constrained. A plain parametric distribution is not, as in distspec, until
it is bounded with [`bound_dist`](@ref). A [`CompositeDelay`](@ref) is
constrained when all its components are. [`gt_opts`](@ref),
[`delay_opts`](@ref) and [`trunc_opts`](@ref) use this to decide where
`default_cdf_max` applies.

# Examples

```julia
using EpiNow2, Distributions
is_constrained(Gamma(3, 0.5))
is_constrained(bound_dist(Gamma(3, 0.5); max = 10))
```
"""
is_constrained(::Union{Dirac, NonParametricDist, BoundedDelay}) = true
is_constrained(d::Distribution) = isfinite(maximum(d))
is_constrained(d::UncertainDistribution) = isfinite(d.max)
is_constrained(d::CompositeDelay) = all(is_constrained, d.components)

# Drop the mass beyond the bound of a PMF and renormalise.
function _bound_pmf(pmf::Vector{Float64}, max, cdf_max)
    n = length(pmf)
    if isfinite(max)
        n = min(n, Int(max) + 1)
    end
    if cdf_max < 1
        n = min(n, something(findfirst(>=(cdf_max), cumsum(pmf)), n))
    end
    kept = pmf[1:n]
    return NonParametricDist(kept ./ sum(kept))
end

"""
    bound_dist(d; max = Inf, cdf_max = 1.0)

Constrain a distribution, so it has a finite support. `max` is the largest
delay kept and `cdf_max` the CDF level it is trimmed to (for example `0.999`
keeps the distribution up to its 99.9th percentile). Mass beyond either
bound is dropped and the rest renormalised.

A distribution with fixed parameters becomes a [`BoundedDelay`](@ref), which
keeps its family and parameters as R does and applies the bound when
discretised. A [`NonParametricDist`](@ref) is cut and renormalised. An
[`UncertainDistribution`](@ref) stays uncertain and only takes `max`,
because its PMF is only known once the parameters are sampled. A
[`CompositeDelay`](@ref) of fixed components is convolved first, so the
bound applies to the sum, as it does in R, and the result is a
[`NonParametricDist`](@ref).

# Arguments
- `d`: the distribution.

# Keyword Arguments
- `max`: the largest delay to keep (default `Inf`, no maximum).
- `cdf_max`: CDF level in `(0, 1]` to keep up to (default 1). A value
  below 0.5 is rejected, as it is likely a tail probability to drop.

# Examples

```julia
using EpiNow2, Distributions
bound_dist(Gamma(5, 1); max = 20)
bound_dist(Gamma(5, 1); cdf_max = 0.999)
```
"""
function bound_dist(d; max::Real = Inf, cdf_max::Real = 1.0)
    0 < cdf_max <= 1 || throw(
        ArgumentError("`cdf_max` must be a single number in (0, 1]")
    )
    cdf_max >= 0.5 || throw(
        ArgumentError(
            "`cdf_max` = $cdf_max would keep less than half of the " *
                "distribution; it is the CDF level to keep, did you mean " *
                "`cdf_max = $(1 - cdf_max)`?"
        )
    )
    return _bound_dist(d, max, cdf_max)
end

function _bound_dist(d::Distribution, max, cdf_max)
    d isa Dirac && return d
    isfinite(max) || cdf_max < 1 || return d
    return BoundedDelay(d, max, cdf_max)
end
_bound_dist(d::BoundedDelay, max, cdf_max) = _bound_dist(d.dist, max, cdf_max)
_bound_dist(d::NonParametricDist, max, cdf_max) = _bound_pmf(d.pmf, max, cdf_max)
function _bound_dist(d::UncertainDistribution, max, cdf_max)
    cdf_max < 1 && throw(
        ArgumentError(
            "`cdf_max` cannot be applied to a distribution with uncertain " *
                "parameters; set `max` instead"
        )
    )
    return UncertainDistribution(
        d.constructor, d.param_priors, isfinite(max) ? Float64(max) + 1 : d.max
    )
end
function _bound_dist(d::CompositeDelay, max, cdf_max)
    any(c -> c isa UncertainDistribution, d.components) && throw(
        ArgumentError(
            "cannot bound a composite delay with uncertain components; " *
                "bound the components instead"
        )
    )
    return _bound_pmf(discretise(d).pmf, max, cdf_max)
end

"""
    fix_parameters(d; strategy = :mean, rng = Random.default_rng())

Remove the uncertainty from a distribution, as distspec does. An
[`UncertainDistribution`](@ref) becomes a distribution with fixed
parameters, keeping its `max` as a [`BoundedDelay`](@ref). Call this before [`get_pmf`](@ref), which needs a
fixed PMF. Distributions without uncertainty are returned as they are, and
a [`CompositeDelay`](@ref) is fixed component by component.

# Keyword Arguments
- `strategy`: `:mean` (default) uses the mean of each parameter prior.
  `:sample` draws each parameter from its prior.
- `rng`: random number generator for `strategy = :sample`.

# Examples

```julia
using EpiNow2
fix_parameters(example_incubation_period())
```
"""
function fix_parameters(
        d::UncertainDistribution; strategy::Union{Symbol, AbstractString} = :mean,
        rng::Random.AbstractRNG = Random.default_rng()
    )
    s = Symbol(strategy)
    s in (:mean, :sample) || throw(
        ArgumentError("`strategy` must be :mean or :sample, got :$s")
    )
    values = s == :mean ? [mean(p) for p in d.param_priors] :
        [rand(rng, p) for p in d.param_priors]
    return _bound_dist(d.constructor(values...), d.max - 1, 1.0)
end
fix_parameters(d::DelayDistribution; kwargs...) = d
function fix_parameters(d::CompositeDelay; kwargs...)
    return CompositeDelay(
        DelayDistribution[fix_parameters(c; kwargs...) for c in d.components]
    )
end

"""
    collapse(d)

Convolve consecutive [`NonParametricDist`](@ref) components of a
[`CompositeDelay`](@ref) into one, as distspec does. Other components keep
their order. If one component is left it is returned on its own. Any other
distribution is returned as it is.

# Examples

```julia
using EpiNow2, Distributions
d = discretise(Gamma(3, 0.5); max = 10) + discretise(Gamma(2, 0.5); max = 5)
collapse(d + LogNormal(1.0, 0.5))
```
"""
collapse(d) = d
function collapse(d::CompositeDelay)
    out = DelayDistribution[]
    for c in d.components
        if c isa NonParametricDist && !isempty(out) && out[end] isa NonParametricDist
            out[end] = out[end] + c
        else
            push!(out, c)
        end
    end
    return length(out) == 1 ? only(out) : CompositeDelay(out)
end

# Apply the default CDF level to the parts of a delay that are not
# constrained, as R's `apply_default_cdf_max()` does in the options
# constructors. R warns when a level was given but nothing needed it.
function _apply_default_cdf_max(d, cdf_max::Real, cdf_max_set::Bool)
    if is_constrained(d)
        cdf_max_set && @warn "Ignoring `default_cdf_max`: the distribution is already constrained."
        return d
    end
    return bound_dist(d; cdf_max)
end
function _apply_default_cdf_max(d::UncertainDistribution, cdf_max::Real, cdf_max_set::Bool)
    cdf_max_set && @warn "Ignoring `default_cdf_max`: the distribution is already constrained."
    return d
end
function _apply_default_cdf_max(d::CompositeDelay, cdf_max::Real, cdf_max_set::Bool)
    comps = DelayDistribution[
        c isa UncertainDistribution || is_constrained(c) ? c :
            bound_dist(c; cdf_max) for c in d.components
    ]
    cdf_max_set && all(is_constrained, d.components) &&
        @warn "Ignoring `default_cdf_max`: the distribution is already constrained."
    return CompositeDelay(comps)
end

# Resolve `default_cdf_max` and the deprecated `default_cdf_cutoff`, which is
# the tail probability to drop, i.e. `1 - default_cdf_max`.
function _resolve_cdf_max(default_cdf_max, default_cdf_cutoff, caller::Symbol)
    if !isnothing(default_cdf_cutoff)
        Base.depwarn(
            "`default_cdf_cutoff` is deprecated; use " *
                "`default_cdf_max = 1 - default_cdf_cutoff`.",
            caller; force = true
        )
        return (1.0 - default_cdf_cutoff, true)
    end
    return isnothing(default_cdf_max) ? (0.999, false) : (Float64(default_cdf_max), true)
end

# ── Internal helpers ─────────────────────────────────────────────────────

function _moments_to_lognormal(mean, sd)
    σ² = log(1 + (sd / mean)^2)
    μ = log(mean) - σ² / 2
    return (μ, sqrt(σ²))
end
