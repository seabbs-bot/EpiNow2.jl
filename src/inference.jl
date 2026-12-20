# ── Inference engine ──────────────────────────────────────────────────────
#
# Wraps Turing.jl sampling. Handles NUTS, ADVI, and generated quantities
# extraction for the return values from @model functions.

"""
    run_inference(model, opts::InferenceOpts) -> EpiNow2Fit

Run Bayesian inference on the assembled Turing model.
"""
function run_inference(model, metadata, opts::InferenceOpts)
    chain = _sample(model, opts)
    gq_vec = _extract_generated_quantities(model, chain)
    return EpiNow2Fit(chain, gq_vec, metadata)
end

"""
Extract generated quantities by replaying the model for each posterior draw.

Uses `Turing.returned(model, chain)` so that array-valued parameters
(e.g. `gp_z[1..N]`, `rw_noise[1..N]`) are correctly conditioned on
their per-sample values. The previous hand-rolled approach
(`VarName{Symbol("gp_z[1]")}() => …`) constructed VarNames with the
literal symbol `:gp_z[1]` rather than the proper
`VarName{:gp_z}` + `IndexLens((1,))`, which silently re-sampled
the array params from the prior on replay and produced summaries
inconsistent with the chain's posterior (most visibly: a flat
posterior median Rt that didn't track the data, even though the
chain itself sampled correctly).
"""
function _extract_generated_quantities(model, chain)
    return vec(Turing.returned(model, chain))
end

function _sample(model, opts::InferenceOpts)
    opts.sampler == nuts || return _sample_approximate(model, opts)
    # Seed the global RNG and use it directly. Constructing a fresh
    # Random.Xoshiro(seed) and passing it explicitly turned out to
    # produce a different sample path than `Random.seed!(seed)` +
    # default RNG, despite the nominally identical seed — the latter
    # explores the full posterior cleanly while the former gets
    # stuck in a flat-Rt mode.
    sampler = _make_sampler(opts, model)
    isnothing(opts.seed) || Random.seed!(opts.seed)
    inits = _nuts_inits(model, opts)

    # `num_warmup` is the number of adaptation iterations AbstractMCMC
    # runs *before* the `N` sampling iterations and which are
    # discarded from the returned chain. Pass it explicitly: without
    # it, sampling proceeds with un-adapted step size / mass matrix
    # and the returned chain is contaminated with un-adapted samples,
    # producing a flat posterior median Rt.

    return if opts.chains > 1
        Turing.sample(
            model, sampler, MCMCThreads(),
            _samples_per_chain(opts), opts.chains;
            num_warmup = opts.warmup,
            initial_params = inits,
            progress = opts.progress,
            chain_type = VNChain,
        )
    else
        Turing.sample(
            model, sampler, _samples_per_chain(opts);
            num_warmup = opts.warmup,
            initial_params = only(inits),
            progress = opts.progress,
            chain_type = VNChain,
        )
    end
end

"""
    EpiNow2Fit

Container for inference results. Holds the MCMC chain, generated
quantities (infections, R, reports from model return values), and
metadata for date mapping.
"""
struct EpiNow2Fit{M, G}
    chain::VNChain
    generated_quantities::Vector{G}
    metadata::M
end

# Each chain draws its share of the total number of samples, as R does.
_samples_per_chain(opts::InferenceOpts) = cld(opts.samples, opts.chains)

# Initial values as in R's `create_initial_conditions()`: R_mean from the
# Rt prior, the GP and breakpoint terms close to zero, a flat day-of-week
# effect, and delay parameters close to their prior means. The rest start
# from a prior draw.
function _initial_params(model)
    fallback = InitFromPrior()
    args = hasproperty(model.args, :setup) ? merge(model.args, model.args.setup) :
        model.args
    (hasproperty(args, :latent) && args.latent isa RenewalLatent) ||
        return fallback
    init = (; R_mean = rand(args.rt_prior), log_initial_infections = randn())
    if args.use_gp
        n_gp = args.gp_kernel == periodic ? 2 * args.gp_n_basis : args.gp_n_basis
        init = (; init..., gp_z = 0.1 .* randn(n_gp))
    end
    if args.bp_n > 0
        init = (; init..., bp_sd = abs(0.1 * randn()), bp_effects = 0.1 .* randn(args.bp_n))
    end
    if !isnothing(args.week)
        init = (; init..., week_effect = fill(1 / args.week.length, args.week.length))
    end
    isempty(args.gt.uncertain) ||
        (init = (; init..., gt_params = _near_means(args.gt)))
    isempty(args.delay.uncertain) ||
        (init = (; init..., delay_params = _near_means(args.delay)))
    isnothing(args.trunc) ||
        (init = (; init..., trunc_params = _near_means(args.trunc)))
    return InitFromParams(init, fallback)
end

# A draw within the bounds of `prior` from a normal distribution with the
# mean and a tenth of the standard deviation of the prior before truncation.
function _near_prior_mean(prior)
    base = prior isa Distributions.Truncated ? prior.untruncated : prior
    return rand(
        truncated(Normal(mean(base), std(base) / 10), minimum(prior), maximum(prior))
    )
end

# ── Approximate inference ────────────────────────────────────────────────
#
# Variational inference, the Laplace approximation and Pathfinder all give
# draws in the unconstrained space. They are mapped back to the model's
# parameters and returned as a single chain, so the rest of the pipeline is
# the same as for NUTS.

function _sample_approximate(model, opts::InferenceOpts)
    isnothing(opts.seed) || Random.seed!(opts.seed)
    adtype = _resolve_adtype(opts.adtype, model)
    draws = if opts.sampler == vb
        _vb_draws(model, opts, adtype)
    elseif opts.sampler == laplace
        _laplace_draws(model, opts, adtype)
    else
        _pathfinder_draws(model, opts, adtype, opts.samples)
    end
    return _draws_to_chain(model, draws)
end

# The log density in the unconstrained space of the model.
function _unconstrained_ldf(model, getlogdensity = Turing.DynamicPPL.getlogjoint_internal)
    return Turing.DynamicPPL.LogDensityFunction(
        model, getlogdensity, Turing.DynamicPPL.LinkAll()
    )
end

# A `(parameters, draws)` matrix of unconstrained draws as a one-chain
# `VNChain` of the model's parameters.
function _draws_to_chain(model, draws::AbstractMatrix)
    ldf = _unconstrained_ldf(model)
    params = [Turing.DynamicPPL.ParamsWithStats(c, ldf) for c in eachcol(draws)]
    return Turing.AbstractMCMC.from_samples(VNChain, hcat(params))
end

# The initial values of `_initial_params` in the unconstrained space.
function _unconstrained_init(model)
    rng = Random.default_rng()
    vi = Turing.DynamicPPL.VarInfo(rng, model, _initial_params(model))
    return collect(Turing.DynamicPPL.link(vi, model)[:])
end

# AdvancedVI's Enzyme path fails to compile on this model (an
# `EnzymeInternalError`), so a variational fit differentiates with
# ForwardDiff when the Enzyme default is set.
_vi_adtype(adtype, model) = adtype
_vi_adtype(::ADTypes.AutoEnzyme, model) =
    _resolve_adtype(ADTypes.AutoForwardDiff(), model)

function _vb_draws(model, opts, adtype)
    adtype = _vi_adtype(adtype, model)
    location = _unconstrained_init(model)
    family(rng, ldf; kwargs...) =
        Turing.q_meanfield_gaussian(rng, ldf; location, kwargs...)
    result = Turing.vi(
        model, family, opts.iter; adtype, show_progress = opts.progress
    )
    return rand(result.q, opts.samples)
end

# A normal approximation at the mode of the log density in the unconstrained
# space, with the covariance from the Hessian there. The log density includes
# the Jacobian of the transform. Without it, the mode of a prior with
# unbounded density at its lower bound (such as a Gamma with shape below one)
# sits on the boundary, where the Hessian is degenerate. This differs from
# R's default of `jacobian = FALSE`.
function _laplace_draws(model, opts, adtype)
    ldf = _unconstrained_ldf(model)
    logdensity(x) = Turing.DynamicPPL.LogDensityProblems.logdensity(ldf, x)
    # Turing's mode estimation drops the Jacobian, so call the optimiser it
    # uses directly.
    optimisation = Turing.Optimisation
    problem = optimisation.Optimization.OptimizationProblem(
        optimisation.Optimization.OptimizationFunction((x, _) -> -logdensity(x), adtype),
        _unconstrained_init(model)
    )
    mode = optimisation.Optimization.solve(
        problem, optimisation.LBFGS(); maxiters = opts.iter
    ).u
    hess = ForwardDiff.hessian(logdensity, mode)
    return rand(Distributions.MvNormal(mode, _covariance(hess)), opts.samples)
end

# The inverse of the negative Hessian as a covariance. A Hessian that is not
# negative definite (the mode is not a maximum) has its eigenvalues bounded
# away from zero so that the draws spread along the flat directions.
function _covariance(hess)
    h = LinearAlgebra.Symmetric(-hess)
    LinearAlgebra.isposdef(h) && return LinearAlgebra.Symmetric(inv(h))
    vals, vecs = LinearAlgebra.eigen(h)
    vals = max.(vals, 1.0e-6)
    return LinearAlgebra.Symmetric(vecs * LinearAlgebra.Diagonal(inv.(vals)) * vecs')
end

# Provided by the Pathfinder extension: `ndraws` unconstrained draws.
function _pathfinder_draws(model, opts, adtype, ndraws)
    throw(ArgumentError("`sampler = :pathfinder` and `init_method = :pathfinder` need Pathfinder.jl. Run `using Pathfinder`."))
end

# ── NUTS initialisation ──────────────────────────────────────────────────

function _nuts_inits(model, opts::InferenceOpts)
    if opts.init_method == :prior
        return [_initial_params(model) for _ in 1:opts.chains]
    elseif opts.init_method == :pathfinder
        adtype = _resolve_adtype(opts.adtype, model)
        draws = _pathfinder_draws(model, opts, adtype, max(100, opts.chains))
        ldf = _unconstrained_ldf(model)
        picks = Random.randperm(size(draws, 2))[1:opts.chains]
        return [
            InitFromParams(
                Turing.DynamicPPL.ParamsWithStats(draws[:, i], ldf).params
            ) for i in picks
        ]
    end
    throw(ArgumentError("`init_method` must be `:prior` or `:pathfinder`"))
end

# ── Sampler construction ─────────────────────────────────────────────────

function _make_sampler(opts::InferenceOpts, model)
    return Turing.NUTS(
        opts.warmup,
        opts.target_acceptance;
        max_depth = opts.max_treedepth,
        adtype = _resolve_adtype(opts.adtype, model)
    )
end

# ForwardDiff's default splits the parameters into chunks of at most 12 and
# runs the model once per chunk. Fewer, wider chunks make the gradient
# several times faster for these models. Beyond about 64 partials a wider
# chunk costs as much per parameter as another pass, so larger models are
# split into equal chunks no wider than that.
const _MAX_CHUNKSIZE = 64

_resolve_adtype(adtype, model) = adtype
function _resolve_adtype(adtype::ADTypes.AutoForwardDiff{nothing}, model)
    dynamicppl = Turing.DynamicPPL
    # Counting the parameters runs the model with values drawn from the
    # global RNG. Restoring its state keeps a seed set by the caller giving
    # the same draws as without this step.
    rng_state = copy(Random.default_rng())
    ldf = dynamicppl.LogDensityFunction(
        model, dynamicppl.getlogjoint_internal, dynamicppl.LinkAll()
    )
    copy!(Random.default_rng(), rng_state)
    n = max(dynamicppl.LogDensityProblems.dimension(ldf), 1)
    chunksize = cld(n, cld(n, _MAX_CHUNKSIZE))
    return ADTypes.AutoForwardDiff(; chunksize, tag = adtype.tag)
end
