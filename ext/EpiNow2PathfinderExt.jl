module EpiNow2PathfinderExt

using EpiNow2: EpiNow2, InferenceOpts
using Pathfinder: Pathfinder
using Random: Random
using Turing: Turing

# Multi-path Pathfinder draws in the unconstrained space of the model. Each
# path starts from the initial values of `NUTS`. The relative tolerance stops
# L-BFGS once the log density has stopped improving, which it otherwise does
# not for models with flat directions.
function EpiNow2._pathfinder_draws(
        model::Turing.DynamicPPL.Model, opts::InferenceOpts, adtype, ndraws::Int
    )
    init = [EpiNow2._initial_params(model) for _ in 1:opts.num_paths]
    result = Pathfinder.multipathfinder(
        model, ndraws; init, adtype, maxiters = opts.iter, reltol = 1.0e-8,
        init_sampler = Turing.InitFromPrior(), progress = opts.progress
    )
    return result.draws
end

end
