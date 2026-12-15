# EpiNow2.jl

**Estimate real-time case counts and time-varying epidemiological parameters.**

A Julia implementation of the [EpiNow2](https://epiforecasts.io/EpiNow2/) methodology, with the same opinionated interface for Rt estimation. It uses [Turing.jl](https://turinglang.org/) directly for Bayesian inference.

## Why EpiNow2.jl?
- `epinow()`, `estimate_infections()`, `estimate_secondary()`, `estimate_truncation()` and the `*_opts()` constructors keep the names and defaults they have in the R package.

- It fits the same renewal-equation model as the R package, with a Gaussian process (HSGP), random walk or back-calculation for Rt, uncertain delay distributions, negative binomial or Poisson observations with day-of-week effects, right-truncation adjustment, population depletion and forecasting.

- Inference runs in Julia through Turing.jl, with a choice of automatic differentiation backends and no Stan toolchain to install.

- `regional_epinow()` fits several regions in parallel on Julia threads.

Which R features are ported, and against which EpiNow2 commit, is tracked in [`PARITY.md`](https://github.com/sbfnk/EpiNow2.jl/blob/main/PARITY.md).

## Quick start

```julia
using EpiNow2
using Distributions

cases = first(example_confirmed(), 60)

result = epinow(
    cases;
    generation_time = gt_opts(discretise(LogNormal(1.6, 0.5); max = 14)),
    delays = delay_opts(discretise(LogNormal(0.5, 0.5); max = 14)),
)

summary(result)
```

## Installation

EpiNow2.jl is not yet registered. Install it from GitHub:

```julia
using Pkg
Pkg.add(url = "https://github.com/sbfnk/EpiNow2.jl")
```

## Interface mapping from R

|                   R (EpiNow2) |                              Julia (EpiNow2.jl) |                                            Notes |
| -----------------------------:| -----------------------------------------------:| ------------------------------------------------:|
|                    `epinow()` |                                      `epinow()` |                                                  |
|       `estimate_infections()` |                         `estimate_infections()` |                                                  |
|        `estimate_secondary()` |                          `estimate_secondary()` |                                                  |
|       `estimate_truncation()` |                         `estimate_truncation()` |                                                  |
|             `estimate_dist()` |                               `estimate_dist()` |                                                  |
|           `regional_epinow()` |                             `regional_epinow()` |                               Uses Julia threads |
|                 `stan_opts()` |                              `inference_opts()` |                        Turing.jl instead of Stan |
| `LogNormal()`, `Gamma()`, ... | `LogNormal`, `Gamma`, ... from Distributions.jl | Uncertain parameters via `UncertainDistribution` |
|             `NonParametric()` |                             `NonParametricDist` |                                                  |
|           `data.table` output |                              `DataFrame` output |                                                  |
|               `ggplot2` plots |         Makie, through the CairoMakie extension |                                                  |

## Related packages
- [EpiNow2](https://github.com/epiforecasts/EpiNow2) is the R package this one ports.

- [CensoredDistributions.jl](https://github.com/EpiAware/CensoredDistributions.jl) provides the censored delay distributions used to discretise delays and fit them with `estimate_dist()`.

- [Turing.jl](https://turinglang.org/) runs the inference.

## Where to learn more
- The [documentation](https://sbfnk.github.io/EpiNow2.jl/dev/) has a worked example of the full workflow and the API reference.

- The [R package documentation](https://epiforecasts.io/EpiNow2/) explains the model in depth; the Julia port follows it.

## Contributing

We welcome contributions and new contributors! Please open an issue or pull request on [GitHub](https://github.com/sbfnk/EpiNow2.jl). This package follows [ColPrac](https://github.com/SciML/ColPrac) and is formatted with [Runic](https://github.com/fredrikekre/Runic.jl).

## How to cite

If you use EpiNow2 in your work, please cite it. Citation metadata lives in [`CITATION.cff`](https://github.com/sbfnk/EpiNow2.jl/blob/main/CITATION.cff), which GitHub renders as a "Cite this repository" button on the repository page.

## Code of conduct

Please note that the EpiNow2 project is released with a [Contributor Code of Conduct](https://github.com/EpiAware/.github/blob/main/CODE_OF_CONDUCT.md). By contributing, you agree to abide by its terms.

## License

Released under the [MIT License](https://github.com/sbfnk/EpiNow2.jl/blob/main/LICENSE).
