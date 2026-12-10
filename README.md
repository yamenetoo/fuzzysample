<div align="center">

# fuzzysample

**Simulation, arithmetic and statistical inference for random fuzzy numbers drawn from a given probability distribution**

[![Tests](https://github.com/yamenetoo/fuzzysample/actions/workflows/tests.yml/badge.svg)](https://github.com/yamenetoo/fuzzysample/actions/workflows/tests.yml)
[![Python](https://img.shields.io/badge/python-3.10%20%7C%203.12%20%7C%203.13-blue.svg)](https://github.com/yamenetoo/fuzzysample)
[![License: MIT](https://img.shields.io/badge/license-MIT-green.svg)](LICENSE)
[![Version](https://img.shields.io/badge/version-0.4.0-orange.svg)](CHANGELOG.md)

</div>

---

## Overview

`fuzzysample` is a Python library for generating random samples of fuzzy numbers whose
randomness is linked to a prescribed probability law in a precise and verifiable way.
Given any `scipy.stats` distribution *F* — or a joint distribution, a copula, or a custom
sampler — the library returns *n* fuzzy numbers together with the tools required to analyse
them: fuzzy arithmetic, metrics on the space of fuzzy numbers, and epistemic statistical
inference.

The library is intended for researchers working on fuzzy statistics, imprecise data and
uncertainty quantification who need reproducible simulation studies with a known ground
truth. Every theoretical guarantee stated in the documentation is backed by a numerical test.

**Key properties**

- **Distribution-agnostic** — works with every continuous `scipy.stats` family, frozen or not, and with multivariate laws and copulas.
- **Exact by construction** — the stated relationship between the sample and *F* holds exactly, not approximately (see [Theoretical background](#theoretical-background)).
- **Vectorised** — samples are stored as NumPy arrays; one million fuzzy numbers and their centroids are generated in about 0.3 s on a standard CPU.
- **Complete workflow** — generation, arithmetic, distances, descriptive statistics, the epistemic bootstrap, hypothesis tests, model fitting and I/O in a single package.

<p align="center">
  <img src="examples/demo.png" alt="Examples of simulated fuzzy samples" width="85%">
</p>

## Table of contents

1. [Installation](#installation)
2. [Quick start](#quick-start)
3. [Data-generating mechanisms](#data-generating-mechanisms)
4. [Working with fuzzy samples](#working-with-fuzzy-samples)
5. [Interval-valued fuzzy numbers](#interval-valued-fuzzy-numbers)
6. [API reference](#api-reference)
7. [Theoretical background](#theoretical-background)
8. [Related software](#related-software)
9. [Testing](#testing)
10. [Citation](#citation)
11. [Contributing](#contributing)
12. [License](#license)

## Installation

`fuzzysample` requires Python ≥ 3.10, NumPy ≥ 1.22 and SciPy ≥ 1.8.

```bash
pip install git+https://github.com/yamenetoo/fuzzysample
```

Optional dependencies are available as extras:

| Extra    | Adds                                  |
|----------|---------------------------------------|
| `plot`   | Plotting of membership functions (matplotlib) |
| `pandas` | Conversion to and from DataFrames     |
| `test`   | Test-suite dependencies (pytest)      |
| `all`    | All of the above                      |

```bash
pip install "fuzzysample[all] @ git+https://github.com/yamenetoo/fuzzysample"
```

## Quick start

```python
from scipy import stats
import fuzzysample as fs

F = stats.gamma(3, scale=2)

# 1 000 fuzzy numbers whose centroids form an exact i.i.d. sample from F
sample = fs.matched(F, 1000, characteristic="centroid",
                    left_spread=stats.expon(scale=0.4),
                    right_spread=stats.gamma(2), seed=1)

sample.centroid[:5]          # crisp characteristics as NumPy arrays
fs.ks_check(sample, F)       # Kolmogorov–Smirnov check of the stated property
fs.mean(sample).describe()   # fuzzy mean and its summary
```

## Data-generating mechanisms

The library implements four complementary mechanisms for linking fuzzy data to a
distribution *F*, together with three constructors built on top of them.

| Function            | Quantity that follows *F*                                                          | Returns           |
|---------------------|------------------------------------------------------------------------------------|-------------------|
| `epistemic`         | The latent crisp value underlying each imprecise observation (`sample.origin`)     | `LRSample`        |
| `matched`           | A chosen characteristic: centroid, expected value, core or support midpoint, or a user-defined one | `LRSample` |
| `fuzzy_parameter`   | *F* with fuzzy parameters, via X̃ = Q(U; Θ̃) and the extension principle            | `AlphaCutSample`  |
| `piecewise`         | Origin or characteristic, with random piecewise-linear membership functions        | `AlphaCutSample`  |
| `from_crisp`        | Fuzzification of user-supplied crisp data                                          | either            |
| `multivariate`      | A joint distribution or copula of the underlying values                            | list of samples   |
| `regression`        | Fuzzy responses satisfying E[f(Ỹ) \| x] = β₀ + xᵀβ                                 | `LRSample`        |

Spreads may be constant, random, or dependent on the underlying value through
`fs.proportional(c)` and `fs.conditional(fn)`.

```python
import numpy as np
from scipy import stats
import fuzzysample as fs

F = stats.gamma(3, scale=2)

# Epistemic model: crisp X ~ F observed with 5 % relative imprecision
s1 = fs.epistemic(F, 1000, spread=fs.proportional(0.05),
                  core_width=stats.uniform(0, 0.2), shift=stats.norm(0, 0.1), seed=1)

# Matched characteristic: centroids are exactly distributed as F
s2 = fs.matched(F, 1000, characteristic="centroid",
                left_spread=stats.expon(scale=0.4), right_spread=stats.gamma(2),
                shape=stats.uniform(0.5, 2), seed=2)

# Fuzzy parameters: triangular shape, trapezoidal scale
s3 = fs.fuzzy_parameter(stats.gamma, 1000,
                        {"a": (2.5, 3, 3.5), "scale": (1.8, 1.9, 2.1, 2.3)}, seed=3)

# Random piecewise-linear fuzzy numbers
s4 = fs.piecewise(F, 1000, knots=4, seed=4)

# Fuzzified observed data, dependent fuzzy data and fuzzy regression data
s5 = fs.from_crisp([2.1, 3.4, 5.0], spread=0.3)
x, y = fs.multivariate(stats.multivariate_normal([0, 0], [[1, .8], [.8, 1]]), 500,
                       method="matched", spread=0.2, seed=5)
X = np.random.default_rng(6).normal(size=(500, 2))
yf = fs.regression(X, [2.0, -1.0], intercept=3.0, spread=fs.proportional(0.1), seed=7)
```

## Working with fuzzy samples

```python
# Representation and validation
s3.alpha_cut(0.5)                                   # (lower, upper) arrays
fs.ks_check(s2, F, "centroid")                      # goodness of fit of the stated property
fs.is_nested(s3)                                    # structural validity of the alpha-cuts

# Arithmetic (element-wise, with broadcasting)
(s1 + fs.triangular(0, 1, 2)) * 2
s1.apply(np.log)                                    # monotone maps through alpha-cuts

# Metrics and descriptive statistics
fs.bertoluzza(s1, s2, theta=1/3)                    # pairwise Bertoluzza distance
fs.hesamian(s1, s2)                                 # Hesamian (2020) integral distance
fs.fuzzy_absolute_error(s1, s2)                     # fuzzy-valued distance |A (-)_G B|
fs.mean(s1), fs.variance(s1), fs.median(s1)

# Epistemic inference
fs.epistemic_estimate(s1, np.median, B=500)         # estimate and imprecision s.d.
fs.epistemic_test(s1, F, B=200)                     # one-sample goodness of fit
fs.epistemic_test(s1, other=s4, test="ks")          # two-sample comparison
fs.fit_epistemic(s1, stats.gamma, B=100, floc=0)    # maximum likelihood from fuzzy data

# Input / output
fs.save(s1, "s1.npz"); s1 = fs.load("s1.npz")
s2.to_dataframe()                                   # requires pandas
s4.plot(range(10))                                  # requires matplotlib
```

Complete scripts are provided in [`examples/demo.py`](examples/demo.py),
[`examples/statistics_demo.py`](examples/statistics_demo.py) and [`examples/ivfn_demo.py`](examples/ivfn_demo.py).

## Interval-valued fuzzy numbers

An interval-valued fuzzy number (IVFN) Ã = [Ã⁻, Ã⁺] assigns to every x an interval of
membership degrees [μ⁻(x), μ⁺(x)]. In `fuzzysample` the upper function μ⁺ is a normal fuzzy
number, and the lower function is μ⁻ = h·μ₀ with μ₀ normal and height 0 < h ≤ 1, subject to
μ⁻ ≤ μ⁺. The region between the two functions is the *footprint of uncertainty* (FOU).
`IVFNSample` stores a sample of IVFNs; any `LRSample` or `AlphaCutSample` can serve as either
function.

```python
from scipy import stats
import fuzzysample as fs

F = stats.gamma(3, scale=2)

# Random IVFNs: upper functions with centroids ~ F, lower functions shrunk towards the core
s = fs.interval_valued(F, 1000, method="matched", spread=stats.expon(scale=0.6),
                       shrink=stats.uniform(0.3, 0.5), height=0.8, seed=1)

x = fs.ivfn(upper=(1, 3, 6), lower=(2, 3, 4), height=0.7)   # a single IVFN
y = fs.from_fuzzy(fs.piecewise(F, 100, seed=2), shrink=0.5)  # IVFNs from ordinary fuzzy numbers

s.centroid, s.fou_area, s.membership([2.5, 3.0])             # characteristics
r = (s + x) * 2                                              # arithmetic (heights: min rule)
fs.ivfn_distance(s, x, metric="bertoluzza", weight=0.5)      # IVFN metric from any fuzzy metric
fs.ivfn_hausdorff(s, x), fs.ivfn_signed_distance(s, x)
fs.ivfn_mean(s), fs.ivfn_variance(s)                         # Aumann mean, Fréchet variance
s.plot(range(5))                                             # FOU plot
```

| Function | Description |
|----------|-------------|
| `IVFNSample(upper, lower, height)` | Sample of IVFNs; validates μ⁻ ≤ μ⁺ |
| `ivfn(upper, lower, height)` | One triangular or trapezoidal IVFN |
| `from_fuzzy(sample, shrink, height)` | IVFNs whose lower functions are the given numbers shrunk towards their cores |
| `interval_valued(dist, n, method, ...)` | Random IVFNs; the guarantee of `method` (`epistemic`, `matched`, `piecewise`) applies to the upper functions |
| `centroid`, `centroid_lower`, `centroid_upper`, `fou_area`, `expected_interval`, `signed_value`, `membership`, `alpha_cut_lower`, `alpha_cut_upper` | Characteristics |
| `+`, `-`, `*`, `/`, `apply` | Extension-principle arithmetic on the lower and upper functions |
| `ivfn_distance(a, b, metric, weight, p)` | [w·d(Ã⁺, B̃⁺)^p + (1 − w)·d(Ã⁻, B̃⁻)^p]^{1/p} + (1 − w)·\|h_A − h_B\| for any fuzzy metric d |
| `ivfn_hausdorff`, `ivfn_signed_distance` | Max-type Hausdorff distance; mean of the Yao–Wu signed distances of the two functions |
| `ivfn_mean`, `ivfn_variance` | Cut-wise mean and Fréchet variance |

<p align="center">
  <img src="examples/ivfn_demo.png" alt="Simulated interval-valued fuzzy numbers" width="85%">
</p>

## API reference

| Area              | Public objects |
|-------------------|----------------|
| Fuzzy numbers     | `LRSample` (LR numbers with power shapes and closed-form integrals), `AlphaCutSample` (piecewise-linear numbers), `triangular`, `trapezoidal`, `concat` |
| Generators        | `epistemic`, `matched`, `fuzzy_parameter`, `piecewise`, `from_crisp`, `multivariate`, `regression`, `proportional`, `conditional` |
| Characteristics   | `centroid`, `expected_value`, `value`, `ambiguity`, `area`, `width`, `core`, `support`, `membership`, `contains`, `describe` |
| Arithmetic        | `+`, `-`, `*`, `/`, `apply`, `minimum`, `maximum` |
| Distances         | `bertoluzza`, `rho2`, `hausdorff_sup`, `grzegorzewski`, `signed_distance`, `hesamian`, `hesamian_fuzzy`, `fuzzy_absolute_error`, `distance_matrix` (see [Distances](#distances-between-fuzzy-numbers)) |
| Operations        | `alpha_values`, `generalized_difference`, `fuzzy_abs` |
| Statistics        | `mean`, `variance`, `median`, `epistemic_bootstrap`, `epistemic_estimate`, `epistemic_test`, `fit_epistemic` |
| Interval-valued   | `IVFNSample`, `ivfn`, `from_fuzzy`, `interval_valued`, `ivfn_distance`, `ivfn_hausdorff`, `ivfn_signed_distance`, `ivfn_mean`, `ivfn_variance` |
| Theory            | `theory.extreme_parameters`, `theory.coverage_probability`, `theory.expected_membership`, `theory.endpoint_distribution` |
| Validation & I/O  | `ks_check`, `coverage`, `is_nested`, `save`, `load`, `to_dataframe`, `from_dataframe` |

## Distances between fuzzy numbers

All distances are computed element-wise (A_i against B_i) and vectorised over the sample.
Crisp distances return an array; fuzzy distances return an `AlphaCutSample`.

| Function | Type | Definition | Reference |
|----------|------|------------|-----------|
| `bertoluzza(a, b, theta)` | crisp metric | [∫ (Δmid² + θ Δspr²) dα]^½ | Bertoluzza et al. (1995); Trutschnig et al. (2009) |
| `rho2(a, b)` | crisp metric | `bertoluzza` with θ = 1 | Diamond & Kloeden (1990) |
| `hausdorff_sup(a, b)` | crisp metric | sup_α max(\|ΔA^L_α\|, \|ΔA^U_α\|) | Puri & Ralescu (1986) |
| `grzegorzewski(a, b, p, q)` | crisp metric | [(1−q)∫\|ΔA^L\|^p + q∫\|ΔA^U\|^p]^{1/p}, p ∈ [1, ∞] | Grzegorzewski (1998) |
| `signed_distance(a, b)` | signed, ranking | ½∫ (A^L + A^U − B^L − B^U) dα | Yao & Wu (2000) |
| `hesamian(a, b)` | crisp metric | ∫₀¹ ∫ \|A_β − B_β\| f_α(β) dβ dα on α-values | Hesamian (2020) |
| `hesamian_fuzzy(a, b)` | fuzzy distance | fuzzy version of the above; core = `hesamian` | Hesamian (2020) |
| `fuzzy_absolute_error(a, b)` | fuzzy distance | \|A ⊖_G B\| | Hesamian & Akbari (2018) |

Here A_β denotes the *α-values* of A (`alpha_values`): A_β = A^L_{2β} for β ≤ ½ and
A^U_{2(1−β)} for β ≥ ½. The generalised difference `generalized_difference(a, b)` has
α-cuts [min f, max f] over β ∈ [α/2, 1 − α/2], where f(β) = A_β − B_β. Unlike the Hukuhara
and generalised Hukuhara differences, it exists for every pair of fuzzy numbers.

> **Note.** For Example 2 of Hesamian (2020), A = (7; 1.3, 0.7)_T and B = (3; 0.4, 0.2)_T, the
> paper reports d_a = 3.898. Evaluating the paper's own definition (Theorem 1), both in
> closed form and by direct double integration, gives 3.9667, which is the value this package
> returns. The formulas for the generalised difference and the absolute value follow later
> papers that restate Hesamian & Akbari (2018); the original article was not available to us.

## Theoretical background

Formal statements and proofs are given in [`docs/theory.md`](docs/theory.md). The two
central results are summarised below.

**Matched characteristics.** Let *f* be a translation-equivariant characteristic, that is,
*f*(A + t) = *f*(A) + t. If a shape A₀ is drawn independently of C ~ F and
X̃ = A₀ + (C − *f*(A₀)), then *f*(X̃) = C exactly, whatever the distribution of the shapes.
The construction therefore transfers joint distributions, copulas and regression
structures from crisp to fuzzy data without approximation.

**Fuzzy-parameter quantile transform.** Let X̃ = Q(U; Θ̃), with U ~ Uniform(0, 1) and Q
continuous in θ. Then X̃ is a fuzzy number whose α-cuts are the images of the α-cuts of the
parameter box. If Q is monotone in each parameter, the extremes are attained at the corners
of the box, so `search="vertices"` is exact. If, in addition, the direction of monotonicity
does not depend on u — as for location and scale parameters and for stochastically ordered
shape parameters such as the gamma shape — the endpoints of X̃_α are distributed as
F(·; θ_α^L) and F(·; θ_α^U), and

$$
P\left(x \in \tilde X_\alpha\right) = F(x;\theta_\alpha^L) - F(x;\theta_\alpha^U),
\qquad
\mathbb{E}\,\mu_{\tilde X}(x) = \int_0^1 \left[F(x;\theta_\alpha^L) - F(x;\theta_\alpha^U)\right] d\alpha .
$$

The Weibull shape parameter violates the last condition; `theory.extreme_parameters`
detects such cases and raises an informative error.

## Related software

| Package | Language | Scope |
|---------|----------|-------|
| `FuzzySimRes` (Romaniuk, Grzegorzewski, Parchami) | R | Epistemic fuzzy samples and the epistemic bootstrap |
| `FuzzyNumbers` | R | Representation and arithmetic of fuzzy numbers |
| `genfrn`, `Sim.PLFN` | R | Random triangular, trapezoidal and piecewise-linear numbers |
| `pyofn` | Python | Ordered fuzzy random variables (normal and uniform laws) |
| `axisfuzzy`, `mohupy` | Python | Random q-rung orthopair membership degrees |
| `scikit-fuzzy`, `simpful`, `fuzzysets`, `fuzzytool` | Python | Fuzzy logic and fuzzy arithmetic; no distribution-based simulation |

**Contribution of `fuzzysample`:** support for any `scipy.stats` law or joint law; LR fuzzy
numbers with random shapes; exact matching of characteristics; value-dependent imprecision;
the fuzzy-parameter quantile transform with its exact distributional results; and the
epistemic bootstrap, tests and estimation in Python.

## Testing

```bash
git clone https://github.com/yamenetoo/fuzzysample
cd fuzzysample
pip install -e ".[test]"
pytest
```

The test suite (56 tests) runs on Python 3.10, 3.12 and 3.13 through continuous
integration. Each theorem in [`docs/theory.md`](docs/theory.md) has a corresponding
numerical test.

## Citation

If you use `fuzzysample` in academic work, please cite it as follows:

> AL-Mohamad, M. Y. (2026). *fuzzysample: Simulation and inference for random fuzzy
> numbers from a given probability distribution* (Version 0.4.0) [Computer software].
> https://github.com/yamenetoo/fuzzysample

```bibtex
@software{almohamad2026fuzzysample,
  author  = {AL-Mohamad, M. Yamen},
  title   = {fuzzysample: Simulation and inference for random fuzzy numbers
             from a given probability distribution},
  year    = {2026},
  version = {0.4.0},
  url     = {https://github.com/yamenetoo/fuzzysample}
}
```

## References for the distances

- Bertoluzza, C., Corral, N., & Salas, A. (1995). On a new class of distances between fuzzy numbers. *Mathware & Soft Computing*, 2, 71–84.
- Grzegorzewski, P. (1998). Metrics and orders in space of fuzzy numbers. *Fuzzy Sets and Systems*, 97(1), 83–94.
- Hesamian, G. (2020). A fuzzy distance measure for fuzzy numbers. *Control and Optimization in Applied Mathematics*, 5(1).
- Hesamian, G., & Akbari, M. G. (2018). Fuzzy absolute error distance measure based on a generalised difference operation. *International Journal of Systems Science*, 49(11), 2454–2462. https://doi.org/10.1080/00207721.2018.1505002
- Trutschnig, W., González-Rodríguez, G., Colubi, A., & Gil, M. Á. (2009). A new family of metrics for compact, convex (fuzzy) sets based on a generalized concept of mid and spread. *Information Sciences*, 179, 3964–3972.
- Yao, J.-S., & Wu, K. (2000). Ranking fuzzy numbers based on decomposition principle and signed distance. *Fuzzy Sets and Systems*, 116, 275–288.

## Contributing

Bug reports, feature requests and pull requests are welcome through the
[issue tracker](https://github.com/yamenetoo/fuzzysample/issues). Please include a minimal
reproducible example and make sure that `pytest` passes before submitting a pull request.
Release notes are recorded in [`CHANGELOG.md`](CHANGELOG.md).

## License

Released under the [MIT License](LICENSE).

**Author:** M. Yamen AL-Mohamad — Department of Statistics, University of Tabriz, Iran ·
ORCID [0009-0009-1665-7203](https://orcid.org/0009-0009-1665-7203)
