<div align="center">

# fuzzysample

**Simulation, arithmetic and statistical inference for random fuzzy numbers drawn from a given probability distribution**

[![Tests](https://github.com/yamenetoo/fuzzysample/actions/workflows/tests.yml/badge.svg)](https://github.com/yamenetoo/fuzzysample/actions/workflows/tests.yml)
[![Python](https://img.shields.io/badge/python-3.10%20%7C%203.12%20%7C%203.13-blue.svg)](https://github.com/yamenetoo/fuzzysample)
[![License: MIT](https://img.shields.io/badge/license-MIT-green.svg)](LICENSE)
[![Version](https://img.shields.io/badge/version-0.4.1-orange.svg)](CHANGELOG.md)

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
7. [Distances between fuzzy numbers](#distances-between-fuzzy-numbers)
8. [Theoretical background](#theoretical-background)
9. [Related software](#related-software)
10. [Testing](#testing)
11. [Citation](#citation)
12. [References](#references)
13. [Contributing](#contributing)
14. [License](#license)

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
| `bertoluzza(a, b, theta)` | crisp metric | [∫ (Δmid² + θ Δspr²) dα]^½ | [Bertoluzza1995], [Trutschnig2009] |
| `rho2(a, b)` | crisp metric | `bertoluzza` with θ = 1 | [DiamondKloeden1990] |
| `hausdorff_sup(a, b)` | crisp metric | sup_α max(\|ΔA^L_α\|, \|ΔA^U_α\|) | [PuriRalescu1986] |
| `grzegorzewski(a, b, p, q)` | crisp metric | [(1−q)∫\|ΔA^L\|^p + q∫\|ΔA^U\|^p]^{1/p}, p ∈ [1, ∞] | [Grzegorzewski1998] |
| `signed_distance(a, b)` | signed, ranking | ½∫ (A^L + A^U − B^L − B^U) dα | [YaoWu2000] |
| `hesamian(a, b)` | crisp metric | ∫₀¹ ∫ \|A_β − B_β\| f_α(β) dβ dα on α-values | [Hesamian2020] |
| `hesamian_fuzzy(a, b)` | fuzzy distance | fuzzy version of the above; core = `hesamian` | [Hesamian2020] |
| `fuzzy_absolute_error(a, b)` | fuzzy distance | \|A ⊖_G B\| | [HesamianAkbari2018] |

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

The test suite (57 tests) runs on Python 3.10, 3.12 and 3.13 through continuous
integration. Each theorem in [`docs/theory.md`](docs/theory.md) has a corresponding
numerical test.

## Citation

If you use `fuzzysample` in academic work, please cite it as follows (also available as
`fuzzysample.cite()` and `fuzzysample.BIBTEX`), together with the original works behind the
methods you use (see [References](#references)):

> AL-Mohamad, M. Y. (2026). *fuzzysample: Simulation and inference for random fuzzy
> numbers from a given probability distribution* (Version 0.4.1) [Computer software].
> https://github.com/yamenetoo/fuzzysample

```bibtex
@software{almohamad2026fuzzysample,
  author  = {AL-Mohamad, M. Yamen},
  title   = {fuzzysample: Simulation and inference for random fuzzy numbers
             from a given probability distribution},
  year    = {2026},
  version = {0.4.1},
  url     = {https://github.com/yamenetoo/fuzzysample}
}
```

## References

Source code docstrings cite these works by key, e.g. `[HesamianAkbari2018]`. The full
reference for any key is returned by `fuzzysample.cite(key)`; `fuzzysample.cite()` returns
the citation of the package itself.

### Fuzzy sets, fuzzy numbers and the extension principle

- **[Zadeh1965]** Zadeh, L. A. (1965). Fuzzy sets. Information and Control, 8(3), 338-353.
- **[Zadeh1975]** Zadeh, L. A. (1975). The concept of a linguistic variable and its application to approximate reasoning – I. Information Sciences, 8(3), 199-249.
- **[Nguyen1978]** Nguyen, H. T. (1978). A note on the extension principle for fuzzy sets. Journal of Mathematical Analysis and Applications, 64(2), 369-380.
- **[DuboisPrade1978]** Dubois, D., & Prade, H. (1978). Operations on fuzzy numbers. International Journal of Systems Science, 9(6), 613-626.
- **[DuboisPrade1987]** Dubois, D., & Prade, H. (1987). The mean value of a fuzzy number. Fuzzy Sets and Systems, 24(3), 279-300.
- **[Heilpern1992]** Heilpern, S. (1992). The expected value of a fuzzy number. Fuzzy Sets and Systems, 47(1), 81-86.
- **[DelgadoVilaVoxman1998]** Delgado, M., Vila, M. A., & Voxman, W. (1998). On a canonical representation of fuzzy numbers. Fuzzy Sets and Systems, 93(1), 125-135.
- **[Coroianu2013]** Coroianu, L., Gagolewski, M., & Grzegorzewski, P. (2013). Nearest piecewise linear approximation of fuzzy numbers. Fuzzy Sets and Systems, 233, 26-51.
- **[Hukuhara1967]** Hukuhara, M. (1967). Integration des applications mesurables dont la valeur est un compact convexe. Funkcialaj Ekvacioj, 10, 205-223.
- **[Stefanini2010]** Stefanini, L. (2010). A generalization of Hukuhara difference and division for interval and fuzzy arithmetic. Fuzzy Sets and Systems, 161(11), 1564-1584.

### Fuzzy random variables: ontic and epistemic views

- **[Kwakernaak1978]** Kwakernaak, H. (1978). Fuzzy random variables – I. Definitions and theorems. Information Sciences, 15(1), 1-29.
- **[PuriRalescu1986]** Puri, M. L., & Ralescu, D. A. (1986). Fuzzy random variables. Journal of Mathematical Analysis and Applications, 114(2), 409-422.
- **[CousoDubois2014]** Couso, I., & Dubois, D. (2014). Statistical reasoning with set-valued information: Ontic vs. epistemic views. International Journal of Approximate Reasoning, 55(7), 1502-1518.

### Distances and differences of fuzzy numbers

- **[DiamondKloeden1990]** Diamond, P., & Kloeden, P. (1990). Metric spaces of fuzzy sets. Fuzzy Sets and Systems, 35(2), 241-249.
- **[Bertoluzza1995]** Bertoluzza, C., Corral, N., & Salas, A. (1995). On a new class of distances between fuzzy numbers. Mathware & Soft Computing, 2(2), 71-84.
- **[Grzegorzewski1998]** Grzegorzewski, P. (1998). Metrics and orders in space of fuzzy numbers. Fuzzy Sets and Systems, 97(1), 83-94.
- **[YaoWu2000]** Yao, J.-S., & Wu, K. (2000). Ranking fuzzy numbers based on decomposition principle and signed distance. Fuzzy Sets and Systems, 116(2), 275-288.
- **[Trutschnig2009]** Trutschnig, W., Gonzalez-Rodriguez, G., Colubi, A., & Gil, M. A. (2009). A new family of metrics for compact, convex (fuzzy) sets based on a generalized concept of mid and spread. Information Sciences, 179(23), 3964-3972.
- **[HesamianAkbari2018]** Hesamian, G., & Akbari, M. G. (2018). Fuzzy absolute error distance measure based on a generalised difference operation. International Journal of Systems Science, 49(11), 2454-2462. [https://doi.org/10.1080/00207721.2018.1505002](https://doi.org/10.1080/00207721.2018.1505002)
- **[Hesamian2020]** Hesamian, G. (2020). A fuzzy distance measure for fuzzy numbers. Control and Optimization in Applied Mathematics, 5(1).

### Statistics of fuzzy data and the epistemic bootstrap

- **[Frechet1948]** Frechet, M. (1948). Les elements aleatoires de nature quelconque dans un espace distancie. Annales de l'Institut Henri Poincare, 10(4), 215-310.
- **[Korner1997]** Korner, R. (1997). On the variance of fuzzy random variables. Fuzzy Sets and Systems, 92(1), 83-93.
- **[Sinova2012]** Sinova, B., Gil, M. A., Colubi, A., & Van Aelst, S. (2012). The median of a random fuzzy number. The 1-norm distance approach. Fuzzy Sets and Systems, 200, 99-115.
- **[Efron1979]** Efron, B. (1979). Bootstrap methods: Another look at the jackknife. The Annals of Statistics, 7(1), 1-26.
- **[GrzegorzewskiRomaniuk2022]** Grzegorzewski, P., & Romaniuk, M. (2022). Bootstrap methods for epistemic fuzzy data. International Journal of Applied Mathematics and Computer Science, 32(2), 285-297. [https://doi.org/10.34768/amcs-2022-0021](https://doi.org/10.34768/amcs-2022-0021)
- **[GrzegorzewskiRomaniuk2024]** Grzegorzewski, P., & Romaniuk, M. (2024). Bootstrapped tests for epistemic fuzzy data. International Journal of Applied Mathematics and Computer Science, 34(2), 277-289.
- **[Romaniuk2024]** Romaniuk, M., Grzegorzewski, P., & Parchami, A. (2024). FuzzySimRes: Epistemic bootstrap – an efficient tool for statistical inference based on imprecise data. The R Journal, 16(1).
- **[Nelsen2006]** Nelsen, R. B. (2006). An Introduction to Copulas (2nd ed.). Springer.

### Interval-valued fuzzy numbers

- **[Gorzalczany1987]** Gorzalczany, M. B. (1987). A method of inference in approximate reasoning based on interval-valued fuzzy sets. Fuzzy Sets and Systems, 21(1), 1-17.
- **[WangLi1998]** Wang, G., & Li, X. (1998). The applications of interval-valued fuzzy numbers and interval-distribution numbers. Fuzzy Sets and Systems, 98(3), 331-335.
- **[Mendel2006]** Mendel, J. M., John, R. I., & Liu, F. (2006). Interval type-2 fuzzy logic systems made simple. IEEE Transactions on Fuzzy Systems, 14(6), 808-821.
- **[Torkian2014]** Torkian, F., Arefi, M., & Akbari, M. G. (2014). Multivariate least squares regression using interval-valued fuzzy data and based on extended Yao-Wu signed distance. International Journal of Computational Intelligence Systems, 7(1), 172-185.
- **[AkbariHesamian2018]** Akbari, M. G., & Hesamian, G. (2018). Signed-distance measures oriented to rank interval-valued fuzzy numbers. IEEE Transactions on Fuzzy Systems, 26(6), 3506-3513.
- **[HesamianAkbari2020]** Hesamian, G., & Akbari, M. G. (2020). An interval-valued fuzzy distance measure between two interval-valued fuzzy numbers. Computational and Applied Mathematics, 39(1). [https://doi.org/10.1007/s40314-019-1005-3](https://doi.org/10.1007/s40314-019-1005-3)

### Software

- **[Harris2020]** Harris, C. R., et al. (2020). Array programming with NumPy. Nature, 585, 357-362.
- **[Virtanen2020]** Virtanen, P., et al. (2020). SciPy 1.0: Fundamental algorithms for scientific computing in Python. Nature Methods, 17, 261-272.

## Contributing

Bug reports, feature requests and pull requests are welcome through the
[issue tracker](https://github.com/yamenetoo/fuzzysample/issues). Please include a minimal
reproducible example and make sure that `pytest` passes before submitting a pull request.
Release notes are recorded in [`CHANGELOG.md`](CHANGELOG.md).

## License

Released under the [MIT License](LICENSE).

**Author:** M. Yamen AL-Mohamad — Department of Statistics, University of Tabriz, Iran ·
ORCID [0009-0009-1665-7203](https://orcid.org/0009-0009-1665-7203)
