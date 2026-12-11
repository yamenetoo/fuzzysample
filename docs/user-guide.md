# User guide

This guide shows how to generate fuzzy samples from a probability distribution and how to analyse them. Each section is self-contained; the [API reference](api.md) documents every argument.

## Contents

1. [Concepts](#concepts)
2. [Generating fuzzy samples](#generating-fuzzy-samples)
3. [Specifying spreads, shapes and widths](#specifying-spreads-shapes-and-widths)
4. [Working with fuzzy samples](#working-with-fuzzy-samples)
5. [Epistemic statistical inference](#epistemic-statistical-inference)
6. [Reproducibility and performance](#reproducibility-and-performance)

## Concepts

A **fuzzy number** $\tilde A$ is a fuzzy subset of $\mathbb{R}$ with a normal, upper semi-continuous, fuzzy-convex membership function of bounded support [[Zadeh1965](references.md#zadeh1965); [DuboisPrade1978](references.md#duboisprade1978)]. It is described equivalently by its $\alpha$-cuts $\tilde A_\alpha = [\tilde A^L_\alpha, \tilde A^U_\alpha]$, $\alpha \in [0, 1]$.

`fuzzysample` stores a whole sample of $n$ fuzzy numbers in one object:

| Container | Representation | Typical use |
|---|---|---|
| `LRSample` | LR numbers with power shapes $L(t) = 1 - t^p$; closed-form characteristics | Triangular, trapezoidal and smooth LR data |
| `AlphaCutSample` | $\alpha$-cuts on a common grid, linear between levels (PLFN) [[Coroianu2013](references.md#coroianu2013)] | Results of the extension principle, arbitrary shapes |
| `IVFNSample` | Pair of lower and upper membership functions | Interval-valued fuzzy data ([guide](ivfn.md)) |
| `IFNSample` | Membership and non-membership functions | Intuitionistic fuzzy data ([guide](ifn.md)) |

Fuzzy data admit two interpretations [[CousoDubois2014](references.md#cousodubois2014)]. In the **epistemic** view a fuzzy number is an imprecise perception of an unknown crisp value [[Kwakernaak1978](references.md#kwakernaak1978)]; in the **ontic** view the fuzzy number itself is the observed object [[PuriRalescu1986](references.md#puriralescu1986)]. The generators below cover both.

## Generating fuzzy samples

The library implements four complementary mechanisms for linking fuzzy data to a
distribution $F$, together with three constructors built on top of them.

| Function            | Quantity that follows $F$                                                          | Returns           |
|---------------------|------------------------------------------------------------------------------------|-------------------|
| `epistemic`         | The latent crisp value underlying each imprecise observation (`sample.origin`)     | `LRSample`        |
| `matched`           | A chosen characteristic: centroid, expected value, core or support midpoint, or a user-defined one | `LRSample` |
| `fuzzy_parameter`   | $F$ with fuzzy parameters, via $\tilde X = Q(U; \tilde\Theta)$ and the extension principle | `AlphaCutSample`  |
| `piecewise`         | Origin or characteristic, with random piecewise-linear membership functions        | `AlphaCutSample`  |
| `from_crisp`        | Fuzzification of user-supplied crisp data                                          | either            |
| `multivariate`      | A joint distribution or copula of the underlying values                            | list of samples   |
| `regression`        | Fuzzy responses satisfying $\mathbb{E}[f(\tilde Y) \mid x] = \beta_0 + x^\top\beta$ | `LRSample`        |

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

## Specifying spreads, shapes and widths

Every spread, width, shape or increment argument accepts

- a non-negative number (constant for all numbers);
- a frozen `scipy.stats` distribution, from which one value is drawn per number;
- a callable `f(size, rng) -> array`;
- `fs.proportional(c)`: a spread equal to $c\,\lvert x\rvert$, i.e. relative imprecision of a measuring device;
- `fs.conditional(fn)`: a spread equal to $\mathrm{fn}(x)$ for any non-negative function of the underlying value.

`spread` sets both sides; `left_spread` and `right_spread` set them separately, which produces asymmetric numbers. `shape` (or `left_shape`, `right_shape`) sets the LR exponent $p$: $p = 1$ is linear, $p > 1$ fuller, $p < 1$ thinner.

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

Complete scripts are provided in [`examples/demo.py`](https://github.com/yamenetoo/fuzzysample/blob/main/examples/demo.py),
[`examples/statistics_demo.py`](https://github.com/yamenetoo/fuzzysample/blob/main/examples/statistics_demo.py) and [`examples/ivfn_demo.py`](https://github.com/yamenetoo/fuzzysample/blob/main/examples/ivfn_demo.py).

## Epistemic statistical inference

For epistemic data the **epistemic bootstrap** [[GrzegorzewskiRomaniuk2022](references.md#grzegorzewskiromaniuk2022)] draws, for every fuzzy observation, a crisp value from its $\alpha$-cuts at a random level, and repeats this $B$ times. Any classical statistic or test can then be applied to the $B$ crisp samples; the spread of the $B$ results measures how much the conclusion depends on the imprecision of the data [[GrzegorzewskiRomaniuk2024](references.md#grzegorzewskiromaniuk2024)].

```python
import numpy as np
from scipy import stats
import fuzzysample as fs

F = stats.gamma(a=3, scale=2)
Y = fs.epistemic(F, 200, spread=fs.proportional(0.1), seed=1)

est = fs.epistemic_estimate(Y, np.mean, B=500, seed=2)
est["estimate"], est["sd"]                 # (5.806, 0.016)

res = fs.epistemic_test(Y, F, B=200, seed=3)
res["pvalue_median"], res["pvalue_range"]  # (0.281, (0.104, 0.546))
```

| Function | Purpose |
|---|---|
| `epistemic_bootstrap(sample, B, method)` | Crisp bootstrap samples (`"standard"` or `"antithetic"`; `resample=True` also resamples observations) |
| `epistemic_estimate(sample, statistic, B)` | Point estimate and its imprecision standard deviation |
| `epistemic_test(sample, dist)` | One-sample Kolmogorov–Smirnov or Cramér–von Mises test |
| `epistemic_test(sample, other=...)` | Two-sample Kolmogorov–Smirnov, Mann–Whitney or t test |
| `fit_epistemic(sample, family, B)` | Maximum-likelihood fit of a `scipy.stats` family, averaged over bootstrap samples |

## Reproducibility and performance

All random functions accept `seed` (an integer or a `numpy.random.Generator`), and the same seed always reproduces the same sample. Samples are stored as NumPy arrays [[Harris2020](references.md#harris2020)], so the cost grows linearly with $n$: on a standard CPU, generating $10^6$ matched LR numbers and their centroids takes about 0.3 s, and $10^5$ fuzzy-parameter numbers about 0.3 s.
