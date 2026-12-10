# fuzzysample

[![tests](https://github.com/yamenetoo/fuzzysample/actions/workflows/tests.yml/badge.svg)](https://github.com/yamenetoo/fuzzysample/actions/workflows/tests.yml)

Random samples of **fuzzy numbers from a given probability distribution**, plus
the arithmetic, metrics and statistics needed to work with them, in Python.

`fuzzysample` takes any `scipy.stats` distribution F (or any sampler, joint law
or copula) and returns `n` fuzzy numbers whose randomness is tied to F in a
precise, checkable way. Samples are stored as numpy arrays: a million fuzzy
numbers with their centroids take a fraction of a second.

```bash
pip install git+https://github.com/yamenetoo/fuzzysample   # or: pip install -e .
# extras: [plot] matplotlib, [pandas], [test], [all]
```

## What is in the package

| area | functions |
|---|---|
| generators | `epistemic`, `matched`, `fuzzy_parameter`, `piecewise`, `from_crisp`, `multivariate`, `regression` |
| spreads that depend on the value | `proportional(c)`, `conditional(fn)` |
| fuzzy numbers | `LRSample` (power shapes, closed forms), `AlphaCutSample` (PLFN), `triangular`, `trapezoidal` |
| characteristics | `centroid`, `expected_value`, `value`, `ambiguity`, `area`, `width`, `core`, `support`, `membership`, `contains`, `describe` |
| arithmetic | `+ - * /`, `apply`, `minimum`, `maximum` (element-wise, broadcasting) |
| metrics | `bertoluzza`, `rho2`, `hausdorff_sup`, `distance_matrix` |
| statistics | `mean`, `variance`, `median`, `epistemic_bootstrap`, `epistemic_estimate`, `epistemic_test`, `fit_epistemic` |
| exact theory | `theory.coverage_probability`, `theory.expected_membership`, `theory.endpoint_distribution` |
| checks and I/O | `ks_check`, `coverage`, `is_nested`, `save`, `load`, `to_dataframe`, `from_dataframe`, `concat` |

## Generators

| function | what follows F | result |
|---|---|---|
| `epistemic` | the hidden crisp value behind each observation (`sample.origin`) | `LRSample` |
| `matched` | a chosen characteristic (centroid, expected value, core or support midpoint, or your own) | `LRSample` |
| `fuzzy_parameter` | F with fuzzy parameters: X̃ = Q(U; Θ̃) by the extension principle | `AlphaCutSample` |
| `piecewise` | origin or a characteristic, with random piecewise-linear shapes | `AlphaCutSample` |
| `from_crisp` | your own data, fuzzified | either |
| `multivariate` | a joint law or copula of the underlying values | list of samples |
| `regression` | fuzzy responses with E[f(Ỹ) given x] = β₀ + xᵀβ | `LRSample` |

```python
import numpy as np
from scipy import stats
import fuzzysample as fs

F = stats.gamma(3, scale=2)

# 1. epistemic: crisp X ~ F measured with 5 % relative imprecision
s1 = fs.epistemic(F, 1000, spread=fs.proportional(0.05),
                  core_width=stats.uniform(0, 0.2), shift=stats.norm(0, 0.1), seed=1)

# 2. matched: the centroid of every fuzzy number is exactly a draw from F
s2 = fs.matched(F, 1000, characteristic="centroid",
                left_spread=stats.expon(scale=0.4), right_spread=stats.gamma(2),
                shape=stats.uniform(0.5, 2), seed=2)

# 3. fuzzy parameters (triangular shape, trapezoidal scale)
s3 = fs.fuzzy_parameter(stats.gamma, 1000, {"a": (2.5, 3, 3.5),
                                            "scale": (1.8, 1.9, 2.1, 2.3)}, seed=3)

# 4. random piecewise-linear numbers
s4 = fs.piecewise(F, 1000, knots=4, seed=4)

# your data, dependent data, regression data
s5 = fs.from_crisp([2.1, 3.4, 5.0], spread=0.3)
x, y = fs.multivariate(stats.multivariate_normal([0, 0], [[1, .8], [.8, 1]]), 500,
                       method="matched", spread=0.2, seed=5)
X = np.random.default_rng(6).normal(size=(500, 2))
yf = fs.regression(X, [2.0, -1.0], intercept=3.0, spread=fs.proportional(0.1), seed=7)
```

## Working with fuzzy samples

```python
fs.ks_check(s2, F, "centroid")          # Kolmogorov-Smirnov check of the claim
s3.alpha_cut(0.5)                        # (lower, upper) arrays
(s1 + fs.triangular(0, 1, 2)) * 2        # element-wise fuzzy arithmetic
s1.apply(np.log)                         # monotone functions by alpha-cuts
fs.bertoluzza(s1, s2, theta=1/3)         # metric between A_i and B_i
fs.mean(s1), fs.variance(s1)             # fuzzy mean, Frechet variance

fs.epistemic_estimate(s1, np.median, B=500)          # estimate + imprecision sd
fs.epistemic_test(s1, F, B=200)                      # p-values over bootstrap samples
fs.epistemic_test(s1, other=s4, test="ks")           # two-sample test
fs.fit_epistemic(s1, stats.gamma, B=100, floc=0)     # MLE from fuzzy data

fs.save(s1, "s1.npz"); s1 = fs.load("s1.npz")
s2.to_dataframe()                                    # needs pandas
s4.plot(range(10))                                   # needs matplotlib
```

## The theory in one paragraph each

Full statements and proofs: [docs/theory.md](docs/theory.md).

**Matched characteristics.** For a translation-equivariant characteristic f
(f(A + t) = f(A) + t), drawing a shape A₀ independently of C ~ F and setting
X̃ = A₀ + (C − f(A₀)) gives f(X̃) = C exactly, for any law of the shapes. This
also carries joint laws (copulas) and regression structure over to fuzzy data.

**Fuzzy-parameter quantile transform.** For X̃ = Q(U; Θ̃) with Q continuous in θ,
X̃ is a fuzzy number and its cuts are the images of the parameter boxes. When Q
is monotone in each parameter, the extremes sit at box corners
(`search="vertices"` is exact). When the direction of monotonicity does not
depend on u (location, scale, stochastically ordered shapes such as the gamma
shape), the endpoints of X̃_α follow F(θ_α^L) and F(θ_α^U) exactly, and

  P(x ∈ X̃_α) = F(x; θ_α^L) − F(x; θ_α^U),  E μ_X̃(x) = ∫₀¹ [F(x; θ_α^L) − F(x; θ_α^U)] dα.

The Weibull shape is a counterexample to the last condition;
`theory.extreme_parameters` detects such cases.

## Relation to existing software

* R: `FuzzySimRes` (Romaniuk, Grzegorzewski, Parchami) simulates epistemic
  fuzzy samples and the epistemic bootstrap; `FuzzyNumbers` handles fuzzy
  numbers; `genfrn` and `Sim.PLFN` generate triangular, trapezoidal and
  piecewise-linear numbers.
* Python: `pyofn` simulates ordered fuzzy random variables (normal and
  uniform laws); `axisfuzzy` and `mohupy` generate random q-rung orthopair
  membership degrees; `scikit-fuzzy`, `simpful`, `fuzzysets` and `fuzzytool`
  do fuzzy logic or fuzzy arithmetic but do not simulate fuzzy data from a
  distribution.

`fuzzysample` adds: any `scipy.stats` law or joint law, LR numbers with random
shapes, exact characteristic matching, value-dependent imprecision, the
fuzzy-parameter quantile transform with its exact laws, and the epistemic
bootstrap in Python.

## Tests

```bash
pip install -e ".[test]"
pytest
```

Every theorem in `docs/theory.md` has a numerical test in `tests/`.

## Citation

If you use the package, please cite:
M. Yamen AL-Mohamad (2026). *fuzzysample: random samples of fuzzy numbers from
a given probability distribution*. https://github.com/yamenetoo/fuzzysample

## Licence

MIT. Author: M. Yamen AL-Mohamad, Department of Statistics, University of Tabriz.
