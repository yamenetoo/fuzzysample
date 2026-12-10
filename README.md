# fuzzysample

Random samples of **fuzzy numbers from a given probability distribution**, in Python.

`fuzzysample` takes any `scipy.stats` distribution F (or any sampler) and returns
`n` fuzzy numbers whose randomness is tied to F in a precise, checkable way.
Samples are stored as numpy arrays, so millions of fuzzy numbers are cheap.

```bash
pip install -e .          # from this folder; extras: [plot], [pandas], [test]
```

## Four generators

| function | what follows F | result |
|---|---|---|
| `epistemic` | the hidden crisp value behind each fuzzy observation (`sample.origin`) | `LRSample` |
| `matched` | a chosen characteristic of each fuzzy number: centroid, expected value, core or support midpoint, or your own | `LRSample` |
| `fuzzy_parameter` | F with fuzzy parameters: X̃ = Q(U; Θ̃) by the extension principle | `AlphaCutSample` |
| `piecewise` | origin or a characteristic, with random piecewise-linear shapes | `AlphaCutSample` |

```python
from scipy import stats
import fuzzysample as fs

F = stats.weibull_min(c=2, scale=3)

# 1. epistemic: crisp X ~ F observed imprecisely; X always lies in the support
s1 = fs.epistemic(F, 1000, spread=stats.expon(scale=0.5),
                  core_width=stats.uniform(0, 0.3), shift=stats.norm(0, 0.2), seed=1)

# 2. matched: the centroid of every fuzzy number is exactly a draw from F
s2 = fs.matched(F, 1000, characteristic="centroid",
                left_spread=stats.expon(scale=0.4), right_spread=stats.gamma(2),
                shape=stats.uniform(0.5, 2), seed=2)

# 3. fuzzy parameters: triangular c and trapezoidal scale
s3 = fs.fuzzy_parameter(stats.weibull_min, 1000,
                        {"c": (1.6, 2, 2.5), "scale": (2.7, 2.9, 3.1, 3.4)}, seed=3)

# 4. random piecewise-linear fuzzy numbers (5 alpha levels)
s4 = fs.piecewise(F, 1000, knots=4, seed=4)

fs.ks_check(s2, F, "centroid")     # Kolmogorov-Smirnov test of the claim
fs.coverage(s1)                    # share of origins in support / core
s3.alpha_cut(0.5)                  # (lower, upper) arrays
s2.to_dataframe()                  # needs pandas
s4.plot(range(10))                 # needs matplotlib
```

Spreads, core widths, shift and shape exponents each accept a number, a frozen
`scipy.stats` distribution, a callable `f(size, rng)`, or `None`; left and right
sides can be set separately (`left_spread=`, `right_shape=`, ...).

## Fuzzy-number containers

* `LRSample`: LR numbers with power shapes `L(t) = 1 − t^p`. `p = 1` gives
  triangular / trapezoidal numbers, `p > 1` fuller and `p < 1` thinner shapes.
  Area, expected value and centroid are computed in closed form.
* `AlphaCutSample`: alpha-cuts on a common grid, linearly interpolated
  (piecewise-linear fuzzy numbers); integrals are exact for this representation.
* `triangular(a, b, c)` and `trapezoidal(a, b, c, d)` build LR samples directly.

## The results the generators rest on

**Matched characteristics.** Let f be translation-equivariant, f(A + t) = f(A) + t
(centroid, Dubois–Prade expected value, core and support midpoints). Draw a
"shape" A₀ (spreads, core width, shape exponents) independently of C ~ F, and set
X̃ = A₀ + (C − f(A₀)). Then f(X̃) = C exactly, so f(X̃) ~ F, whatever the shape
law. `matched` checks equivariance numerically and refuses other characteristics.

**Fuzzy-parameter quantile transform.** Let U ~ U(0,1) and let Θ̃ be a vector of
fuzzy numbers. Define X̃ by the extension principle applied to θ ↦ Q(U; θ).
If Q(u; θ) is continuous and monotone in each parameter, then

* X̃_α = [min, max] of Q(U; θ) over the corners of the box Θ̃_α, so the cuts are
  nested and X̃ is a fuzzy number;
* when the direction of monotonicity does not depend on u (location, scale and
  stochastically ordered shape parameters), each endpoint of X̃_α is Q(U; θ*)
  for a fixed corner θ*, so it has the crisp law F(θ*); e.g. for a positive
  scale parameter with cut [s_α^L, s_α^U] the lower endpoint follows F(s_α^L)
  exactly;
* if Θ̃ has a one-point core θ₀, the core of X̃ is {Q(U; θ₀)}, an exact draw
  from F(θ₀) (`sample.origin`).

For non-monotone parameterisations use `search="grid"`.

## Relation to existing software

* R: `FuzzySimRes` (Romaniuk, Grzegorzewski, Parchami) simulates epistemic
  fuzzy samples and the epistemic bootstrap; `genfrn` and `Sim.PLFN` generate
  triangular, trapezoidal and piecewise-linear numbers.
* Python: `pyofn` simulates ordered fuzzy random variables (normal and uniform
  laws); `axisfuzzy` and `mohupy` generate random q-rung orthopair membership
  degrees for decision making. General fuzzy-number libraries (`scikit-fuzzy`,
  `simpful`, `fuzzysets`, `fuzzytool`) do not simulate fuzzy data from a
  distribution.

`fuzzysample` adds: any `scipy.stats` law, LR numbers with random shapes,
exact characteristic matching, and the fuzzy-parameter quantile transform.

## Tests

```bash
pip install -e .[test]
pytest
```

## Licence

MIT. Author: M. Yamen AL-Mohamad, Department of Statistics, University of Tabriz.
