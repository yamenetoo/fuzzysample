# Interval-valued fuzzy numbers

Support for interval-valued fuzzy numbers (IVFNs) [[Gorzalczany1987](references.md#gorzalczany1987); [WangLi1998](references.md#wangli1998)]: containers, random generation, arithmetic, distances and statistics.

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
  <img src="../examples/ivfn_demo.png" alt="Simulated interval-valued fuzzy numbers" width="85%">
</p>

The definitions and proofs behind these functions are given in [Theory](theory.md#7-interval-valued-fuzzy-numbers).


---

[Documentation home](index.md) · [User guide](user-guide.md) · [Distances](distances.md) · [Interval-valued fuzzy numbers](ivfn.md) · [Theory](theory.md) · [API reference](api.md) · [References](references.md)
