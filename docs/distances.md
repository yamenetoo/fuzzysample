# Distances between fuzzy numbers

`fuzzysample` implements crisp metrics, a signed distance used for ranking, and fuzzy-valued distances whose result is itself a fuzzy number. All functions compare A_i with B_i element-wise and accept samples of length one for broadcasting.

All distances are computed element-wise (A_i against B_i) and vectorised over the sample.
Crisp distances return an array; fuzzy distances return an `AlphaCutSample`.

| Function | Type | Definition | Reference |
|----------|------|------------|-----------|
| `bertoluzza(a, b, theta)` | crisp metric | [∫ (Δmid² + θ Δspr²) dα]^½ | [[Bertoluzza1995](references.md#bertoluzza1995)], [[Trutschnig2009](references.md#trutschnig2009)] |
| `rho2(a, b)` | crisp metric | `bertoluzza` with θ = 1 | [[DiamondKloeden1990](references.md#diamondkloeden1990)] |
| `hausdorff_sup(a, b)` | crisp metric | sup_α max(\|ΔA^L_α\|, \|ΔA^U_α\|) | [[PuriRalescu1986](references.md#puriralescu1986)] |
| `grzegorzewski(a, b, p, q)` | crisp metric | [(1−q)∫\|ΔA^L\|^p + q∫\|ΔA^U\|^p]^{1/p}, p ∈ [1, ∞] | [[Grzegorzewski1998](references.md#grzegorzewski1998)] |
| `signed_distance(a, b)` | signed, ranking | ½∫ (A^L + A^U − B^L − B^U) dα | [[YaoWu2000](references.md#yaowu2000)] |
| `hesamian(a, b)` | crisp metric | ∫₀¹ ∫ \|A_β − B_β\| f_α(β) dβ dα on α-values | [[Hesamian2020](references.md#hesamian2020)] |
| `hesamian_fuzzy(a, b)` | fuzzy distance | fuzzy version of the above; core = `hesamian` | [[Hesamian2020](references.md#hesamian2020)] |
| `fuzzy_absolute_error(a, b)` | fuzzy distance | \|A ⊖_G B\| | [[HesamianAkbari2018](references.md#hesamianakbari2018)] |

Here A_β denotes the *α-values* of A (`alpha_values`): A_β = A^L_{2β} for β ≤ ½ and
A^U_{2(1−β)} for β ≥ ½. The generalised difference `generalized_difference(a, b)` has
α-cuts [min f, max f] over β ∈ [α/2, 1 − α/2], where f(β) = A_β − B_β. Unlike the Hukuhara
and generalised Hukuhara differences, it exists for every pair of fuzzy numbers.

## Choosing a distance

- For **Fréchet-type statistics** (means, variances, regression by least squares), use `bertoluzza`: it is a Hilbert-space metric, and its parameter θ weights imprecision (spread) against location (mid) [[Trutschnig2009](references.md#trutschnig2009)].
- For **robust** procedures, use the L₁ member of `grzegorzewski` (p = 1) or `hesamian`. Both are robust with respect to the Hausdorff metric [[Hesamian2020](references.md#hesamian2020)].
- For **ranking**, use `signed_distance(a, 0)` [[YaoWu2000](references.md#yaowu2000)].
- To report a distance that keeps the **imprecision of the data**, use `hesamian_fuzzy` or `fuzzy_absolute_error` [[HesamianAkbari2018](references.md#hesamianakbari2018)].

## Example

```python
from scipy import stats
import fuzzysample as fs

A = fs.triangular(5.7, 7.0, 7.7)        # (7; 1.3, 0.7)_T
B = fs.triangular(2.6, 3.0, 3.2)        # (3; 0.4, 0.2)_T

fs.hesamian(A, B)                       # array([3.9667])
fs.signed_distance(A, B)                # array([3.9])
D = fs.hesamian_fuzzy(A, B)             # fuzzy distance; D.core == (3.9667, 3.9667)
E = fs.fuzzy_absolute_error(A, B)       # |A (-)_G B|;    E.support == (3.1, 4.5)

X = fs.matched(stats.norm(), 100, spread=0.3, seed=1)
M = fs.distance_matrix(X, metric="hesamian")   # 100 x 100
```


---

[Documentation home](index.md) · [User guide](user-guide.md) · [Distances](distances.md) · [Interval-valued fuzzy numbers](ivfn.md) · [Theory](theory.md) · [API reference](api.md) · [References](references.md)
