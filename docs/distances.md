# Distances between fuzzy numbers

`fuzzysample` implements crisp metrics, a signed distance used for ranking, and fuzzy-valued distances whose result is itself a fuzzy number. All functions compare $A_i$ with $B_i$ element-wise, are vectorised over the sample and accept samples of length one for broadcasting. Crisp distances return an array; fuzzy distances return an `AlphaCutSample`.

| Function | Type | Definition | Reference |
|----------|------|------------|-----------|
| `bertoluzza(a, b, theta)` | crisp metric | $\left[\int_0^1 (\Delta\mathrm{mid}_\alpha^2 + \theta\,\Delta\mathrm{spr}_\alpha^2)\,d\alpha\right]^{1/2}$ | [[Bertoluzza1995](references.md#bertoluzza1995)], [[Trutschnig2009](references.md#trutschnig2009)] |
| `rho2(a, b)` | crisp metric | `bertoluzza` with $\theta = 1$ | [[DiamondKloeden1990](references.md#diamondkloeden1990)] |
| `hausdorff_sup(a, b)` | crisp metric | $\sup_\alpha \max(\lvert\Delta A^L_\alpha\rvert, \lvert\Delta A^U_\alpha\rvert)$ | [[PuriRalescu1986](references.md#puriralescu1986)] |
| `grzegorzewski(a, b, p, q)` | crisp metric | $\left[(1-q)\int\lvert\Delta A^L_\alpha\rvert^p d\alpha + q\int\lvert\Delta A^U_\alpha\rvert^p d\alpha\right]^{1/p}$, $p \in [1, \infty]$ | [[Grzegorzewski1998](references.md#grzegorzewski1998)] |
| `signed_distance(a, b)` | signed, ranking | $\frac12\int_0^1 (A^L_\alpha + A^U_\alpha - B^L_\alpha - B^U_\alpha)\,d\alpha$ | [[YaoWu2000](references.md#yaowu2000)] |
| `hesamian(a, b)` | crisp metric | $\int_0^1\!\int_0^1 \lvert A_\beta - B_\beta\rvert\, f_\alpha(\beta)\,d\beta\,d\alpha$ on $\alpha$-values | [[Hesamian2020](references.md#hesamian2020)] |
| `hesamian_fuzzy(a, b)` | fuzzy distance | fuzzy version of the above; core = `hesamian` | [[Hesamian2020](references.md#hesamian2020)] |
| `fuzzy_absolute_error(a, b)` | fuzzy distance | $\lvert A \ominus_G B\rvert$ | [[HesamianAkbari2018](references.md#hesamianakbari2018)] |

Here $A_\beta$ denotes the *$\alpha$-values* of $A$ (`alpha_values`):

$$
A_\beta = \begin{cases} A^L_{2\beta}, & \beta \le \tfrac12,\\[2pt] A^U_{2(1-\beta)}, & \beta \ge \tfrac12. \end{cases}
$$

The generalised difference `generalized_difference(a, b)` has $\alpha$-cuts $[\min f,\ \max f]$ over $\beta \in [\alpha/2,\ 1 - \alpha/2]$, where $f(\beta) = A_\beta - B_\beta$. Unlike the Hukuhara and generalised Hukuhara differences, it exists for every pair of fuzzy numbers.

## Choosing a distance

- For **Fréchet-type statistics** (means, variances, regression by least squares), use `bertoluzza`: it is a Hilbert-space metric, and its parameter $\theta$ weights imprecision (spread) against location (mid) [[Trutschnig2009](references.md#trutschnig2009)].
- For **robust** procedures, use the $L_1$ member of `grzegorzewski` ($p = 1$) or `hesamian`. Both are robust with respect to the Hausdorff metric [[Hesamian2020](references.md#hesamian2020)].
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
