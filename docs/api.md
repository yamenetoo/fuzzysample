# API reference

*Generated from the docstrings of fuzzysample 0.7.0 by `tools/gen_api.py`.*

Everything listed here is importable from the top-level package, e.g. `fuzzysample.hesamian`, except the arithmetic functions, which are used through the operators `+ - * /` or as `fuzzysample.arithmetic.<name>`.

**Contents:** [Fuzzy number containers](#fuzzy-number-containers) · [Generators](#generators) · [Arithmetic](#arithmetic) · [Distances and operations](#distances-and-operations) · [Statistics](#statistics) · [Interval-valued fuzzy numbers](#interval-valued-fuzzy-numbers) · [Intuitionistic fuzzy numbers](#intuitionistic-fuzzy-numbers) · [Fuzzy regression](#fuzzy-regression) · [Ranking](#ranking) · [Extension principle](#extension-principle) · [Fuzzy hypothesis testing](#fuzzy-hypothesis-testing) · [Process capability](#process-capability) · [Fuzzy ANOVA](#fuzzy-anova) · [Fuzzy quality control](#fuzzy-quality-control) · [Fuzzy density estimation](#fuzzy-density-estimation) · [Likelihood with fuzzy data](#likelihood-with-fuzzy-data) · [Exact theory](#exact-theory) · [Validation](#validation) · [References](#references)

## Fuzzy number containers

Module `fuzzysample.numbers`.

### `FuzzySample`

```python
class FuzzySample()
```

Common interface of a sample of ``n`` fuzzy numbers.

| Member | Description |
|---|---|
| `n` | Number of fuzzy numbers in the sample. |
| `alpha_cut` | Return ``(lower, upper)``: shape (n,) for a scalar alpha, (n, K) for K levels. |
| `shift` | Translate number i by t[i]. |
| `core` | 1-cuts ``(lower, upper)``: the set of points with membership one. |
| `support` | 0-cuts ``(lower, upper)``: the closure of the set of points with positive membership. |
| `area` | Area under the membership function (the number's 'cardinality'). |
| `expected_value` | Dubois-Prade expected value: integral over alpha of the cut midpoints. |
| `centroid` | Centre of gravity of the membership function (crisp numbers: their value). |
| `core_midpoint` | Midpoint of the core. |
| `support_midpoint` | Midpoint of the support. |
| `value` | Delgado-Vila-Voxman value: integral of alpha * (lower + upper) [[DelgadoVilaVoxman1998](references.md#delgadovilavoxman1998)]. |
| `ambiguity` | Delgado-Vila-Voxman ambiguity: integral of alpha * (upper - lower) [[DelgadoVilaVoxman1998](references.md#delgadovilavoxman1998)]. |
| `width` | Support length. |
| `alpha_cut_rows` | Alpha-cut of number i at its own level alpha[i]; returns (lower, upper) of shape (n,). |
| `contains` | True where x[i] lies in the alpha-cut of number i. |
| `describe` | Short numerical summary of the sample (a dict). |
| `apply` | Image of every number under a monotone function (extension principle) [[Zadeh1975](references.md#zadeh1975); [Nguyen1978](references.md#nguyen1978)]. |
| `characteristic` | Value of a crisp characteristic for every number. |
| `membership` | Membership degrees of number ``i`` at the points ``x``. |
| `to_alpha_cuts` | Convert to an :class:`AlphaCutSample` on the given levels. |
| `plot` | Plot membership functions of the selected numbers (needs matplotlib). |

### `LRSample`

```python
class LRSample(core_lower, core_upper, left_spread, right_spread, left_shape=1.0, right_shape=1.0, origin=None, target=None)
```

``n`` LR fuzzy numbers with power shapes [[DuboisPrade1978](references.md#duboisprade1978)].

Number i has core ``[core_lower[i], core_upper[i]]``, spreads
``left_spread[i], right_spread[i] >= 0`` and alpha-cuts::

    [core_lower - left_spread * (1 - a)**(1/left_shape),
     core_upper + right_spread * (1 - a)**(1/right_shape)]

Shape 1 is linear (triangular/trapezoidal); shape > 1 gives fuller,
shape < 1 thinner, membership functions.

| Member | Description |
|---|---|
| `n` | Number of fuzzy numbers in the sample. |
| `alpha_cut` | Return ``(lower, upper)``: shape (n,) for a scalar alpha, (n, K) for K levels. |
| `membership` | Membership degrees of number ``i`` at the points ``x``. |
| `shift` | Translate number i by t[i]. |
| `is_triangular` | True if every number is triangular or trapezoidal (both shape exponents equal to 1). |
| `to_dataframe` | Parameters as a pandas DataFrame (needs pandas). |

### `AlphaCutSample`

```python
class AlphaCutSample(alphas, lower, upper, origin=None, target=None, u=None, tol=1e-09)
```

``n`` fuzzy numbers given by alpha-cuts on common levels (PLFN) [[Coroianu2013](references.md#coroianu2013)].

``alphas`` must increase strictly from 0 to 1; ``lower`` and ``upper`` have
shape (n, K). Between levels the cuts are linearly interpolated, so the
numbers are piecewise-linear fuzzy numbers, and all integrals are exact
for that representation.

| Member | Description |
|---|---|
| `n` | Number of fuzzy numbers in the sample. |
| `alpha_cut` | Return ``(lower, upper)``: shape (n,) for a scalar alpha, (n, K) for K levels. |
| `shift` | Translate number i by t[i]. |
| `to_dataframe` | Alpha-cuts as a pandas DataFrame, columns ``lower_<alpha>``/``upper_<alpha>`` (needs pandas). |

### `triangular`

```python
function triangular(a, b, c)
```

Triangular fuzzy numbers (a, b, c) with a <= b <= c.

### `trapezoidal`

```python
function trapezoidal(a, b, c, d)
```

Trapezoidal fuzzy numbers (a, b, c, d) with a <= b <= c <= d.

### `concat`

```python
function concat(samples)
```

Join several samples into one (same class; alpha-cut samples need equal levels).

### `save`

```python
function save(sample, path)
```

Save a fuzzy, interval-valued or intuitionistic fuzzy sample to a compressed ``.npz`` file.

### `load`

```python
function load(path)
```

Load a sample written by :func:`save`.

## Generators

Module `fuzzysample.generators`.

### `epistemic`

```python
function epistemic(dist, n, spread=None, left_spread=None, right_spread=None, core_width=0.0, shift=None, shape=1.0, left_shape=None, right_shape=None, dist_params=None, seed=None)
```

Fuzzy perceptions of a crisp sample X_1..X_n ~ F [[Kwakernaak1978](references.md#kwakernaak1978); [CousoDubois2014](references.md#cousodubois2014)].

Each X_i (stored as ``sample.origin``) is observed as an LR fuzzy number
whose core has width ``core_width`` and is centred at ``X_i + eps_i``
(``eps_i`` drawn from ``shift``, default 0). Spreads are enlarged when
needed so that X_i always lies in the support.

Example
-------
>>> from scipy import stats
>>> s = epistemic(stats.norm(10, 2), 500, spread=stats.expon(scale=0.5), seed=1)

### `matched`

```python
function matched(dist, n, characteristic='centroid', spread=None, left_spread=None, right_spread=None, core_width=0.0, shape=1.0, left_shape=None, right_shape=None, dist_params=None, seed=None)
```

Fuzzy numbers whose ``characteristic`` is distributed exactly as F [[PuriRalescu1986](references.md#puriralescu1986)].

Shape and spreads are drawn first, independently of F; each number is then
translated so that its characteristic equals C_i ~ F. This works for any
translation-equivariant characteristic f (f(A + t) = f(A) + t): centroid,
expected value, core or support midpoint, or a user callable.

### `fuzzy_parameter`

```python
function fuzzy_parameter(family, n, params, alphas=21, search='vertices', grid=9, seed=None)
```

X~_i = Q(U_i; Theta~): the quantile function of F with fuzzy parameters [[Zadeh1975](references.md#zadeh1975); [Nguyen1978](references.md#nguyen1978)].

``family`` is a ``scipy.stats`` distribution (or its name, or any object
with a vectorised ``ppf``); ``params`` maps each parameter name (shape
names, ``loc``, ``scale``) to a crisp number, a triangular ``(a, b, c)`` or
trapezoidal ``(a, b, c, d)`` fuzzy number, or any fuzzy sample of length 1
(e.g. an LR number with curved shapes).

By the extension principle, the alpha-cut of X~_i is the range of
``Q(U_i; theta)`` over the alpha-cut box of the parameters. With
``search="vertices"`` only the box corners are evaluated: exact whenever Q
is monotone in each parameter (true for location, scale and most shape
parameters). ``search="grid"`` evaluates ``grid`` points per fuzzy
parameter for non-monotone cases.

If every fuzzy parameter has a one-point core, ``sample.origin`` holds
Q(U_i; theta_core): an exact sample from F(theta_core) lying in each core.

### `piecewise`

```python
function piecewise(dist, n, knots=4, increment=None, left_increment=None, right_increment=None, core_width=0.0, characteristic='origin', dist_params=None, seed=None)
```

Random piecewise-linear fuzzy numbers (PLFN) with ``knots`` + 1 alpha levels [[Coroianu2013](references.md#coroianu2013)].

Starting from the core, each lower (upper) alpha-cut endpoint moves left
(right) by an independent random ``increment``, so the shapes themselves
are random. With ``characteristic="origin"`` the core is centred at
X_i ~ F (epistemic reading); any other translation-equivariant
characteristic is matched to F exactly, as in :func:`matched`.

### `from_crisp`

```python
function from_crisp(x, method='epistemic', seed=None, **kwargs)
```

Fuzzify given crisp data ``x`` with :func:`epistemic` (x becomes the origin)
or :func:`matched` (x becomes the matched characteristic).

### `multivariate`

```python
function multivariate(dist, n, method='epistemic', seed=None, **kwargs)
```

Fuzzy samples whose underlying crisp vectors follow a joint law or copula [[Nelsen2006](references.md#nelsen2006)].

``dist`` is a frozen multivariate scipy distribution (e.g.
``multivariate_normal``) or a callable ``f(size, rng) -> (size, d)``; any
copula model can be passed this way. Each margin is fuzzified with
``method`` (epistemic, matched or piecewise) using ``kwargs``. Returns a
list of d samples, one per coordinate; dependence lives in the origins
(epistemic) or in the matched characteristics (matched).

### `regression`

```python
function regression(X, coef, intercept=0.0, noise=None, method='matched', seed=None, **kwargs)
```

Simulated data for fuzzy regression: crisp inputs, fuzzy responses.

y_i = intercept + X_i . coef + e_i with e_i drawn from ``noise`` (a frozen
distribution, default N(0, 1)); the response is fuzzified with ``method``
(matched: the chosen characteristic equals y_i; epistemic: y_i is the
hidden origin). Spreads may depend on y through :func:`proportional` or
:func:`conditional`. Returns the fuzzy response sample.

### `proportional`

```python
function proportional(c, noise=1.0)
```

Spread equal to ``c * |x| * noise`` (relative imprecision, like a measuring device).

### `conditional`

```python
function conditional(fn, noise=1.0)
```

Spread equal to ``fn(x) * noise`` for any non-negative function ``fn``.

## Arithmetic

Module `fuzzysample.arithmetic`.

### `add`

```python
function add(a, b)
```

A + B for fuzzy or crisp operands.

### `neg`

```python
function neg(a)
```

-A.

### `mul`

```python
function mul(a, b)
```

A * B. Crisp factors scale; fuzzy factors use the four endpoint products [[DuboisPrade1978](references.md#duboisprade1978)].

### `reciprocal`

```python
function reciprocal(a, levels=101)
```

1 / A; the support of every A_i must exclude 0.

### `div`

```python
function div(a, b)
```

A / B (the support of every B_i must exclude 0).

### `apply`

```python
function apply(a, func, increasing=True, levels=101)
```

f(A) for a continuous monotone f, applied cut by cut [[Nguyen1978](references.md#nguyen1978)].

For an increasing f the cut is [f(lower), f(upper)]; for a decreasing f
it is [f(upper), f(lower)].

### `minimum`

```python
function minimum(a, b)
```

Element-wise fuzzy minimum (cut-wise min of endpoints).

### `maximum`

```python
function maximum(a, b)
```

Element-wise fuzzy maximum (cut-wise max of endpoints).

## Distances and operations

Module `fuzzysample.distances`.

### `bertoluzza`

```python
function bertoluzza(a, b, theta=0.3333333333333333, levels=401)
```

Bertoluzza-type mid/spread distance d_theta (theta > 0) [[Bertoluzza1995](references.md#bertoluzza1995); [Trutschnig2009](references.md#trutschnig2009)].

### `rho2`

```python
function rho2(a, b, levels=401)
```

L2 metric between fuzzy numbers (d_theta with theta = 1) [[DiamondKloeden1990](references.md#diamondkloeden1990)].

### `hausdorff_sup`

```python
function hausdorff_sup(a, b, levels=401)
```

Supremum over alpha of the Hausdorff distance between the alpha-cuts [[PuriRalescu1986](references.md#puriralescu1986)].

### `grzegorzewski`

```python
function grzegorzewski(a, b, p=2.0, q=0.5, levels=401)
```

L_p distance D_{p,q} of Grzegorzewski (1998) on alpha-cut endpoints [[Grzegorzewski1998](references.md#grzegorzewski1998)].

D_{p,q}(A, B) = [ (1 - q) int |A^L - B^L|^p + q int |A^U - B^U|^p ]^(1/p),
1 <= p < inf, 0 <= q <= 1; p = inf gives
max((1 - q) sup |A^L - B^L|, q sup |A^U - B^U|).

### `signed_distance`

```python
function signed_distance(a, b, levels=401)
```

Signed distance of Yao & Wu (2000) [[YaoWu2000](references.md#yaowu2000)]: 1/2 int (A^L + A^U - B^L - B^U) d alpha.

Positive when A lies to the right of B; d(A, 0) ranks fuzzy numbers.

### `alpha_values`

```python
function alpha_values(a, betas=None)
```

alpha-values of a fuzzy number: one non-decreasing function on [0, 1] [[Hesamian2020](references.md#hesamian2020)].

A_beta = A^L_{2 beta} for beta <= 1/2 and A^U_{2(1 - beta)} for beta >= 1/2,
so A_0 and A_1 are the ends of the support and A_{1/2} the core.
Returns (betas, values) with values of shape (n, len(betas)).

### `hesamian`

```python
function hesamian(a, b, nodes=64)
```

Crisp distance d_a of Hesamian (2020), Theorem 1 [[Hesamian2020](references.md#hesamian2020)].

d_a(A, B) = int_0^1 g(alpha) d alpha,
g(alpha) = int_{alpha/2}^{1-alpha/2} |A_beta - B_beta| f_alpha(beta) d beta,
with f_alpha the triangular density on (alpha/2, 1/2, 1 - alpha/2).
Exchanging the integrals gives d_a = int_0^1 |A_beta - B_beta| w(beta) d beta
with w(beta) = -4 beta - 2 log(1 - 2 beta) for beta < 1/2 (symmetric above);
the log singularity is removed by beta = (1 - u^2)/2 and Gauss-Legendre.

### `hesamian_fuzzy`

```python
function hesamian_fuzzy(a, b, levels=101, grid=1601)
```

Fuzzy distance tilde d_a of Hesamian (2020), Lemma 2, as an AlphaCutSample [[Hesamian2020](references.md#hesamian2020)].

In alpha-values, (tilde d_a)_alpha is the average of g over [0, 2 alpha]
(alpha <= 1/2) or over [2 alpha - 1, 1] (alpha >= 1/2), so its core is the
crisp distance d_a and it reduces to |a - b| for crisp a, b. Nesting is
enforced by running minima/maxima when g is not monotone.

### `generalized_difference`

```python
function generalized_difference(a, b, levels=101, grid=1601)
```

Generalised difference A (-)_G B (Hesamian & Akbari 2018) as an AlphaCutSample
[[HesamianAkbari2018](references.md#hesamianakbari2018)]; compare the (generalised) Hukuhara difference [[Hukuhara1967](references.md#hukuhara1967); [Stefanini2010](references.md#stefanini2010)].

With f(beta) = A_beta - B_beta in alpha-values, the alpha-cut of A (-)_G B is
[min f, max f] over beta in [alpha/2, 1 - alpha/2]: the alpha-values are
inf_{beta in [alpha, 1-alpha]} f for alpha <= 1/2 and sup_{beta in [1-alpha, alpha]} f
above. Unlike the (generalised) Hukuhara difference it always exists;
A (-)_G A = 0, and A (-)_G B = A - b for crisp b.

### `fuzzy_abs`

```python
function fuzzy_abs(a, levels=101)
```

Absolute value |A| by alpha-cuts: |[l, u]| = [max(0, l, -u), max(|l|, |u|)] [[HesamianAkbari2018](references.md#hesamianakbari2018)].

### `fuzzy_absolute_error`

```python
function fuzzy_absolute_error(a, b, levels=101, grid=1601)
```

Fuzzy absolute error distance |A (-)_G B|, a fuzzy number [[HesamianAkbari2018](references.md#hesamianakbari2018)].

### `distance_matrix`

```python
function distance_matrix(a, b=None, metric='bertoluzza', **kwargs)
```

Matrix of distances between every A_i and every B_j (B defaults to A).

``metric`` is a name in ``METRICS`` or any function f(A, B) -> array.

## Statistics

Module `fuzzysample.statistics`.

### `mean`

```python
function mean(sample)
```

Fuzzy (Aumann) sample mean: the cut-wise average, a single fuzzy number [[PuriRalescu1986](references.md#puriralescu1986)].

### `variance`

```python
function variance(sample, theta=0.3333333333333333, ddof=1)
```

Frechet variance: average squared Bertoluzza distance to the fuzzy mean [[Frechet1948](references.md#frechet1948); [Korner1997](references.md#korner1997)].

### `median`

```python
function median(sample, levels=None)
```

Cut-wise median of the endpoints (a fuzzy number) [[Sinova2012](references.md#sinova2012)].

### `epistemic_bootstrap`

```python
function epistemic_bootstrap(sample, B=1, method='standard', resample=False, seed=None)
```

Crisp samples drawn from a fuzzy sample (shape (B, n)) [[GrzegorzewskiRomaniuk2022](references.md#grzegorzewskiromaniuk2022); [Efron1979](references.md#efron1979)].

For each number a level alpha ~ U(0, 1) is drawn, then a point uniformly
in that alpha-cut ("standard"). With ``method="antithetic"`` each draw x is
paired with its mirror lower + upper - x, halving Monte Carlo variance of
linear statistics; B must then be even. With ``resample=True`` the fuzzy
numbers are first resampled with replacement (Efron step), as in the
"resampling epistemic bootstrap".

### `epistemic_estimate`

```python
function epistemic_estimate(sample, statistic=<function mean at 0x7f154a3d1fb0>, B=500, method='standard', seed=None)
```

Point estimate (average over bootstrap crisp samples) and its spread [[GrzegorzewskiRomaniuk2022](references.md#grzegorzewskiromaniuk2022)].

Returns a dict with ``estimate``, ``sd`` (spread caused by imprecision)
and the ``replicates``.

### `epistemic_test`

```python
function epistemic_test(sample, dist=None, other=None, B=200, test='ks', seed=None)
```

Goodness-of-fit (one sample, ``dist``) or two-sample (``other``) test [[GrzegorzewskiRomaniuk2024](references.md#grzegorzewskiromaniuk2024)].

The test is run on B epistemic-bootstrap crisp samples; the result reports
the mean and median p-value and the range of p-values, i.e. how much the
decision depends on the imprecision of the data.

### `fit_epistemic`

```python
function fit_epistemic(sample, family, B=100, method='standard', seed=None, **fit_kwargs)
```

Fit a scipy.stats family by averaging MLE over epistemic bootstrap samples [[GrzegorzewskiRomaniuk2022](references.md#grzegorzewskiromaniuk2022)].

Returns a dict with the averaged parameters, their spread and replicates.

## Interval-valued fuzzy numbers

Module `fuzzysample.ivfn`.

### `IVFNSample`

```python
class IVFNSample(upper, lower=None, height=1.0, check=True, tol=1e-09)
```

``n`` interval-valued fuzzy numbers [lower, upper] with lower height ``height``
[[Gorzalczany1987](references.md#gorzalczany1987); [WangLi1998](references.md#wangli1998)].

| Member | Description |
|---|---|
| `n` | Number of IVFNs in the sample. |
| `is_valid` | True if every lower α-cut lies inside the upper α-cut (μ⁻ <= μ⁺). |
| `alpha_cut_upper` | α-cut of the upper membership function (the larger interval). |
| `alpha_cut_lower` | α-cut of the lower membership function; NaN where α > height. |
| `membership` | (μ⁻(x), μ⁺(x)) of number ``i`` at the points ``x``. |
| `centroid_upper` | Centroids of the upper membership functions. |
| `centroid_lower` | Centroids of the lower membership functions (unaffected by the height). |
| `centroid` | Midpoint of the lower and upper centroids (a common IVFN defuzzifier). |
| `fou_area` | Area of the footprint of uncertainty: ∫ (μ⁺ − μ⁻) dx [[Mendel2006](references.md#mendel2006)]. |
| `expected_interval` | (expected value of the lower function, expected value of the upper function). |
| `signed_value` | Signed distance from 0: mean of the Yao–Wu values of the two functions [[YaoWu2000](references.md#yaowu2000); [Torkian2014](references.md#torkian2014)]. |
| `describe` | Short numerical summary of the sample (a dict). |
| `apply` | Image of a monotone function, applied to both membership functions. |
| `plot` | Plot the FOU of the selected numbers (needs matplotlib). |

### `ivfn`

```python
function ivfn(upper, lower, height=1.0)
```

Single IVFN from (a, b, c) or (a, b, c, d) tuples for the upper and lower functions.

### `from_fuzzy`

```python
function from_fuzzy(sample, shrink=0.5, height=1.0, seed=None)
```

Turn a fuzzy sample into IVFNs by shrinking it towards its core.

The given numbers become the upper functions. The normalised lower function
of number i has cuts  core − λ_i (core − upper cut)  on each side, with
λ_i in (0, 1] given by ``shrink`` (number, array, frozen distribution or
callable); its height is ``height``. The result is always a valid IVFN with
the same core as the original number. For LR numbers this is exact
(spreads multiplied by λ_i).

### `interval_valued`

```python
function interval_valued(dist, n, method='matched', shrink=None, height=1.0, seed=None, **kwargs)
```

Random IVFNs whose upper membership functions come from a fuzzy generator.

``method`` is ``"epistemic"``, ``"matched"`` or ``"piecewise"`` (keyword
arguments are passed on), or a callable ``f(dist, n, seed=..., **kwargs)``.
The property guaranteed by that generator (crisp origin ~ F, or a matched
characteristic ~ F) holds for the upper functions; the lower functions are
obtained with :func:`from_fuzzy` and share the core. ``height`` may be a
number in (0, 1] or a distribution, from which one height is drawn.
``shrink`` defaults to Uniform(0.3, 0.9).

### `ivfn_distance`

```python
function ivfn_distance(a, b, metric='bertoluzza', weight=0.5, p=2.0, **kwargs)
```

Distance between IVFNs built from a fuzzy metric d:

D(Ã, B̃) = [ w d(Ã⁺, B̃⁺)^p + (1 − w) d(Ã⁻, B̃⁻)^p ]^(1/p) + (1 − w) |h_A − h_B|,

with the lower functions compared at the common height min(h_A, h_B).
Any name in ``distances.METRICS`` or a callable may be used for d; the
result is a metric whenever d is one.

### `ivfn_hausdorff`

```python
function ivfn_hausdorff(a, b)
```

max of the sup-Hausdorff distances of the upper and lower functions.

### `ivfn_signed_distance`

```python
function ivfn_signed_distance(a, b)
```

Signed distance: mean of the Yao–Wu signed distances of the two functions
[[YaoWu2000](references.md#yaowu2000); [Torkian2014](references.md#torkian2014)]. For the alpha-beta-value signed distances of
[[AkbariHesamian2018](references.md#akbarihesamian2018)] and the interval-valued fuzzy distance of [[HesamianAkbari2020](references.md#hesamianakbari2020)],
see those papers.

### `ivfn_mean`

```python
function ivfn_mean(sample)
```

Cut-wise (Aumann) mean of the lower and upper functions: one IVFN.

### `ivfn_variance`

```python
function ivfn_variance(sample, ddof=1, **kwargs)
```

Fréchet variance: average squared ``ivfn_distance`` to the IVFN mean.

## Intuitionistic fuzzy numbers

Module `fuzzysample.ifn`.

### `IFNSample`

```python
class IFNSample(mu, outer=None, w=1.0, u=0.0, check=True, tol=1e-09)
```

``n`` intuitionistic fuzzy numbers [[Atanassov1986](references.md#atanassov1986)].

Parameters
----------
mu : FuzzySample
    Normalised membership functions mu_0 (the core of the IFN).
outer : FuzzySample, optional
    Normal fuzzy numbers mu_1 with nu = 1 - (1 - u) mu_1; must contain ``mu``
    cut by cut. Defaults to ``mu`` (no hesitation apart from the heights).
w : float in (0, 1]
    Largest membership degree.
u : float in [0, 1)
    Smallest non-membership degree; w + u <= 1.

| Member | Description |
|---|---|
| `n` | Number of IFNs in the sample. |
| `is_valid` | True if mu_A + nu_A <= 1 everywhere (cuts of ``mu`` inside cuts of ``outer``). |
| `alpha_cut` | Cut {x: mu_A(x) >= alpha} for 0 <= alpha <= w (NaN above w). |
| `beta_cut` | Cut {x: nu_A(x) <= beta} for u <= beta <= 1 (NaN below u). |
| `membership` | mu_A(x) of number ``i``. |
| `nonmembership` | nu_A(x) of number ``i``. |
| `hesitation` | pi_A(x) = 1 - mu_A(x) - nu_A(x) of number ``i``. |
| `value_mu` | Value of the membership function, w * int alpha (L + U) [[Li2010](references.md#li2010)]. |
| `value_nu` | Value of the non-membership function, (1 - u) * int alpha (L' + U') [[Li2010](references.md#li2010)]. |
| `ambiguity_mu` | Ambiguity of the membership function, w * int alpha (U - L) [[Li2010](references.md#li2010)]. |
| `ambiguity_nu` | Ambiguity of the non-membership function, (1 - u) * int alpha (U' - L') [[Li2010](references.md#li2010)]. |
| `value` | Weighted value lam * V_mu + (1 - lam) * V_nu [[Li2010](references.md#li2010)]. |
| `ambiguity` | Weighted ambiguity lam * A_mu + (1 - lam) * A_nu [[Li2010](references.md#li2010)]. |
| `ratio_index` | Li's ratio ranking index V(lam) / (1 + A(lam)); larger means larger [[Li2010](references.md#li2010)]. |
| `centroid` | Mean of the centroids of mu_0 and mu_1 (a point summary). |
| `describe` | Summary of values, ambiguities and centroids. |
| `apply` | f(A) for a monotone function, applied to both components. |
| `to_ivfn` | The equivalent IVFN [mu_A, 1 - nu_A] (needs u = 0) [[DeschrijverKerre2003](references.md#deschrijverkerre2003)]. |
| `plot` | Plot mu_A (solid) and 1 - nu_A (dashed); the shaded band is the hesitation. |

### `tifn`

```python
function tifn(mu, outer, w=1.0, u=0.0)
```

Triangular (or trapezoidal) IFNs from vertex tuples [[Li2010](references.md#li2010)].

``tifn((a1, a2, a3), (a1p, a2, a3p), w, u)``; the entries may be arrays to build
a sample. Four-entry tuples give trapezoidal IFNs.

### `from_fuzzy`

```python
function from_fuzzy(sample, hesitation=0.5, w=1.0, u=0.0, seed=None)
```

IFNs whose membership is ``sample`` and whose 1 - nu widens it by 1 + ``hesitation``.

``hesitation`` >= 0 is a number, an array or a distribution (one draw per number):
the spreads of mu_1 are (1 + hesitation) times those of mu_0, around the same core.

### `from_ivfn`

```python
function from_ivfn(sample)
```

The IFN equivalent to an IVFN: mu = lower function, 1 - nu = upper [[DeschrijverKerre2003](references.md#deschrijverkerre2003)].

### `intuitionistic`

```python
function intuitionistic(dist, n, method='matched', hesitation=None, w=1.0, u=0.0, seed=None, **kwargs)
```

Random IFNs whose membership functions come from a fuzzy generator.

``method`` is ``"epistemic"``, ``"matched"`` or ``"piecewise"`` (keyword arguments
are passed on), or a callable ``f(dist, n, seed=..., **kwargs)``. The property
guaranteed by that generator (crisp origin ~ F, or a matched characteristic ~ F)
holds for the membership functions mu_0; the non-membership functions are
obtained with :func:`from_fuzzy`. ``hesitation`` defaults to Uniform(0.2, 1.0).

### `ifn_distance`

```python
function ifn_distance(a, b, metric='bertoluzza', p=2.0, **kwargs)
```

Distance between IFNs [[SzmidtKacprzyk2000](references.md#szmidtkacprzyk2000); [Grzegorzewski2004](references.md#grzegorzewski2004)].

d = ( (d(mu_0^A, mu_0^B)^p + d(mu_1^A, mu_1^B)^p) / 2 )^(1/p) + |w_A - w_B| + |u_A - u_B|,

with ``metric`` any name in ``fuzzysample.distances.METRICS`` or a callable. It is
a metric on IFNs and reduces to the chosen fuzzy-number metric when both IFNs
are ordinary fuzzy numbers (mu_0 = mu_1, w = 1, u = 0).

### `ifn_ranking_index`

```python
function ifn_ranking_index(sample, method='ratio', lam=0.5)
```

Ranking index of IFNs: ``"ratio"`` (V/(1+A)) or ``"value"`` (V) of [[Li2010](references.md#li2010)].

### `ifn_rank`

```python
function ifn_rank(sample, method='ratio', lam=0.5, descending=False)
```

Ranks 1..n of the IFNs by :func:`ifn_ranking_index` (ties averaged).

### `ifn_mean`

```python
function ifn_mean(sample)
```

Component-wise Aumann-type mean (one IFN).

### `ifn_variance`

```python
function ifn_variance(sample, ddof=1, **kwargs)
```

Frechet variance in :func:`ifn_distance`.

## Fuzzy regression

Module `fuzzysample.models`.

### `PossibilisticRegression`

```python
class PossibilisticRegression(h=0.0, fit_intercept=True)
```

Tanaka's possibilistic linear regression [[TanakaUejimaAsai1982](references.md#tanakauejimaasai1982)].

Parameters
----------
h : float in [0, 1)
    Degree of fit: the h-level set of every prediction must contain the
    h-level set of the observed response. Larger h gives wider coefficients.
fit_intercept : bool

Attributes after fitting: ``center_`` (a), ``spread_`` (c), both of length
p (+1 with intercept), and ``vagueness_`` = sum_i |x_i|'c, the minimised
total spread.

| Member | Description |
|---|---|
| `fit` |  |
| `predict` | Predicted fuzzy responses: symmetric triangular (x'a; \|x\|'c). |
| `summary` | Fitted fuzzy coefficients as text. |

### `FuzzyLeastSquares`

```python
class FuzzyLeastSquares(spreads='linear', fit_intercept=True)
```

Fuzzy least squares in Diamond's metric [[Diamond1988](references.md#diamond1988); [DUrsoGastaldi2000](references.md#dursogastaldi2000)].

Parameters
----------
spreads : {"linear", "dlr"}
    ``"linear"``: m = x'b, l = x'g_l, r = x'g_r (closed form, three OLS fits).
    ``"dlr"``: doubly linear model, l = d_l + e_l m and r = d_r + e_r m
    with m = x'b, fitted jointly by nonlinear least squares.
fit_intercept : bool

Predicted spreads that come out negative are set to 0 (with a warning).
Attributes: ``coef_`` (centre model), ``left_coef_``/``right_coef_``
(``"linear"``) or ``left_coef_ = (d_l, e_l)``/``right_coef_`` (``"dlr"``),
and ``rss_``, the residual sum of squared Diamond distances.

| Member | Description |
|---|---|
| `fit` |  |
| `predict` | Predicted triangular fuzzy responses (m; l, r). |
| `summary` | Fitted centre and spread models as text. |

### `FuzzyQuantileRegression`

```python
class FuzzyQuantileRegression(tau=0.5, alphas=11, fit_intercept=True)
```

Alpha-cut-wise linear quantile regression of a fuzzy response [[KoenkerBassett1978](references.md#koenkerbassett1978)].

Parameters
----------
tau : float in (0, 1)
    Quantile level (0.5 gives a fuzzy median regression, robust to outliers).
alphas : int or array
    Alpha levels at which the cut ends are modelled (default 11 levels).
fit_intercept : bool

Attributes: ``lower_coef_`` and ``upper_coef_``, arrays of shape
(len(alphas), p), one quantile-regression fit per cut end and level.

| Member | Description |
|---|---|
| `fit` |  |
| `predict` | Predicted tau-quantile fuzzy responses as an AlphaCutSample (nested by construction). |
| `summary` | Coefficients of the cut ends at alpha = 0 and alpha = 1. |

## Ranking

Module `fuzzysample.ranking`.

### `ranking_index`

```python
function ranking_index(sample, method='yager', **kwargs)
```

Ranking index of every number in ``sample`` (larger index = larger number).

``method`` is a name in :data:`METHODS` (see the module docstring) or a
callable ``f(sample) -> array``. Extra keywords: ``lam`` for
``"liou_wang"``, ``p`` for ``"abbasbandy_asady"``, ``k`` for ``"chen"``.
[[Yager1981](references.md#yager1981); [Cheng1998](references.md#cheng1998); [LiouWang1992](references.md#liouwang1992); [AbbasbandyAsady2006](references.md#abbasbandyasady2006); [Chen1985](references.md#chen1985)]

### `rank`

```python
function rank(sample, method='yager', descending=False, **kwargs)
```

Ranks 1..n of the numbers (ties get the average rank); ``descending`` puts the largest first.

### `argsort`

```python
function argsort(sample, method='yager', descending=False, **kwargs)
```

Indices that sort the sample by the chosen ranking index.

### `sort`

```python
function sort(sample, method='yager', descending=False, **kwargs)
```

The sample reordered by the chosen ranking index.

### `compare`

```python
function compare(a, b, method='yager', tol=1e-12, **kwargs)
```

Element-wise comparison: +1 where A > B, -1 where A < B, 0 for ties.

For ``"chen"`` the reference set x_min, x_max is taken over A and B together.

### `possibility`

```python
function possibility(a, b, levels=401)
```

Possibility degree Pos(A >= B) = sup{alpha : A^U_alpha >= B^L_alpha} [[DuboisPrade1983](references.md#duboisprade1983)].

Equals 1 when the core of A is not to the left of the core of B. The
necessity of strict dominance is ``1 - possibility(b, a)``.

### `preference_matrix`

```python
function preference_matrix(sample, levels=401)
```

Matrix P with P[i, j] = Pos(A_i >= A_j) for every pair in the sample [[DuboisPrade1983](references.md#duboisprade1983)].

## Extension principle

Module `fuzzysample.extension`.

### `extend`

```python
function extend(func, *operands, levels=51, monotone=None, grid=7, polish=None)
```

Apply a crisp function to fuzzy (or crisp) operands by the extension principle.

Parameters
----------
func : callable
    Function of ``len(operands)`` real arguments; it must broadcast over arrays.
*operands : FuzzySample or array_like
    Fuzzy samples (of length n, or 1 to broadcast) and crisp scalars or arrays.
levels : int or array_like
    Number of equally spaced alpha levels in [0, 1], or the levels themselves.
monotone : sequence of {+1, -1}, optional
    Direction in which ``func`` moves with each argument; exact and fast when known.
grid : int
    Grid points per argument for the general (non-monotone) search.
polish : bool, optional
    Refine the grid extremes with L-BFGS-B. Defaults to True when there are at
    most 600 (number, level) boxes, False above (the grid alone is then used).

Returns
-------
AlphaCutSample
    The fuzzy values ``func(A_i, B_i, ...)``, i = 1..n, with nested alpha-cuts.

Examples
--------
>>> import fuzzysample as fs
>>> A, B = fs.triangular(1, 2, 3), fs.triangular(-1, 0, 1)
>>> C = fs.extend(lambda a, b: a * a + b, A, B)   # [[ParchamiCalculator2019](references.md#parchamicalculator2019)]

### `interval_range`

```python
function interval_range(func, lows, highs, monotone=None, grid=7, polish=True)
```

Range ``[min, max]`` of ``func`` over boxes ``prod [lows[j], highs[j]]``.

``lows`` and ``highs`` are sequences (one per argument) of equal-shape arrays;
``func`` must accept and broadcast arrays. Returns ``(lower, upper)`` arrays.

## Fuzzy hypothesis testing

Module `fuzzysample.testing`.

### `fuzzy_p_value`

```python
function fuzzy_p_value(p_value, t, h0b, sig=0.05, levels=51, monotone=None, grid=9)
```

Fuzzy p-value of a test with fuzzy data and / or fuzzy hypotheses.

Parameters
----------
p_value : callable
    ``p_value(t, theta0)``: the classical p-value for observed statistic ``t``
    and null boundary ``theta0`` (vectorised).
t : FuzzySample or float
    Observed test statistic, crisp or fuzzy (fuzzy data) [[Parchami2012](references.md#parchami2012)].
h0b : FuzzySample or float
    Boundary of the null hypothesis, crisp or fuzzy (fuzzy hypothesis) [[Parchami2010](references.md#parchami2010)].
sig : FuzzySample or float
    Significance level, crisp or fuzzy.
monotone : (int, int), optional
    Directions of ``p_value`` in ``t`` and ``theta0`` if known (exact cuts).

Returns
-------
FuzzyTestResult

Examples
--------
Lamp lifetimes, sigma = 120, n = 36 [[ParchamiPackages2017](references.md#parchamipackages2017)]:

>>> import fuzzysample as fs
>>> from scipy.stats import norm
>>> t = fs.triangular(1315, 1327, 1342); h0 = fs.triangular(1275, 1300, 1325)
>>> pv = lambda t, m: norm.sf((t - m) / (120 / 6))
>>> res = fs.fuzzy_p_value(pv, t, h0, sig=fs.triangular(0, 0.05, 0.1))

### `normal_mean_test`

```python
function normal_mean_test(t, h0b, sd, n, alternative='two-sided', sig=0.05, known_sd=True, levels=51)
```

Fuzzy p-value test for a normal mean [[Parchami2010](references.md#parchami2010); [Parchami2012](references.md#parchami2012); [ParchamiPackages2017](references.md#parchamipackages2017)].

``t`` is the (crisp or fuzzy) observed sample mean, ``h0b`` the (crisp or fuzzy)
boundary ``mu0`` of H0, ``sd`` the standard deviation (known, or the sample
standard deviation when ``known_sd=False``, giving a t-test with n - 1 df).
``alternative`` is ``"greater"`` (H1: mu > mu0), ``"less"`` or ``"two-sided"``.

### `poisson_test`

```python
function poisson_test(t, h0b, n=1, alternative='greater', sig=0.05, levels=51)
```

Fuzzy p-value test for a Poisson mean with a fuzzy boundary [[ParchamiPackages2017](references.md#parchamipackages2017)].

``t`` is the observed total count over ``n`` units (crisp, or fuzzy for vague
counts) and ``h0b`` the boundary ``lambda0`` per unit. The p-value of
H1: lambda > lambda0 is ``P(T >= t)`` with ``T ~ Poisson(n * lambda0)``.
Fuzzy counts are handled through the continuous extension
``P(T >= t) = Gamma-cdf(n lambda0; shape=t)`` (the regularised incomplete gamma).

### `compare_fuzzy`

```python
function compare_fuzzy(p, sig, levels=51)
```

Degrees ``D(P > S)`` and ``D(S > P)`` of a fuzzy p-value against a significance level.

``p`` and ``sig`` are single fuzzy numbers or crisp values. Returns
``(delta_ps, delta_sp, degree_p_greater)`` [[Parchami2012](references.md#parchami2012); [ParchamiPackages2017](references.md#parchamipackages2017)].

### `weighted_p_value_test`

```python
function weighted_p_value_test(h0, h1, cdf, bounds, alternative='greater', boundary0=None, boundary1=None, points=4001)
```

Test fuzzy hypotheses with crisp data by weighted p-values [[ParchamiTaheri2016](references.md#parchamitaheri2016)].

Parameters
----------
h0, h1 : callable
    Membership functions of the null and alternative hypotheses on the parameter.
cdf : callable
    ``cdf(theta)`` = ``P_theta(T <= t_obs)`` for the observed statistic (vectorised).
bounds : (float, float)
    Parameter range carrying the hypotheses' boundaries.
alternative : {"greater", "less", "two-sided"}
    Rejection region of H0 against H1: ``T >= t`` (greater), ``T <= t`` (less) or
    both tails. The test of H1 against H0 uses the reversed one-sided region.
boundary0, boundary1 : callable, optional
    Boundaries to use instead of those derived from ``h0`` and ``h1``.

### `weighted_normal_mean_test`

```python
function weighted_normal_mean_test(xbar, h0, h1, sd, n, bounds, alternative='greater', **kwargs)
```

Weighted p-value test for a normal mean with known ``sd`` [[ParchamiTaheri2016](references.md#parchamitaheri2016)].

### `FuzzyTestResult`

```python
class FuzzyTestResult(p_value: 'FuzzySample', significance: 'object', delta_ps: 'float', delta_sp: 'float', degree_h0: 'float', degree_h1: 'float') -> None
```

Outcome of a fuzzy p-value test.

| Member | Description |
|---|---|
| `decision` | ``"H0"`` or ``"H1"``: the hypothesis accepted. |
| `degree` | Acceptance degree of the accepted hypothesis. |
| `core` | Core (1-cut) of the fuzzy p-value. |
| `support` | Support (0-cut) of the fuzzy p-value. |

### `WeightedTestResult`

```python
class WeightedTestResult(p01: 'float', p10: 'float') -> None
```

Outcome of the weighted p-value test [[ParchamiTaheri2016](references.md#parchamitaheri2016)].

| Member | Description |
|---|---|
| `decision` |  |
| `confidence` |  |

## Process capability

Module `fuzzysample.capability`.

### `capability_indices`

```python
function capability_indices(mean, sd, lsl, usl, target=None, indices=('cp', 'cpu', 'cpl', 'cpk', 'cpm', 'cpmk'), levels=51)
```

Capability indices with fuzzy (or crisp) inputs [[Parchami2005](references.md#parchami2005); [ParchamiNewGen2010](references.md#parchaminewgen2010)].

``mean``, ``sd``, ``lsl``, ``usl`` and ``target`` may each be a crisp value or a
single fuzzy number (for example fuzzy specification limits given by experts,
or a fuzzy process mean). ``target`` defaults to the midpoint ``(lsl + usl) / 2``
of the cores. Returns a dict ``{index: fuzzy number}``; with all inputs crisp the
values are the classical indices [[Kane1986](references.md#kane1986); [Chan1988](references.md#chan1988)].

### `fuzzy_estimate`

```python
function fuzzy_estimate(x, index='cp', lsl=None, usl=None, target=None, alpha0=0.01, levels=51)
```

Buckley-type fuzzy estimator of a capability index from crisp data [[Parchami2007](references.md#parchami2007)].

``index`` is one of ``"cp"``, ``"cpk"``, ``"cpm"``, ``"mean"``, ``"variance"``.
The cut at membership 0 is the ``(1 - alpha0)`` confidence interval and the cut at
membership 1 is the degenerate "0 % interval": the point estimate for the mean and
Cpk, and the median-unbiased value (e.g. ``Cp_hat sqrt(chi2_{0.5, n-1} / (n - 1))``)
for the chi-square based Cp, Cpm and variance [[Buckley2006](references.md#buckley2006)]. Intervals: Cp exact (chi-square),
Cpk Bissell's normal approximation [[Bissell1990](references.md#bissell1990)], Cpm Boyles' chi-square
approximation [[Boyles1991](references.md#boyles1991); [Ramezani2011](references.md#ramezani2011)], mean Student t, variance chi-square.

### `buckley_estimator`

```python
function buckley_estimator(ci, alpha0=0.01, levels=51)
```

Stack confidence intervals into a fuzzy estimator [[Buckley2006](references.md#buckley2006)].

``ci(alpha)`` must return the ``(1 - alpha)`` confidence interval ``(lo, up)``
for ``alpha`` in ``[alpha0, 1]`` (at ``alpha = 1`` a degenerate interval). The
membership level ``a`` in [0, 1] is mapped to ``alpha = alpha0 + a (1 - alpha0)``.

### `capability_test`

```python
function capability_test(x, lsl, usl, c0, sig=0.05, levels=51)
```

Test ``H0: Cp <= c0`` against ``H1: Cp > c0`` by a fuzzy p-value [[ParchamiTesting2009](references.md#parchamitesting2009)].

``c0`` (the capability boundary, e.g. "about 1.33"), ``lsl`` and ``usl`` may be
crisp or fuzzy. With ``C = (usl - lsl) / (6 s)`` the p-value at ``c0`` is
``P(chi2_{n-1} <= (n - 1) c0^2 / C^2)``; it is extended to fuzzy inputs and
compared with ``sig`` as in :func:`fuzzysample.testing.fuzzy_p_value`.

## Fuzzy ANOVA

Module `fuzzysample.anova`.

### `fuzzy_anova`

```python
function fuzzy_anova(groups, spreads=None, shape='triangular', m=1.0)
```

One-way ANOVA for symmetric fuzzy observations [[ParchamiANOVA2017](references.md#parchamianova2017)].

Parameters
----------
groups : list
    One entry per group: an :class:`LRSample` of symmetric triangular numbers, or an
    array of centres (with the matching spreads in ``spreads``).
spreads : list of array_like, optional
    Spreads per group when ``groups`` holds centres (default: zero, i.e. crisp data).
shape : {"triangular", "normal"}
    Symmetric triangular ``T(y, s)`` or normal ``N(y, s)`` fuzzy numbers.
m : float
    Exponent of the weight ``g(alpha) = (m + 1) / 2 alpha^m`` in the distance.

### `fuzzy_anova_cuts`

```python
function fuzzy_anova_cuts(groups, sig=0.05, levels=51)
```

Cut-wise one-way ANOVA with a fuzzy p-value (see the module notes).

``groups`` is a list of fuzzy samples (any representation). For every alpha the
classical ANOVA p-value is computed on the lower ends and on the upper ends of
the alpha-cuts; the fuzzy p-value's alpha-cut is the range of these p-values over
all levels at or above alpha. Returns a :class:`FuzzyTestResult`.

### `AnovaResult`

```python
class AnovaResult(sst: 'float', sstr: 'float', sse: 'float', df_treatment: 'int', df_error: 'int', f: 'float', p_value: 'float') -> None
```

ANOVA table of :func:`fuzzy_anova`.

| Member | Description |
|---|---|
| `mstr` |  |
| `mse` |  |
| `decision` | ``"H0"`` (equal means) or ``"H1"`` at level ``sig``. |
| `table` | The ANOVA table as a dict of rows. |

## Fuzzy quality control

Module `fuzzysample.quality`.

### `quality_degree`

```python
function quality_degree(x, lsl, target, usl)
```

Degree of belonging of measurements ``x`` to the fuzzy quality ``Tr(lsl, target, usl)``.

### `quality_charts`

```python
function quality_charts(x, lsl, target, usl, method='beta-mle', p=0.0027, bandwidth=None)
```

X-bar and R charts for triangular fuzzy quality [[ParchamiCharts2024](references.md#parchamicharts2024); [Ghaderi2025](references.md#ghaderi2025)].

Parameters
----------
x : array_like, shape (m, n)
    ``m`` subgroups of ``n`` crisp measurements (one subgroup per row).
lsl, target, usl : float
    The triangular fuzzy quality ``Tr(lsl, target, usl)``.
method : {"beta-mle", "beta-mom", "empirical", "kde"}
    How the distribution of the charted statistics is estimated.
p : float
    False-alarm rate; the limits are the ``p/2``, ``1/2`` and ``1 - p/2`` quantiles.

### `fit_beta`

```python
function fit_beta(v, method='mle')
```

Fit a beta distribution to values in (0, 1); returns ``(a, b)`` [[Ghaderi2025](references.md#ghaderi2025)].

``method="mom"`` uses ``a = m (m (1 - m) / s^2 - 1)``, ``b = (1 - m)(m (1 - m) / s^2 - 1)``
with the sample mean ``m`` and variance ``s^2`` (n - 1); ``"mle"`` maximises the beta
log-likelihood starting from the moment estimates.

### `QualityChart`

```python
class QualityChart(degrees: 'np.ndarray', means: 'np.ndarray', ranges: 'np.ndarray', xbar: 'ChartLimits', r: 'ChartLimits', method: 'str', extra: 'dict' = <factory>) -> None
```

X-bar and R charts of the degrees of conformity to a fuzzy quality.

| Member | Description |
|---|---|
| `signals` | Indices of subgroups out of control on the X-bar and on the R chart. |
| `plot` |  |

## Fuzzy density estimation

Module `fuzzysample.density`.

### `FuzzyKDE`

```python
class FuzzyKDE(sample, bandwidth=None, levels=201)
```

Kernel-inspired density estimate from a fuzzy sample [[Khalilpoor2025](references.md#khalilpoor2025)].

Parameters
----------
sample : FuzzySample
    Fuzzy observations (each with positive area, unless ``bandwidth`` is given).
bandwidth : float, optional
    Standard deviation of an extra Gaussian kernel convolved with every
    normalised membership function (default: none).
levels : int
    Alpha levels used to integrate over the cuts.

| Member | Description |
|---|---|
| `pdf` | Estimated density at ``t``. |
| `cdf` | Estimated distribution function at ``t``. |
| `ppf` | Quantiles of the estimated distribution (numerical inversion). |
| `mean` | Mean of the estimated density: the average centroid of the observations. |
| `sample_values` | Draw crisp values from the estimated density. |

### `FuzzyCopulaDensity`

```python
class FuzzyCopulaDensity(x, y, family='auto', levels=201)
```

Bivariate density from fuzzy pairs via a copula [[Khalilpoor2026](references.md#khalilpoor2026)].

Parameters
----------
x, y : FuzzySample
    Paired fuzzy observations of the two variables.
family : {"auto", "fgm", "amh", "gaussian"}
    Copula family; ``"auto"`` applies the paper's rule on ``theta``.

| Member | Description |
|---|---|
| `copula_density` |  |
| `copula_cdf` |  |
| `pdf` | Joint density ``c(F_X(x), F_Y(y)) f_X(x) f_Y(y)``. |
| `cdf` | Joint distribution function ``C(F_X(x), F_Y(y))``. |

## Likelihood with fuzzy data

Module `fuzzysample.likelihood`.

### `fuzzy_event_probability`

```python
function fuzzy_event_probability(dist, event, levels=101)
```

Zadeh probability ``int mu dF`` of each fuzzy number in ``event`` under ``dist``.

``dist`` is a frozen ``scipy.stats`` distribution [[Zadeh1968](references.md#zadeh1968)].

### `fuzzy_loglik`

```python
function fuzzy_loglik(dist, sample, levels=101)
```

Log-likelihood of a fuzzy sample under a frozen distribution [[Denoeux2011](references.md#denoeux2011)].

Observations with zero spread (crisp values) contribute ``log f(x)``.

### `fuzzy_mle`

```python
function fuzzy_mle(family, sample, x0=None, levels=101, positive=None)
```

Maximum likelihood estimate of a ``scipy.stats`` family from fuzzy data [[Denoeux2011](references.md#denoeux2011)].

``family`` is an unfrozen continuous distribution (e.g. ``scipy.stats.norm``).
``x0`` are starting parameters in scipy order (shapes, loc, scale); by default
the family's MLE fitted to the centroids. ``positive`` flags parameters that must
stay positive (default: shapes and scale). Returns ``(params, loglik)``.

### `fuzzy_em_normal`

```python
function fuzzy_em_normal(sample, mean=None, sd=None, tol=1e-09, max_iter=1000, levels=101)
```

EM algorithm for a normal sample observed as fuzzy numbers [[ParchamiEM2019](references.md#parchamiem2019); [Denoeux2011](references.md#denoeux2011)].

Returns an :class:`EMResult` with the estimates and the log-likelihood path.

## Exact theory

Module `fuzzysample.theory`.

### `extreme_parameters`

```python
function extreme_parameters(family, params, alphas, check=(0.05, 0.5, 0.95))
```

Corners theta^L(alpha), theta^U(alpha) of the parameter cuts.

Returns two dicts mapping parameter names to arrays over ``alphas``.
Raises ValueError when the minimising corner changes with u, i.e. when the
exact results above do not apply.

### `coverage_probability`

```python
function coverage_probability(x, alpha, family, params)
```

P(x in X~_alpha) = F(x; theta^L) - F(x; theta^U) for scalar alpha, array x.

### `expected_membership`

```python
function expected_membership(x, family, params, levels=201)
```

E[mu_X~(x)]: the mean membership function of X~ = Q(U; Theta~) (docs/theory.md, Theorem 4).

### `endpoint_distribution`

```python
function endpoint_distribution(family, params, alpha, side='lower')
```

Frozen scipy distribution of the lower or upper endpoint of X~_alpha.

## Validation

Module `fuzzysample.validate`.

### `is_nested`

```python
function is_nested(sample, alphas=101, tol=1e-09)
```

True if every number's alpha-cuts shrink as alpha grows and the core is non-empty.

### `coverage`

```python
function coverage(sample)
```

Share of origins lying in the support and in the core of their fuzzy number.

### `ks_check`

```python
function ks_check(sample, dist, characteristic='centroid', dist_params=None)
```

Kolmogorov-Smirnov test of a characteristic of the sample against F.

``dist`` is a frozen scipy distribution or a name with ``dist_params``.

## References

Module `fuzzysample.references`.

### `cite`

```python
function cite(key=None)
```

Full reference for ``key`` (see ``REFERENCES``), or the package citation if None.
