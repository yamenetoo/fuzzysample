# Fuzzy statistics and fuzzy quality

This page covers the methods added in version 0.7.0. They come from the work of Abbas Parchami and his co-authors on fuzzy hypothesis testing, process capability, analysis of variance, fuzzy quality control, density estimation and likelihood inference with fuzzy data. Each function cites its source in its docstring, and the [API reference](api.md) lists every argument.

| Module | Functions | Sources |
|---|---|---|
| `extension` | `extend` | [[ParchamiCalculator2019](references.md#parchamicalculator2019)], [[ParchamiPackages2017](references.md#parchamipackages2017)] |
| `testing` | `fuzzy_p_value`, `normal_mean_test`, `poisson_test`, `compare_fuzzy`, `weighted_p_value_test`, `weighted_normal_mean_test` | [[Parchami2010](references.md#parchami2010)], [[Parchami2012](references.md#parchami2012)], [[ParchamiTaheri2016](references.md#parchamitaheri2016)] |
| `capability` | `capability_indices`, `fuzzy_estimate`, `buckley_estimator`, `capability_test` | [[Parchami2005](references.md#parchami2005)], [[Parchami2007](references.md#parchami2007)], [[ParchamiTesting2009](references.md#parchamitesting2009)], [[ParchamiNewGen2010](references.md#parchaminewgen2010)] |
| `anova` | `fuzzy_anova`, `fuzzy_anova_cuts` | [[ParchamiANOVA2017](references.md#parchamianova2017)] |
| `quality` | `quality_degree`, `quality_charts`, `fit_beta` | [[ParchamiCharts2024](references.md#parchamicharts2024)], [[Ghaderi2025](references.md#ghaderi2025)] |
| `density` | `FuzzyKDE`, `FuzzyCopulaDensity` | [[Khalilpoor2025](references.md#khalilpoor2025)], [[Khalilpoor2026](references.md#khalilpoor2026)] |
| `likelihood` | `fuzzy_mle`, `fuzzy_em_normal`, `fuzzy_loglik`, `fuzzy_event_probability` | [[ParchamiEM2019](references.md#parchamiem2019)], [[Denoeux2011](references.md#denoeux2011)] |

```python
import numpy as np
from scipy import stats
import fuzzysample as fs
```

## Extension principle calculator

`fs.extend(f, A, B, ...)` applies any continuous function to fuzzy arguments. The $\alpha$-cut of the result is the range of $f$ over the box $A_\alpha \times B_\alpha \times \cdots$ [[Zadeh1975](references.md#zadeh1975)]. If $f$ is monotone in each argument, pass `monotone=(+1, -1, ...)` to get exact cuts quickly. Otherwise the range is found on a grid that includes every vertex, and the grid extremes are then refined with an optimiser.

```python
A, B = fs.triangular(1, 2, 3), fs.triangular(-1, 0, 1)
C = fs.extend(lambda a, b: a**2 + b, A, B)
C.alpha_cut([0, 0.5, 1])     # lower [0, 1.75, 4], upper [10, 6.75, 4]
```

## Testing hypotheses with a fuzzy p-value

Let $p(t, \theta_0)$ be a classical p-value. When the observed statistic $\tilde t$ is fuzzy (fuzzy data), or the boundary $\tilde\theta_0$ of $H_0$ is fuzzy (fuzzy hypotheses), or both, the p-value is extended to a fuzzy number $\tilde p$ [[Parchami2010](references.md#parchami2010); [Parchami2012](references.md#parchami2012)]. Write $[P_L, P_U]$ and $[S_L, S_U]$ for the $\alpha$-cuts of $\tilde p$ and of the significance level $\tilde\delta$. The two are compared through

$$\Delta_{PS} = \int_0^1 \big[(P_U - S_L)^+ + (P_L - S_U)^+\big]\,d\alpha, \qquad \Delta_{SP} = \int_0^1 \big[(S_U - P_L)^+ + (S_L - P_U)^+\big]\,d\alpha .$$

$H_0$ is accepted with degree $D(P > S) = \Delta_{PS}/(\Delta_{PS} + \Delta_{SP})$ when this degree is at least $1/2$; otherwise $H_1$ is accepted with degree $1 - D(P > S)$. This is the rule of the R packages `FPV` and `Fuzzy.p.value` [[ParchamiPackages2017](references.md#parchamipackages2017)]. When everything is crisp, the classical test is recovered.

```python
t  = fs.triangular(1315, 1327, 1342)     # fuzzy observed mean (lamp lifetimes)
h0 = fs.triangular(1275, 1300, 1325)     # H0: mu is "about 1300"
res = fs.normal_mean_test(t, h0, sd=120, n=36, alternative="greater",
                          sig=fs.triangular(0, 0.05, 0.1))
res            # accept H0 with degree 0.8540; p-value core 0.0885, support (0.0004, 0.6915)
```

`fs.fuzzy_p_value(p_value, t, h0b, sig)` accepts any p-value function. `fs.poisson_test` covers Poisson means.

## Fuzzy hypotheses by weighted p-values

For $H_0: \theta \text{ is } H_0(\theta)$ against $H_1: \theta \text{ is } H_1(\theta)$ with crisp data, each hypothesis's boundary is normalised into a weight function, and the classical p-value is averaged over it [[ParchamiTaheri2016](references.md#parchamitaheri2016)]. This gives $p_{01}$ ($H_0$ against $H_1$) and $p_{10}$ ($H_1$ against $H_0$, with the rejection region reversed). $H_1$ is accepted with confidence factor $p_{10}/(p_{01}+p_{10})$ if $p_{01} < p_{10}$; otherwise $H_0$ is accepted with confidence factor $p_{01}/(p_{01}+p_{10})$.

```python
from fuzzysample.testing import smaller, bigger
fs.weighted_normal_mean_test(1.80, smaller(0.2, 3), bigger(0.2, 3), sd=0.479, n=25,
                             bounds=(-1, 4))
# p01=0.1849, p10=0.3278; accept H1 with confidence factor 0.6394
```

The test suite reproduces all four numerical examples of the paper.

## Process capability

**Fuzzy specification limits.** Experts often give the limits as "about 7" and "about 13". The indices $C_p, C_{pu}, C_{pl}, C_{pk}, C_{pm}, C_{pmk}$ then become fuzzy numbers [[Parchami2005](references.md#parchami2005); [ParchamiNewGen2010](references.md#parchaminewgen2010)]:

```python
rng = np.random.default_rng(1); x = rng.normal(10, 0.5, 50)
lsl, usl = fs.triangular(6.5, 7, 7.5), fs.triangular(12.5, 13, 13.5)
ci = fs.capability_indices(x.mean(), x.std(ddof=1), lsl, usl, target=10)
ci["cp"].support, ci["cp"].core      # (1.8725, 2.6215), 2.2470
```

**Fuzzy estimators.** `fs.fuzzy_estimate(x, index, lsl, usl)` stacks the $(1-\alpha)$ confidence intervals for $\alpha_0 \le \alpha \le 1$ into a fuzzy estimator [[Buckley2006](references.md#buckley2006); [Parchami2007](references.md#parchami2007)]. The available indices are `"cp"` (exact $\chi^2$), `"cpk"` (Bissell), `"cpm"` (Boyles, [[Ramezani2011](references.md#ramezani2011)]), `"mean"` and `"variance"`.

**Testing capability.** `fs.capability_test(x, lsl, usl, c0)` tests $H_0: C_p \le \tilde c_0$ against $H_1: C_p > \tilde c_0$ by a fuzzy p-value [[ParchamiTesting2009](references.md#parchamitesting2009)]. Any of $\tilde c_0$, LSL and USL may be fuzzy.

## Analysis of variance with fuzzy observations

The observations are symmetric triangular numbers $T(y, s)$ or symmetric normal fuzzy numbers $N(y, s)$. With the distance $d^2(A,B) = \int_0^1 g(\alpha)\{[a_1-b_1]^2 + [a_2-b_2]^2\}\,d\alpha$ and $g(\alpha) = \tfrac{m+1}{2}\alpha^m$, every sum of squares splits into the part of the centres and the part of the spreads [[ParchamiANOVA2017](references.md#parchamianova2017)]:

$$SS = SS_y + c\,SS_s,\qquad c = \frac{2}{(m+2)(m+3)}\ \text{(triangular)},\quad c = \frac{1}{m+1}\ \text{(normal)} .$$

$F = MSTR/MSE$ is referred to $F(r-1, n_t-r)$. With zero spreads this is exactly the classical one-way ANOVA.

```python
y = [rng.normal(m, 1, 6) for m in (0, 0.5, 2)]
r = fs.fuzzy_anova(y, spreads=[np.abs(v) / 10 for v in y])
r.f, r.p_value, r.decision()          # 9.338, 0.0023, 'H1'
```

`fs.fuzzy_anova_cuts(groups)` is an alternative that works with fuzzy samples of any shape. It runs the classical ANOVA on the ends of every $\alpha$-cut and collects the p-values into a fuzzy p-value.

## Control charts for fuzzy quality

A **fuzzy quality** $\mathrm{Tr}(LSL, T, USL)$ replaces the crisp tolerance interval [[ParchamiQuality2016](references.md#parchamiquality2016)]. Each measurement $x$ is converted into its degree of belonging $Q(x) \in [0, 1]$. The mean and the range of the degrees in each subgroup are then charted with percentile limits: $\mathrm{LCL} = F^{-1}(p/2)$, $\mathrm{CL} = F^{-1}(1/2)$ and $\mathrm{UCL} = F^{-1}(1-p/2)$, with $p = 0.0027$ [[ParchamiCharts2024](references.md#parchamicharts2024); [Ghaderi2025](references.md#ghaderi2025)]. The method $F$ can be:

| `method` | $F$ |
|---|---|
| `"beta-mle"`, `"beta-mom"` | beta distribution fitted by maximum likelihood or by moments [[Ghaderi2025](references.md#ghaderi2025)] |
| `"empirical"` | empirical distribution (data-based percentiles) |
| `"kde"` | kernel density estimate with a triangular kernel (density-based percentiles) |

```python
x = rng.normal(1.5, 0.12, (25, 5))                 # 25 subgroups of 5 pistons
c = fs.quality_charts(x, lsl=1, target=1.5, usl=2, method="beta-mle")
c.xbar, c.r, c.signals()
c.plot()
```

The test suite checks the beta limits against Table 4 of [[Ghaderi2025](references.md#ghaderi2025)].

## Density estimation from fuzzy data

Each fuzzy observation's membership function, divided by its area, serves as a kernel [[Khalilpoor2025](references.md#khalilpoor2025)]:

$$\hat f(t) = \frac1n\sum_{i=1}^n \frac{\mu_{\tilde x_i}(t)}{\int \mu_{\tilde x_i}}, \qquad \hat F(t) = \frac1n\sum_{i=1}^n \frac{\int_{-\infty}^t \mu_{\tilde x_i}}{\int \mu_{\tilde x_i}} .$$

```python
S = fs.epistemic(stats.norm(5, 2), 200, spread=1.0, seed=3)
k = fs.FuzzyKDE(S)
k.pdf([3, 5, 7]), k.cdf(5), k.ppf([0.05, 0.95]), k.sample_values(1000)
```

`fs.FuzzyCopulaDensity(x, y)` models a bivariate density from paired fuzzy data [[Khalilpoor2026](references.md#khalilpoor2026)]. The margins are `FuzzyKDE` estimates. The dependence $\hat\theta$ is the mean of the correlations of the core midpoints, of the support lower ends and of the support upper ends. The copula family follows the paper's rule: FGM below 0.15, Ali–Mikhail–Haq up to 0.33, Gaussian above.

## Likelihood and the EM algorithm

A fuzzy observation has Zadeh probability $P(\tilde x) = \int \mu(x) f(x;\theta)\,dx = \int_0^1 P_\theta(\tilde x^L_\alpha \le X \le \tilde x^U_\alpha)\,d\alpha$ [[Zadeh1968](references.md#zadeh1968)]. `fs.fuzzy_mle(family, sample)` maximises the resulting likelihood for any `scipy.stats` family [[Denoeux2011](references.md#denoeux2011)]. `fs.fuzzy_em_normal(sample)` runs the EM algorithm for the normal model [[ParchamiEM2019](references.md#parchamiem2019); [ParchamiEM2023](references.md#parchamiem2023)]. Both return the same estimate:

```python
em = fs.fuzzy_em_normal(S)
em.mean, em.sd, em.iterations           # 5.0966, 2.0194, 8
fs.fuzzy_mle(stats.norm, S)             # ([5.0966, 2.0194], loglik -428.35)
```

---

[Documentation home](index.md) · [User guide](user-guide.md) · [API reference](api.md) · [References](references.md)
