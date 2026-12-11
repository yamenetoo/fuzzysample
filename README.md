<div align="center">

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/yamenetoo/fuzzysample/main/docs/logo/logo-dark.svg">
  <img src="https://raw.githubusercontent.com/yamenetoo/fuzzysample/main/docs/logo/logo-light.svg" alt="fuzzysample" width="520">
</picture>

**Random fuzzy numbers from a given probability distribution: simulation, arithmetic and inference in Python**

[![Tests](https://github.com/yamenetoo/fuzzysample/actions/workflows/tests.yml/badge.svg)](https://github.com/yamenetoo/fuzzysample/actions/workflows/tests.yml)
[![Python](https://img.shields.io/badge/python-3.10%20%7C%203.12%20%7C%203.13-blue.svg)](https://github.com/yamenetoo/fuzzysample/blob/main/pyproject.toml)
[![PyPI](https://img.shields.io/pypi/v/fuzzysample.svg)](https://pypi.org/project/fuzzysample/)
[![Docs](https://img.shields.io/badge/docs-online-2EC4B6.svg)](https://yamenetoo.github.io/fuzzysample)
[![Version](https://img.shields.io/badge/version-0.6.2-orange.svg)](https://github.com/yamenetoo/fuzzysample/blob/main/CHANGELOG.md)
[![License: MIT](https://img.shields.io/badge/license-MIT-green.svg)](https://github.com/yamenetoo/fuzzysample/blob/main/LICENSE)

[Documentation](https://yamenetoo.github.io/fuzzysample) ·
[User guide](https://yamenetoo.github.io/fuzzysample/user-guide/) ·
[Regression](https://yamenetoo.github.io/fuzzysample/regression/) ·
[Ranking](https://yamenetoo.github.io/fuzzysample/ranking/) ·
[API reference](https://yamenetoo.github.io/fuzzysample/api/) ·
[Changelog](https://github.com/yamenetoo/fuzzysample/blob/main/CHANGELOG.md)

</div>

---

Simulation studies in fuzzy statistics need data whose generating mechanism is known.
`fuzzysample` produces samples of fuzzy numbers whose randomness is tied to a probability
distribution $F$ in an exact, stated and testable way, and provides the operations needed to
analyse them: fuzzy arithmetic, metrics, and statistical inference for imprecise data.

<p align="center">
  <img src="https://raw.githubusercontent.com/yamenetoo/fuzzysample/main/examples/demo.png" alt="Fuzzy samples generated from a gamma distribution" width="80%">
</p>

## Features

- **Exact data-generating mechanisms.** Four generators link fuzzy data to $F$: the crisp value behind each imprecise observation follows $F$ (epistemic); a chosen characteristic such as the centroid follows $F$ exactly (matched); $F$ has fuzzy parameters propagated by the extension principle; or the shapes are random piecewise-linear. Each guarantee is proved in the [theory note](https://yamenetoo.github.io/fuzzysample/theory/) and covered by a test.
- **Any distribution.** Every continuous `scipy.stats` family, joint distributions and copulas, value-dependent imprecision, and fuzzy regression designs.
- **Fuzzy, interval-valued and intuitionistic fuzzy numbers.** LR numbers with closed-form characteristics, piecewise-linear numbers, [interval-valued fuzzy numbers](https://yamenetoo.github.io/fuzzysample/ivfn/) and [intuitionistic fuzzy numbers](https://yamenetoo.github.io/fuzzysample/ifn/), with element-wise arithmetic.
- **Distances.** Bertoluzza, $L_2$, Hausdorff, Grzegorzewski $D_{p,q}$, the Yao–Wu signed distance, and the crisp and fuzzy-valued distances of Hesamian and Hesamian & Akbari ([overview](https://yamenetoo.github.io/fuzzysample/distances/)).
- **Fuzzy regression.** Tanaka's possibilistic model, least squares in Diamond's metric (linear and doubly linear spreads), and alpha-cut quantile regression, with one `fit`/`predict`/`score` interface ([guide](https://yamenetoo.github.io/fuzzysample/regression/)).
- **Ranking.** Yager, centroid, Cheng, Liou–Wang, Abbasbandy–Asady and Chen indices, sorting, and Dubois–Prade possibility degrees ([guide](https://yamenetoo.github.io/fuzzysample/ranking/)).
- **Fuzzy statistics and fuzzy quality (methods of A. Parchami and co-authors).** An extension-principle calculator; fuzzy p-values for fuzzy data and fuzzy hypotheses and weighted p-value tests; fuzzy capability indices, Buckley-type fuzzy estimators and capability tests; fuzzy ANOVA; percentile-based control charts for fuzzy quality; the membership-kernel density estimator and its copula extension; and fuzzy maximum likelihood with the EM algorithm ([guide](https://yamenetoo.github.io/fuzzysample/parchami/)).
- **Inference.** Aumann mean, Fréchet variance, median, and the epistemic bootstrap with estimation, goodness-of-fit and two-sample tests, and maximum-likelihood fitting.
- **Fast and traceable.** Samples are NumPy arrays ($10^6$ fuzzy numbers in about 0.3 s), and every method cites its source in its docstring.

## Installation

```bash
pip install fuzzysample                                    # from PyPI
pip install "fuzzysample[all]"                             # with matplotlib and pandas extras
pip install git+https://github.com/yamenetoo/fuzzysample   # development version
```

Requires Python 3.10 or later, NumPy 1.22 or later and SciPy 1.8 or later.

## Example

```python
import numpy as np
from scipy import stats
import fuzzysample as fs

F = stats.gamma(a=3, scale=2)

# 10 000 asymmetric triangular fuzzy numbers whose centroids are an exact sample from F
X = fs.matched(F, 10_000, characteristic="centroid",
               left_spread=stats.expon(scale=0.5), right_spread=stats.expon(scale=1.0),
               seed=42)
fs.ks_check(X, F).pvalue                    # 0.503: the stated property holds

# Imprecise measurements (10 % relative error) of a crisp sample from F
Y = fs.epistemic(F, 200, spread=fs.proportional(0.10), seed=1)

fs.epistemic_estimate(Y, np.mean, B=500, seed=2)["estimate"]    # 5.806 (true mean 6)
fs.epistemic_test(Y, F, B=200, seed=3)["pvalue_range"]          # (0.104, 0.546)
fs.hesamian(X[:3], Y[:3])                   # distances between fuzzy observations
```

The [user guide](https://yamenetoo.github.io/fuzzysample/user-guide/) covers each generator, arithmetic, distances,
interval-valued data and inference in detail.

### Fuzzy statistics and fuzzy quality

```python
# Fuzzy p-value: fuzzy observed mean, fuzzy hypothesis "mu is about 1300", fuzzy level
res = fs.normal_mean_test(fs.triangular(1315, 1327, 1342), fs.triangular(1275, 1300, 1325),
                          sd=120, n=36, alternative="greater", sig=fs.triangular(0, 0.05, 0.1))
res.decision, res.degree                    # ('H0', 0.854)

# Extension principle: any function of fuzzy arguments
fs.extend(lambda a, b: a**2 + b, fs.triangular(1, 2, 3), fs.triangular(-1, 0, 1))

# Fuzzy capability indices with fuzzy specification limits "about 7" and "about 13"
x = stats.norm(10, 0.5).rvs(50, random_state=1)
ci = fs.capability_indices(x.mean(), x.std(ddof=1), fs.triangular(6.5, 7, 7.5),
                           fs.triangular(12.5, 13, 13.5), target=10)

# Control charts for fuzzy quality Tr(1, 1.5, 2), beta percentile limits
chart = fs.quality_charts(stats.norm(1.5, 0.12).rvs((25, 5), random_state=2),
                          lsl=1, target=1.5, usl=2, method="beta-mle")

# Density estimation and maximum likelihood from fuzzy data
fs.FuzzyKDE(Y).pdf([4, 6, 8])
fs.fuzzy_em_normal(Y).mean
```

These methods follow the work of A. Parchami and co-authors; see the
[fuzzy statistics guide](https://yamenetoo.github.io/fuzzysample/parchami/).

## Related software

In R, [FuzzySimRes](https://CRAN.R-project.org/package=FuzzySimRes) provides epistemic fuzzy
simulation and the epistemic bootstrap, and `FuzzyNumbers`, `genfrn` and `Sim.PLFN` provide
fuzzy-number arithmetic and random triangular, trapezoidal and piecewise-linear numbers. Python
libraries such as `scikit-fuzzy` and `simpful` focus on fuzzy logic and control. `fuzzysample`
adds distribution-based simulation with exact guarantees, together with the statistical
methods above, to the Python ecosystem. See [References](https://yamenetoo.github.io/fuzzysample/references/#related-software)
for a detailed comparison.

## Citation

If you use `fuzzysample` in published work, please cite the package and the original works
behind the methods you use (listed in [docs/references.md](https://yamenetoo.github.io/fuzzysample/references/) and returned by
`fuzzysample.cite(key)`). GitHub's *Cite this repository* button provides the entry below in
several formats.

```bibtex
@software{almohamad_fuzzysample,
  author  = {AL-Mohamad, M. Yamen and Parchami, Abbas},
  title   = {fuzzysample: Random fuzzy numbers from a given probability distribution},
  year    = {2026},
  version = {0.7.0},
  url     = {https://github.com/yamenetoo/fuzzysample}
}
```

## Contributing

Bug reports and pull requests are welcome; see [CONTRIBUTING.md](https://github.com/yamenetoo/fuzzysample/blob/main/CONTRIBUTING.md). Please
open an [issue](https://github.com/yamenetoo/fuzzysample/issues) to discuss larger changes
first.

## License

`fuzzysample` is released under the [MIT License](https://github.com/yamenetoo/fuzzysample/blob/main/LICENSE).

Developed by M. Yamen AL-Mohamad, Department of Statistics, University of Tabriz
([ORCID 0009-0009-1665-7203](https://orcid.org/0009-0009-1665-7203)), and Abbas Parchami,
Department of Statistics, Shahid Bahonar University of Kerman.
