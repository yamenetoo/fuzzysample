"""Statistics of fuzzy samples.

* Ontic view (a fuzzy number is the observed object): Aumann-type mean,
  Frechet variance with respect to a Bertoluzza metric, fuzzy sample median of
  cut endpoints.
* Epistemic view (a fuzzy number is an imprecise perception of a crisp value):
  the epistemic bootstrap of Grzegorzewski & Romaniuk, which turns the fuzzy
  sample into many crisp samples, and estimates and tests built on it.

References
----------
[PuriRalescu1986] Puri, M. L., & Ralescu, D. A. (1986). Fuzzy random variables. Journal
    of Mathematical Analysis and Applications, 114(2), 409-422.
[Frechet1948] Frechet, M. (1948). Les elements aleatoires de nature quelconque dans un
    espace distancie. Annales de l'Institut Henri Poincare, 10(4), 215-310.
[Korner1997] Korner, R. (1997). On the variance of fuzzy random variables. Fuzzy Sets
    and Systems, 92(1), 83-93.
[Sinova2012] Sinova, B., Gil, M. A., Colubi, A., & Van Aelst, S. (2012). The median of a
    random fuzzy number. The 1-norm distance approach. Fuzzy Sets and Systems, 200,
    99-115.
[Efron1979] Efron, B. (1979). Bootstrap methods: Another look at the jackknife. The
    Annals of Statistics, 7(1), 1-26.
[CousoDubois2014] Couso, I., & Dubois, D. (2014). Statistical reasoning with set-valued
    information: Ontic vs. epistemic views. International Journal of Approximate
    Reasoning, 55(7), 1502-1518.
[GrzegorzewskiRomaniuk2022] Grzegorzewski, P., & Romaniuk, M. (2022). Bootstrap methods
    for epistemic fuzzy data. International Journal of Applied Mathematics and Computer
    Science, 32(2), 285-297. https://doi.org/10.34768/amcs-2022-0021
[GrzegorzewskiRomaniuk2024] Grzegorzewski, P., & Romaniuk, M. (2024). Bootstrapped tests
    for epistemic fuzzy data. International Journal of Applied Mathematics and Computer
    Science, 34(2), 277-289.
[Romaniuk2024] Romaniuk, M., Grzegorzewski, P., & Parchami, A. (2024). FuzzySimRes:
    Epistemic bootstrap - an efficient tool for statistical inference based on imprecise
    data. The R Journal, 16(1).
"""
from __future__ import annotations

import numpy as np
from scipy import stats

from .arithmetic import _levels
from .distances import bertoluzza
from .numbers import AlphaCutSample, LRSample


# ----------------------------------------------------------------------------
# ontic statistics
# ----------------------------------------------------------------------------
def mean(sample):
    """Fuzzy (Aumann) sample mean: the cut-wise average, a single fuzzy number [PuriRalescu1986]."""
    if isinstance(sample, LRSample) and np.unique(sample.left_shape).size == 1 \
            and np.unique(sample.right_shape).size == 1:
        return LRSample(sample.core_lower.mean(), sample.core_upper.mean(),
                        sample.left_spread.mean(), sample.right_spread.mean(),
                        sample.left_shape[0], sample.right_shape[0])
    al = _levels(sample)
    lo, up = sample.alpha_cut(al)
    return AlphaCutSample(al, lo.mean(axis=0, keepdims=True), up.mean(axis=0, keepdims=True))


def variance(sample, theta=1.0 / 3.0, ddof=1):
    """Frechet variance: average squared Bertoluzza distance to the fuzzy mean [Frechet1948; Korner1997]."""
    if sample.n <= ddof:
        raise ValueError(f"variance needs more than ddof={ddof} numbers, got n={sample.n}")
    d = bertoluzza(sample, mean(sample), theta=theta)
    return float(np.sum(d**2) / (sample.n - ddof))


def median(sample, levels=None):
    """Cut-wise median of the endpoints (a fuzzy number) [Sinova2012]."""
    al = _levels(sample) if levels is None else np.linspace(0, 1, levels)
    lo, up = sample.alpha_cut(al)
    return AlphaCutSample(al, np.median(lo, axis=0, keepdims=True),
                          np.median(up, axis=0, keepdims=True))


# ----------------------------------------------------------------------------
# epistemic bootstrap
# ----------------------------------------------------------------------------
def epistemic_bootstrap(sample, B=1, method="standard", resample=False, seed=None):
    """Crisp samples drawn from a fuzzy sample (shape (B, n)) [GrzegorzewskiRomaniuk2022; Efron1979].

    For each number a level alpha ~ U(0, 1) is drawn, then a point uniformly
    in that alpha-cut ("standard"). With ``method="antithetic"`` each draw x is
    paired with its mirror lower + upper - x, halving Monte Carlo variance of
    linear statistics; B must then be even. With ``resample=True`` the fuzzy
    numbers are first resampled with replacement (Efron step), as in the
    "resampling epistemic bootstrap".
    """
    rng = np.random.default_rng(seed)
    n = sample.n
    if method not in ("standard", "antithetic"):
        raise ValueError("method must be 'standard' or 'antithetic'")
    if method == "antithetic" and B % 2:
        raise ValueError("antithetic bootstrap needs an even B")
    half = B // 2 if method == "antithetic" else B
    out = np.empty((half, n))
    mirror = np.empty((half, n)) if method == "antithetic" else None
    for b in range(half):
        s = sample[rng.integers(0, n, n)] if resample else sample
        lo, up = s.alpha_cut_rows(rng.uniform(size=n))
        x = lo + (up - lo) * rng.uniform(size=n)
        out[b] = x
        if mirror is not None:
            mirror[b] = lo + up - x
    return out if mirror is None else np.concatenate([out, mirror])


def epistemic_estimate(sample, statistic=np.mean, B=500, method="standard", seed=None):
    """Point estimate (average over bootstrap crisp samples) and its spread [GrzegorzewskiRomaniuk2022].

    Returns a dict with ``estimate``, ``sd`` (spread caused by imprecision)
    and the ``replicates``.
    """
    xs = epistemic_bootstrap(sample, B=B, method=method, seed=seed)
    reps = np.array([statistic(x) for x in xs])
    return {"estimate": reps.mean(axis=0), "sd": reps.std(axis=0, ddof=1), "replicates": reps}


def epistemic_test(sample, dist=None, other=None, B=200, test="ks", seed=None):
    """Goodness-of-fit (one sample, ``dist``) or two-sample (``other``) test [GrzegorzewskiRomaniuk2024].

    The test is run on B epistemic-bootstrap crisp samples; the result reports
    the mean and median p-value and the range of p-values, i.e. how much the
    decision depends on the imprecision of the data.
    """
    rng = np.random.default_rng(seed)
    xs = epistemic_bootstrap(sample, B=B, seed=rng)
    if other is not None:
        ys = epistemic_bootstrap(other, B=B, seed=rng)
        tests = {"ks": stats.ks_2samp, "mannwhitney": stats.mannwhitneyu,
                 "ttest": stats.ttest_ind}
        pv = np.array([tests[test](x, y).pvalue for x, y in zip(xs, ys, strict=False)])
    else:
        if dist is None:
            raise ValueError("give dist (one-sample) or other (two-sample)")
        if test == "ks":
            pv = np.array([stats.kstest(x, dist.cdf).pvalue for x in xs])
        elif test == "cvm":
            pv = np.array([stats.cramervonmises(x, dist.cdf).pvalue for x in xs])
        else:
            raise ValueError("one-sample test must be 'ks' or 'cvm'")
    return {"pvalue_mean": float(pv.mean()), "pvalue_median": float(np.median(pv)),
            "pvalue_range": (float(pv.min()), float(pv.max())), "pvalues": pv}


def fit_epistemic(sample, family, B=100, method="standard", seed=None, **fit_kwargs):
    """Fit a scipy.stats family by averaging MLE over epistemic bootstrap samples [GrzegorzewskiRomaniuk2022].

    Returns a dict with the averaged parameters, their spread and replicates.
    """
    xs = epistemic_bootstrap(sample, B=B, method=method, seed=seed)
    reps = np.array([family.fit(x, **fit_kwargs) for x in xs])
    return {"params": reps.mean(axis=0), "sd": reps.std(axis=0, ddof=1), "replicates": reps}
