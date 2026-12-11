"""Process capability indices in a fuzzy environment (Parchami's school).

* :func:`capability_indices` - Cp, Cpu, Cpl, Cpk, Cpm and Cpmk when the
  specification limits, the target, and / or the process mean and standard
  deviation are fuzzy numbers; the indices are then fuzzy numbers obtained by
  the extension principle [Parchami2005; ParchamiNewGen2010; ParchamiNewGen2014].
* :func:`fuzzy_estimate` - Buckley-type fuzzy estimators: the alpha-cut of the
  estimator is the ``(1 - alpha)`` confidence interval, stacked for
  ``alpha0 <= alpha <= 1`` [Buckley2006; Parchami2007; Ramezani2011]. Available
  for Cp (exact chi-square), Cpk (Bissell's normal approximation), Cpm
  (Boyles' chi-square approximation), the mean and the variance.
* :func:`capability_test` - testing ``H0: Cp <= c0`` against ``H1: Cp > c0`` with
  a fuzzy ``c0`` and / or fuzzy specification limits by a fuzzy p-value
  [ParchamiTesting2009; Parchami2010; ParchamiPackages2017].

All functions assume a normal, in-control process, as the cited papers do.

References
----------
[Kane1986] Kane, V. E. (1986). Process capability indices. Journal of Quality Technology,
    18(1), 41-52.
[Chan1988] Chan, L. K., Cheng, S. W., & Spiring, F. A. (1988). A new measure of process
    capability: Cpm. Journal of Quality Technology, 20(3), 162-175.
[Bissell1990] Bissell, A. F. (1990). How reliable is your capability index? Journal of the
    Royal Statistical Society C, 39(3), 331-340.
[Boyles1991] Boyles, R. A. (1991). The Taguchi capability index. Journal of Quality
    Technology, 23(1), 17-26.
[Buckley2006] Buckley, J. J. (2006). Fuzzy Probability and Statistics. Springer.
[Parchami2005] Parchami, A., Mashinchi, M., Yavari, A. R., & Maleki, H. R. (2005). Process
    capability indices as fuzzy numbers. Austrian Journal of Statistics, 34(4), 391-402.
[Parchami2007] Parchami, A., & Mashinchi, M. (2007). Fuzzy estimation for process
    capability indices. Information Sciences, 177(6), 1452-1462.
[ParchamiTesting2009] Parchami, A., & Mashinchi, M. (2009). Testing the capability of fuzzy
    processes. Quality Technology & Quantitative Management, 6(2), 125-136.
[ParchamiNewGen2010] Parchami, A., & Mashinchi, M. (2010). A new generation of process
    capability indices. Journal of Applied Statistics, 37(1), 77-89.
[ParchamiNewGen2014] Parchami, A., Sadeghpour-Gildeh, B., Nourbakhsh, M., & Mashinchi, M.
    (2014). A new generation of process capability indices based on fuzzy measurements.
    Journal of Applied Statistics, 41(5), 1122-1136.
[Ramezani2011] Ramezani, Z., Parchami, A., & Mashinchi, M. (2011). Fuzzy confidence regions
    for the Taguchi capability index. International Journal of Systems Science, 42(6),
    977-987.
"""
from __future__ import annotations

import numpy as np
from scipy import stats

from .extension import extend
from .numbers import AlphaCutSample, FuzzySample
from .testing import FuzzyTestResult, compare_fuzzy

__all__ = ["capability_indices", "fuzzy_estimate", "buckley_estimator", "capability_test",
           "INDICES"]

INDICES = ("cp", "cpu", "cpl", "cpk", "cpm", "cpmk")


def _formulas(index):
    if index == "cp":
        return lambda m, s, lsl, usl, t: (usl - lsl) / (6.0 * s), (1, -1, -1, 1, 1)
    if index == "cpu":
        return lambda m, s, lsl, usl, t: (usl - m) / (3.0 * s), None
    if index == "cpl":
        return lambda m, s, lsl, usl, t: (m - lsl) / (3.0 * s), None
    if index == "cpk":
        return lambda m, s, lsl, usl, t: np.minimum(usl - m, m - lsl) / (3.0 * s), None
    if index == "cpm":
        return (lambda m, s, lsl, usl, t: (usl - lsl) / (6.0 * np.sqrt(s ** 2 + (m - t) ** 2)),
                None)
    if index == "cpmk":
        return (lambda m, s, lsl, usl, t: np.minimum(usl - m, m - lsl)
                / (3.0 * np.sqrt(s ** 2 + (m - t) ** 2)), None)
    raise ValueError(f"unknown index {index!r}; use one of {INDICES}")


def capability_indices(mean, sd, lsl, usl, target=None, indices=INDICES, levels=51):
    """Capability indices with fuzzy (or crisp) inputs [Parchami2005; ParchamiNewGen2010].

    ``mean``, ``sd``, ``lsl``, ``usl`` and ``target`` may each be a crisp value or a
    single fuzzy number (for example fuzzy specification limits given by experts,
    or a fuzzy process mean). ``target`` defaults to the midpoint ``(lsl + usl) / 2``
    of the cores. Returns a dict ``{index: fuzzy number}``; with all inputs crisp the
    values are the classical indices [Kane1986; Chan1988].
    """
    if target is None:
        mid = lambda x: float(np.mean(x.core)) if isinstance(x, FuzzySample) else float(x)  # noqa: E731
        target = 0.5 * (mid(lsl) + mid(usl))
    args = (mean, sd, lsl, usl, target)
    out = {}
    for name in indices:
        f, mono = _formulas(name)
        out[name] = extend(f, *args, levels=levels, monotone=mono)
    return out


def buckley_estimator(ci, alpha0=0.01, levels=51):
    """Stack confidence intervals into a fuzzy estimator [Buckley2006].

    ``ci(alpha)`` must return the ``(1 - alpha)`` confidence interval ``(lo, up)``
    for ``alpha`` in ``[alpha0, 1]`` (at ``alpha = 1`` a degenerate interval). The
    membership level ``a`` in [0, 1] is mapped to ``alpha = alpha0 + a (1 - alpha0)``.
    """
    a = np.linspace(0.0, 1.0, levels)
    al = alpha0 + a * (1.0 - alpha0)
    lo = np.empty(levels)
    up = np.empty(levels)
    for k, v in enumerate(al):
        lo[k], up[k] = ci(min(v, 1.0 - 1e-12) if k < levels - 1 else 1.0)
    lo = np.minimum.accumulate(lo[::-1])[::-1]
    up = np.maximum.accumulate(up[::-1])[::-1]
    return AlphaCutSample(a, lo[None, :], up[None, :])


def fuzzy_estimate(x, index="cp", lsl=None, usl=None, target=None, alpha0=0.01, levels=51):
    """Buckley-type fuzzy estimator of a capability index from crisp data [Parchami2007].

    ``index`` is one of ``"cp"``, ``"cpk"``, ``"cpm"``, ``"mean"``, ``"variance"``.
    The cut at membership 0 is the ``(1 - alpha0)`` confidence interval and the cut at
    membership 1 is the degenerate "0 % interval": the point estimate for the mean and
    Cpk, and the median-unbiased value (e.g. ``Cp_hat sqrt(chi2_{0.5, n-1} / (n - 1))``)
    for the chi-square based Cp, Cpm and variance [Buckley2006]. Intervals: Cp exact (chi-square),
    Cpk Bissell's normal approximation [Bissell1990], Cpm Boyles' chi-square
    approximation [Boyles1991; Ramezani2011], mean Student t, variance chi-square.
    """
    x = np.asarray(x, dtype=float)
    n = x.size
    if n < 3:
        raise ValueError("need at least three observations")
    m, s = x.mean(), x.std(ddof=1)
    df = n - 1
    if index in ("cp", "cpk", "cpm") and (lsl is None or usl is None):
        raise ValueError("lsl and usl are required for capability indices")
    if index == "cp":
        c = (usl - lsl) / (6 * s)

        def ci(a):
            return (c * np.sqrt(stats.chi2.ppf(a / 2, df) / df),
                    c * np.sqrt(stats.chi2.ppf(1 - a / 2, df) / df))
    elif index == "cpk":
        c = min(usl - m, m - lsl) / (3 * s)
        se = np.sqrt(1 / (9 * n) + c ** 2 / (2 * df))

        def ci(a):
            z = stats.norm.ppf(1 - a / 2)
            return c - z * se, c + z * se
    elif index == "cpm":
        t = 0.5 * (lsl + usl) if target is None else target
        tau = np.sqrt(np.mean((x - t) ** 2))
        c = (usl - lsl) / (6 * tau)
        d = (m - t) / np.sqrt(np.mean((x - m) ** 2))
        nu = n * (1 + d ** 2) ** 2 / (1 + 2 * d ** 2)

        def ci(a):
            return (c * np.sqrt(stats.chi2.ppf(a / 2, nu) / nu),
                    c * np.sqrt(stats.chi2.ppf(1 - a / 2, nu) / nu))
    elif index == "mean":
        def ci(a):
            h = stats.t.ppf(1 - a / 2, df) * s / np.sqrt(n)
            return m - h, m + h
    elif index == "variance":
        def ci(a):
            return (df * s ** 2 / stats.chi2.ppf(1 - a / 2, df),
                    df * s ** 2 / stats.chi2.ppf(a / 2, df))
    else:
        raise ValueError("index must be 'cp', 'cpk', 'cpm', 'mean' or 'variance'")
    return buckley_estimator(ci, alpha0=alpha0, levels=levels)


def capability_test(x, lsl, usl, c0, sig=0.05, levels=51):
    """Test ``H0: Cp <= c0`` against ``H1: Cp > c0`` by a fuzzy p-value [ParchamiTesting2009].

    ``c0`` (the capability boundary, e.g. "about 1.33"), ``lsl`` and ``usl`` may be
    crisp or fuzzy. With ``C = (usl - lsl) / (6 s)`` the p-value at ``c0`` is
    ``P(chi2_{n-1} <= (n - 1) c0^2 / C^2)``; it is extended to fuzzy inputs and
    compared with ``sig`` as in :func:`fuzzysample.testing.fuzzy_p_value`.
    """
    x = np.asarray(x, dtype=float)
    n = x.size
    s = x.std(ddof=1)
    df = n - 1

    def pv(lo, up, c):
        chat = (up - lo) / (6.0 * s)
        return stats.chi2.cdf(df * c ** 2 / chat ** 2, df)

    p = extend(pv, lsl, usl, c0, levels=levels, monotone=(1, -1, 1))
    d_ps, d_sp, deg = compare_fuzzy(p, sig, levels=max(levels, 101))
    return FuzzyTestResult(p, sig, d_ps, d_sp, deg, 1.0 - deg)
