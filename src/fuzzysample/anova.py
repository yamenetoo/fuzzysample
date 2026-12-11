"""One-way analysis of variance with fuzzy observations.

:func:`fuzzy_anova` implements the method of Parchami, Nourbakhsh & Mashinchi
(2017) [ParchamiANOVA2017]. Observations are symmetric triangular numbers
``T(y, s)`` (cuts ``y -+ s (1 - alpha)``) or symmetric normal fuzzy numbers
``N(y, s)`` (cuts ``y -+ s sqrt(-ln alpha)``). Sums of squares use the distance

    d(A, B)^2 = int_0^1 g(alpha) ([a1 - b1]^2 + [a2 - b2]^2) d alpha,
    g(alpha) = (m + 1) / 2 * alpha^m,

which for these numbers reduces to ``(a - b)^2 + c (s_a - s_b)^2`` with
``c = 2 / ((m + 2)(m + 3))`` (triangular) or ``c = 1 / (m + 1)`` (normal). Hence

    SST = SST_y + c SST_s,  SSTR = SSTR_y + c SSTR_s,  SSE = SSE_y + c SSE_s,

where ``_y`` and ``_s`` are the classical sums of squares of the centres and of
the spreads. ``F = MSTR / MSE`` is referred to ``F(r - 1, n - r)``; with crisp
data (zero spreads) the classical one-way ANOVA is recovered [Fisher1925].

:func:`fuzzy_anova_cuts` gives the cut-wise alternative: the classical ANOVA is
run on the lower and on the upper ends of every alpha-cut, and the p-values
are collected into a fuzzy p-value whose alpha-cut spans the p-values of all
alpha-cuts at or above that level, then compared with the significance level by
the rule of :mod:`fuzzysample.testing`. This cut-wise variant is an addition of
this package in the spirit of the fuzzy p-value approach [Parchami2012;
ParchamiPackages2017]; it is not taken from a single paper.

References
----------
[Fisher1925] Fisher, R. A. (1925). Statistical Methods for Research Workers. Oliver & Boyd.
[Nourbakhsh2013] Nourbakhsh, M., Mashinchi, M., & Parchami, A. (2013). Analysis of variance
    based on fuzzy observations. International Journal of Systems Science, 44(4), 714-726.
[ParchamiANOVA2017] Parchami, A., Nourbakhsh, M., & Mashinchi, M. (2017). Analysis of
    variance in uncertain environments. Complex & Intelligent Systems, 3(3), 189-196.
[Parchami2012] Parchami, A., Taheri, S. M., & Mashinchi, M. (2012). Testing fuzzy
    hypotheses based on vague observations: A p-value approach. Statistical Papers,
    53(2), 469-484.
[ParchamiPackages2017] Parchami, A. (2017). FPV, Fuzzy.p.value and FuzzyNumbers.Ext.2.
    R packages, CRAN.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy import stats

from .numbers import AlphaCutSample, FuzzySample, LRSample
from .testing import FuzzyTestResult, compare_fuzzy

__all__ = ["AnovaResult", "fuzzy_anova", "fuzzy_anova_cuts", "symmetric_distance"]


def _ss(groups):
    allv = np.concatenate(groups)
    grand = allv.mean()
    sst = float(np.sum((allv - grand) ** 2))
    sstr = float(sum(g.size * (g.mean() - grand) ** 2 for g in groups))
    sse = float(sum(np.sum((g - g.mean()) ** 2) for g in groups))
    return sst, sstr, sse


def _constant(shape, m):
    if shape == "triangular":
        return 2.0 / ((m + 2.0) * (m + 3.0))
    if shape == "normal":
        return 1.0 / (m + 1.0)
    raise ValueError("shape must be 'triangular' or 'normal'")


def symmetric_distance(a, sa, b, sb, shape="triangular", m=1.0):
    """Distance between symmetric fuzzy numbers ``(a, sa)`` and ``(b, sb)`` [ParchamiANOVA2017]."""
    c = _constant(shape, m)
    return np.sqrt((np.asarray(a) - b) ** 2 + c * (np.asarray(sa) - sb) ** 2)


@dataclass
class AnovaResult:
    """ANOVA table of :func:`fuzzy_anova`."""

    sst: float
    sstr: float
    sse: float
    df_treatment: int
    df_error: int
    f: float
    p_value: float

    @property
    def mstr(self):
        return self.sstr / self.df_treatment

    @property
    def mse(self):
        return self.sse / self.df_error

    def decision(self, sig=0.05):
        """``"H0"`` (equal means) or ``"H1"`` at level ``sig``."""
        return "H1" if self.p_value < sig else "H0"

    def table(self):
        """The ANOVA table as a dict of rows."""
        return {"treatment": (self.sstr, self.df_treatment, self.mstr, self.f, self.p_value),
                "error": (self.sse, self.df_error, self.mse, None, None),
                "total": (self.sst, self.df_treatment + self.df_error, None, None, None)}


def _centres_spreads(groups, spreads):
    cs, ss = [], []
    for k, g in enumerate(groups):
        if isinstance(g, LRSample):
            if not (np.allclose(g.core_lower, g.core_upper)
                    and np.allclose(g.left_spread, g.right_spread)
                    and np.allclose(g.left_shape, 1) and np.allclose(g.right_shape, 1)):
                raise ValueError("fuzzy_anova needs symmetric triangular LR numbers")
            cs.append(np.asarray(g.core_lower, float))
            ss.append(np.asarray(g.left_spread, float))
        else:
            c = np.asarray(g, dtype=float).ravel()
            cs.append(c)
            s = np.zeros_like(c) if spreads is None else np.asarray(spreads[k], float).ravel()
            ss.append(np.broadcast_to(s, c.shape).astype(float))
    return cs, ss


def fuzzy_anova(groups, spreads=None, shape="triangular", m=1.0):
    """One-way ANOVA for symmetric fuzzy observations [ParchamiANOVA2017].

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
    """
    cs, ss = _centres_spreads(groups, spreads)
    r = len(cs)
    nt = sum(c.size for c in cs)
    if r < 2 or nt <= r:
        raise ValueError("need at least two groups and more observations than groups")
    c = _constant(shape, m)
    sy, ss_ = _ss(cs), _ss(ss)
    sst, sstr, sse = (a + c * b for a, b in zip(sy, ss_, strict=True))
    df1, df2 = r - 1, nt - r
    f = (sstr / df1) / (sse / df2) if sse > 0 else np.inf
    return AnovaResult(sst, sstr, sse, df1, df2, float(f), float(stats.f.sf(f, df1, df2)))


def fuzzy_anova_cuts(groups, sig=0.05, levels=51):
    """Cut-wise one-way ANOVA with a fuzzy p-value (see the module notes).

    ``groups`` is a list of fuzzy samples (any representation). For every alpha the
    classical ANOVA p-value is computed on the lower ends and on the upper ends of
    the alpha-cuts; the fuzzy p-value's alpha-cut is the range of these p-values over
    all levels at or above alpha. Returns a :class:`FuzzyTestResult`.
    """
    if len(groups) < 2 or not all(isinstance(g, FuzzySample) for g in groups):
        raise ValueError("groups must be a list of at least two fuzzy samples")
    a = np.linspace(0.0, 1.0, levels)
    cuts = [g.alpha_cut(a) for g in groups]
    p = np.empty((2, levels))
    for k in range(levels):
        for e in (0, 1):
            data = [c[e][:, k] for c in cuts]
            with np.errstate(all="ignore"):
                val = stats.f_oneway(*data).pvalue
            p[e, k] = 1.0 if not np.isfinite(val) else val
    lo = np.minimum.accumulate(p.min(axis=0)[::-1])[::-1]
    up = np.maximum.accumulate(p.max(axis=0)[::-1])[::-1]
    pv = AlphaCutSample(a, lo[None, :], up[None, :])
    d_ps, d_sp, deg = compare_fuzzy(pv, sig, levels=max(levels, 101))
    return FuzzyTestResult(pv, sig, d_ps, d_sp, deg, 1.0 - deg)
