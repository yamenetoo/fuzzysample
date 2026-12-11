"""Testing hypotheses with fuzzy p-values (Parchami's approach).

Two families of tests are provided.

1. **Fuzzy p-value** [Parchami2010; Parchami2012; FilzmoserViertl2004].
   The p-value ``p(t, theta0)`` of a classical test is extended to a fuzzy
   observed statistic ``t`` and / or a fuzzy boundary ``theta0`` of the null
   hypothesis by the extension principle. The resulting fuzzy p-value is
   compared with a crisp or fuzzy significance level ``delta`` through

       Delta_PS = int_0^1 [(P_U - S_L)^+ + (P_L - S_U)^+] d alpha
       Delta_SP = int_0^1 [(S_U - P_L)^+ + (S_L - P_U)^+] d alpha

   with ``[P_L, P_U]`` and ``[S_L, S_U]`` the alpha-cuts of the p-value and of
   the significance level. H0 is accepted with degree
   ``D(P > S) = Delta_PS / (Delta_PS + Delta_SP)`` when that degree is at least
   1/2, and H1 is accepted with degree ``1 - D(P > S)`` otherwise. This is the
   rule of the R packages ``Fuzzy.p.value`` and ``FPV`` [ParchamiPackages2017].
   Crisp hypotheses and crisp data are special cases, and the classical test is
   recovered when everything is crisp.

2. **Weighted p-values** [ParchamiTaheri2016]. For fuzzy hypotheses
   ``H0: theta is H0(theta)`` against ``H1: theta is H1(theta)`` with crisp data,
   the boundary of each hypothesis is normalised into a weight function and the
   classical p-value is averaged over it, giving ``p01`` (H0 against H1) and
   ``p10`` (H1 against H0, rejection region reversed). H1 is accepted when
   ``p01 < p10`` with confidence factor ``p10 / (p01 + p10)``; otherwise H0 is
   accepted with confidence factor ``p01 / (p01 + p10)``.

References
----------
[FilzmoserViertl2004] Filzmoser, P., & Viertl, R. (2004). Testing hypotheses with fuzzy
    data: The fuzzy p-value. Metrika, 59(1), 21-29.
[Parchami2010] Parchami, A., Taheri, S. M., & Mashinchi, M. (2010). Fuzzy p-value in
    testing fuzzy hypotheses with crisp data. Statistical Papers, 51(1), 209-226.
[Parchami2012] Parchami, A., Taheri, S. M., & Mashinchi, M. (2012). Testing fuzzy
    hypotheses based on vague observations: A p-value approach. Statistical Papers,
    53(2), 469-484.
[ParchamiTaheri2016] Parchami, A., Taheri, S. M., Sadeghpour Gildeh, B., & Mashinchi, M.
    (2016). A simple but efficient approach for testing fuzzy hypotheses. Journal of
    Uncertainty Analysis and Applications, 4, 2.
[ParchamiPackages2017] Parchami, A. (2017). FPV, Fuzzy.p.value and FuzzyNumbers.Ext.2.
    R packages, CRAN.
[ParchamiDecision2020] Parchami, A. (2020). Fuzzy decision in testing hypotheses by fuzzy
    data: Two case studies. Iranian Journal of Fuzzy Systems, 17(5), 127-136.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy import integrate, stats

from .extension import extend
from .numbers import FuzzySample, LRSample

__all__ = ["FuzzyTestResult", "compare_fuzzy", "fuzzy_p_value", "normal_mean_test",
           "poisson_test", "WeightedTestResult", "weighted_p_value_test",
           "weighted_normal_mean_test", "triangular_hypothesis", "bigger", "smaller"]

_LEVELS = 51


def _as_cuts(x, alphas):
    if isinstance(x, FuzzySample):
        if x.n != 1:
            raise ValueError("expected a single fuzzy number")
        lo, up = x.alpha_cut(alphas)
        return lo[0], up[0]
    v = np.full(alphas.size, float(x))
    return v, v.copy()


def compare_fuzzy(p, sig, levels=_LEVELS):
    """Degrees ``D(P > S)`` and ``D(S > P)`` of a fuzzy p-value against a significance level.

    ``p`` and ``sig`` are single fuzzy numbers or crisp values. Returns
    ``(delta_ps, delta_sp, degree_p_greater)`` [Parchami2012; ParchamiPackages2017].
    """
    a = np.linspace(0.0, 1.0, levels)
    pl, pu = _as_cuts(p, a)
    sl, su = _as_cuts(sig, a)
    pos = lambda v: np.maximum(v, 0.0)  # noqa: E731
    d_ps = integrate.trapezoid(pos(pu - sl) + pos(pl - su), a)
    d_sp = integrate.trapezoid(pos(su - pl) + pos(sl - pu), a)
    tot = d_ps + d_sp
    degree = 0.5 if tot <= 0 else d_ps / tot
    return float(d_ps), float(d_sp), float(degree)


@dataclass
class FuzzyTestResult:
    """Outcome of a fuzzy p-value test."""

    p_value: FuzzySample
    significance: object
    delta_ps: float
    delta_sp: float
    degree_h0: float  # D(P > S): degree of accepting H0
    degree_h1: float  # D(S > P): degree of accepting H1

    @property
    def decision(self):
        """``"H0"`` or ``"H1"``: the hypothesis accepted."""
        return "H0" if self.degree_h0 >= self.degree_h1 else "H1"

    @property
    def degree(self):
        """Acceptance degree of the accepted hypothesis."""
        return max(self.degree_h0, self.degree_h1)

    @property
    def core(self):
        """Core (1-cut) of the fuzzy p-value."""
        lo, up = self.p_value.core
        return float(lo[0]), float(up[0])

    @property
    def support(self):
        """Support (0-cut) of the fuzzy p-value."""
        lo, up = self.p_value.support
        return float(lo[0]), float(up[0])

    def __repr__(self):
        return (f"FuzzyTestResult(accept {self.decision} with degree {self.degree:.4f}; "
                f"p-value core {self.core}, support {self.support})")


def fuzzy_p_value(p_value, t, h0b, sig=0.05, levels=_LEVELS, monotone=None, grid=9):
    """Fuzzy p-value of a test with fuzzy data and / or fuzzy hypotheses.

    Parameters
    ----------
    p_value : callable
        ``p_value(t, theta0)``: the classical p-value for observed statistic ``t``
        and null boundary ``theta0`` (vectorised).
    t : FuzzySample or float
        Observed test statistic, crisp or fuzzy (fuzzy data) [Parchami2012].
    h0b : FuzzySample or float
        Boundary of the null hypothesis, crisp or fuzzy (fuzzy hypothesis) [Parchami2010].
    sig : FuzzySample or float
        Significance level, crisp or fuzzy.
    monotone : (int, int), optional
        Directions of ``p_value`` in ``t`` and ``theta0`` if known (exact cuts).

    Returns
    -------
    FuzzyTestResult

    Examples
    --------
    Lamp lifetimes, sigma = 120, n = 36 [ParchamiPackages2017]:

    >>> import fuzzysample as fs
    >>> from scipy.stats import norm
    >>> t = fs.triangular(1315, 1327, 1342); h0 = fs.triangular(1275, 1300, 1325)
    >>> pv = lambda t, m: norm.sf((t - m) / (120 / 6))
    >>> res = fs.fuzzy_p_value(pv, t, h0, sig=fs.triangular(0, 0.05, 0.1))
    """
    pv = extend(lambda a, b: np.clip(p_value(a, b), 0.0, 1.0), t, h0b, levels=levels,
                monotone=monotone, grid=grid)
    d_ps, d_sp, deg = compare_fuzzy(pv, sig, levels=max(levels, 101))
    return FuzzyTestResult(pv, sig, d_ps, d_sp, deg, 1.0 - deg)


_ALT = {"two-sided", "greater", "less"}


def normal_mean_test(t, h0b, sd, n, alternative="two-sided", sig=0.05, known_sd=True,
                     levels=_LEVELS):
    """Fuzzy p-value test for a normal mean [Parchami2010; Parchami2012; ParchamiPackages2017].

    ``t`` is the (crisp or fuzzy) observed sample mean, ``h0b`` the (crisp or fuzzy)
    boundary ``mu0`` of H0, ``sd`` the standard deviation (known, or the sample
    standard deviation when ``known_sd=False``, giving a t-test with n - 1 df).
    ``alternative`` is ``"greater"`` (H1: mu > mu0), ``"less"`` or ``"two-sided"``.
    """
    if alternative not in _ALT:
        raise ValueError(f"alternative must be one of {sorted(_ALT)}")
    se = sd / np.sqrt(n)
    dist = stats.norm if known_sd else stats.t(n - 1)

    def pv(a, b):
        z = (a - b) / se
        if alternative == "greater":
            return dist.sf(z)
        if alternative == "less":
            return dist.cdf(z)
        return 2.0 * dist.sf(np.abs(z))

    mono = {"greater": (-1, 1), "less": (1, -1)}.get(alternative)
    return fuzzy_p_value(pv, t, h0b, sig=sig, levels=levels, monotone=mono)


def poisson_test(t, h0b, n=1, alternative="greater", sig=0.05, levels=_LEVELS):
    """Fuzzy p-value test for a Poisson mean with a fuzzy boundary [ParchamiPackages2017].

    ``t`` is the observed total count over ``n`` units (crisp, or fuzzy for vague
    counts) and ``h0b`` the boundary ``lambda0`` per unit. The p-value of
    H1: lambda > lambda0 is ``P(T >= t)`` with ``T ~ Poisson(n * lambda0)``.
    Fuzzy counts are handled through the continuous extension
    ``P(T >= t) = Gamma-cdf(n lambda0; shape=t)`` (the regularised incomplete gamma).
    """
    if alternative not in _ALT:
        raise ValueError(f"alternative must be one of {sorted(_ALT)}")

    def upper(a, lam):  # P(T >= a), continuous in a
        a = np.maximum(np.asarray(a, float), 0.0)
        return np.where(a <= 0, 1.0, stats.gamma.cdf(n * lam, np.maximum(a, 1e-12)))

    def lower(a, lam):  # P(T <= a)
        return stats.gamma.sf(n * lam, np.asarray(a, float) + 1.0)

    def pv(a, lam):
        if alternative == "greater":
            return upper(a, lam)
        if alternative == "less":
            return lower(a, lam)
        return np.minimum(1.0, 2.0 * np.minimum(upper(a, lam), lower(a, lam)))

    mono = {"greater": (-1, 1), "less": (1, -1)}.get(alternative)
    return fuzzy_p_value(pv, t, h0b, sig=sig, levels=levels, monotone=mono)


# --- weighted p-values [ParchamiTaheri2016] --------------------------------------------------

def bigger(a, b):
    """Membership of 'approximately bigger than': 0 below a, linear on [a, b], 1 above b."""
    def mu(x):
        x = np.asarray(x, float)
        if b == a:
            return (x >= a).astype(float)
        return np.clip((x - a) / (b - a), 0.0, 1.0)
    return mu


def smaller(a, b):
    """Membership of 'approximately smaller than': 1 below a, linear on [a, b], 0 above b."""
    big = bigger(a, b)
    return lambda x: 1.0 - big(x)


def triangular_hypothesis(a, b, c):
    """Membership of 'approximately b' as a triangle on [a, c]."""
    return lambda x: LRSample(b, b, b - a, c - b).membership(np.asarray(x, float))


@dataclass
class WeightedTestResult:
    """Outcome of the weighted p-value test [ParchamiTaheri2016]."""

    p01: float
    p10: float

    @property
    def decision(self):
        return "H1" if self.p01 < self.p10 else "H0"

    @property
    def confidence(self):
        tot = self.p01 + self.p10
        if tot <= 0:
            return 0.5
        return (self.p10 if self.p01 < self.p10 else self.p01) / tot

    def __repr__(self):
        return (f"WeightedTestResult(p01={self.p01:.4g}, p10={self.p10:.4g}; accept "
                f"{self.decision} with confidence factor {self.confidence:.4f})")


def _boundary(h, grid):
    v = np.clip(np.asarray(h(grid), float), 0.0, 1.0)
    one = v >= 1.0 - 1e-12
    # a one-sided hypothesis has a plateau of full membership reaching an end of the range:
    # its boundary keeps only the sloping part (Definition 3 of [ParchamiTaheri2016])
    if one.any() and (one[0] or one[-1]):
        v = np.where(one, 0.0, v)
    return v


def weighted_p_value_test(h0, h1, cdf, bounds, alternative="greater", boundary0=None,
                          boundary1=None, points=4001):
    """Test fuzzy hypotheses with crisp data by weighted p-values [ParchamiTaheri2016].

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
    """
    if alternative not in _ALT:
        raise ValueError(f"alternative must be one of {sorted(_ALT)}")
    th = np.linspace(bounds[0], bounds[1], points)
    b0 = _boundary(h0, th) if boundary0 is None else np.asarray(boundary0(th), float)
    b1 = _boundary(h1, th) if boundary1 is None else np.asarray(boundary1(th), float)
    F = np.clip(np.asarray(cdf(th), float), 0.0, 1.0)
    lower, upper = F, 1.0 - F

    def avg(w, tail):
        tot = integrate.trapezoid(w, th)
        if tot <= 0:
            raise ValueError("a hypothesis has an empty boundary on the given bounds")
        return float(integrate.trapezoid(w * tail, th) / tot)

    if alternative == "two-sided":
        p01 = min(1.0, 2.0 * min(avg(b0, upper), avg(b0, lower)))
        p10 = min(1.0, 2.0 * min(avg(b1, upper), avg(b1, lower)))
    elif alternative == "greater":
        p01, p10 = avg(b0, upper), avg(b1, lower)
    else:
        p01, p10 = avg(b0, lower), avg(b1, upper)
    return WeightedTestResult(p01, p10)


def weighted_normal_mean_test(xbar, h0, h1, sd, n, bounds, alternative="greater", **kwargs):
    """Weighted p-value test for a normal mean with known ``sd`` [ParchamiTaheri2016]."""
    se = sd / np.sqrt(n)
    return weighted_p_value_test(h0, h1, lambda m: stats.norm.cdf((xbar - m) / se), bounds,
                                 alternative=alternative, **kwargs)
