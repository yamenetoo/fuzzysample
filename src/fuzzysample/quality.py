"""Fuzzy quality and control charts for the degree of conformity.

A *fuzzy quality* replaces the crisp tolerance interval ``[LSL, USL]`` by a
triangular fuzzy set ``Tr(LSL, T, USL)`` [ParchamiQuality2016]: an item measured at
``x`` belongs to the quality with degree

    Q(x) = (x - LSL) / (T - LSL)   for LSL <= x < T,
           (USL - x) / (USL - T)   for T <= x <= USL,   and 0 elsewhere.

:func:`quality_charts` builds X-bar and R control charts for these degrees
[ParchamiCharts2024; Ghaderi2025]: for subgroup ``j`` the mean
``Qbar_j`` and the range ``R_j`` of the degrees are charted, and because the
degrees live in [0, 1] and are skewed, the limits are percentiles rather than
mean +- 3 sigma: ``LCL = F^-1(p / 2)``, ``CL = F^-1(1 / 2)``, ``UCL = F^-1(1 - p / 2)``
with ``p = 0.0027`` (the normal 3-sigma rate). ``F`` is

* ``"beta-mle"`` / ``"beta-mom"``: a beta distribution fitted to the charted
  statistics by maximum likelihood or by moments [Ghaderi2025];
* ``"empirical"``: the empirical distribution of the charted statistics
  (data-based percentiles) [ParchamiCharts2024];
* ``"kde"``: a kernel density estimate with a triangular kernel
  (density-based percentiles) [ParchamiCharts2024].

References
----------
[ParchamiQuality2016] Parchami, A., Sadeghpour Gildeh, B., & Mashinchi, M. (2016). Why fuzzy
    quality? International Journal for Quality Research, 10(3), 457-470.
[ParchamiCharts2024] Parchami, A., Amirzadeh, V., Iranmanesh, H., & Ghaderi, F. (2024).
    Percentile-based X-bar and R control charts for triangular fuzzy quality. Iranian
    Journal of Fuzzy Systems, 21(3), 91-101.
[Ghaderi2025] Ghaderi, F., Parchami, A., Amirzadeh, V., & Iranmanesh, H. (2025).
    Construction of X-bar - R control charts using beta distribution for triangular fuzzy
    quality. Iranian Journal of Fuzzy Systems, 22(1), 49-69.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from scipy import optimize, special, stats

__all__ = ["quality_degree", "fit_beta", "quality_charts", "QualityChart", "ChartLimits"]


def quality_degree(x, lsl, target, usl):
    """Degree of belonging of measurements ``x`` to the fuzzy quality ``Tr(lsl, target, usl)``."""
    if not lsl < target < usl:
        raise ValueError("need lsl < target < usl")
    x = np.asarray(x, dtype=float)
    left = (x - lsl) / (target - lsl)
    right = (usl - x) / (usl - target)
    return np.clip(np.where(x < target, left, right), 0.0, 1.0)


def fit_beta(v, method="mle"):
    """Fit a beta distribution to values in (0, 1); returns ``(a, b)`` [Ghaderi2025].

    ``method="mom"`` uses ``a = m (m (1 - m) / s^2 - 1)``, ``b = (1 - m)(m (1 - m) / s^2 - 1)``
    with the sample mean ``m`` and variance ``s^2`` (n - 1); ``"mle"`` maximises the beta
    log-likelihood starting from the moment estimates.
    """
    v = np.asarray(v, dtype=float)
    if v.size < 2:
        raise ValueError("need at least two values")
    eps = 1e-6
    v = np.clip(v, eps, 1 - eps)
    m, s2 = v.mean(), v.var(ddof=1)
    k = m * (1 - m) / s2 - 1 if s2 > 0 else 1e6
    a0, b0 = max(m * k, 1e-3), max((1 - m) * k, 1e-3)
    if method == "mom":
        return float(a0), float(b0)
    if method != "mle":
        raise ValueError("method must be 'mle' or 'mom'")
    sl, sl1 = np.log(v).sum(), np.log1p(-v).sum()
    n = v.size

    def nll(z):
        a, b = np.exp(z)
        return -(n * (special.gammaln(a + b) - special.gammaln(a) - special.gammaln(b))
                 + (a - 1) * sl + (b - 1) * sl1)

    res = optimize.minimize(nll, np.log([a0, b0]), method="Nelder-Mead",
                            options={"xatol": 1e-10, "fatol": 1e-12, "maxiter": 5000})
    a, b = np.exp(res.x)
    return float(a), float(b)


def _tri_kde_quantiles(v, probs, bw=None, grid=4001):
    v = np.asarray(v, dtype=float)
    if bw is None:  # Silverman's rule, rescaled for the triangular kernel
        sd = v.std(ddof=1)
        iqr = np.subtract(*np.percentile(v, [75, 25]))
        sigma = min(sd, iqr / 1.349) if iqr > 0 else sd
        bw = 0.9 * sigma * v.size ** (-0.2) * np.sqrt(6.0)
    bw = max(float(bw), 1e-12)
    xs = np.linspace(v.min() - bw, v.max() + bw, grid)
    u = (xs[:, None] - v[None, :]) / bw
    dens = np.clip(1 - np.abs(u), 0, None).sum(axis=1) / (v.size * bw)
    cdf = np.concatenate([[0], np.cumsum(0.5 * (dens[1:] + dens[:-1]) * np.diff(xs))])
    cdf /= cdf[-1]
    return np.interp(probs, cdf, xs)


@dataclass
class ChartLimits:
    """Lower control limit, centre line and upper control limit."""

    lcl: float
    cl: float
    ucl: float
    params: tuple = ()

    def __post_init__(self):
        self.lcl, self.cl, self.ucl = float(self.lcl), float(self.cl), float(self.ucl)
        self.params = tuple(float(p) for p in self.params)

    def out_of_control(self, values):
        values = np.asarray(values, dtype=float)
        return (values < self.lcl) | (values > self.ucl)


@dataclass
class QualityChart:
    """X-bar and R charts of the degrees of conformity to a fuzzy quality."""

    degrees: np.ndarray
    means: np.ndarray
    ranges: np.ndarray
    xbar: ChartLimits
    r: ChartLimits
    method: str
    extra: dict = field(default_factory=dict)

    def signals(self):
        """Indices of subgroups out of control on the X-bar and on the R chart."""
        return {"xbar": np.flatnonzero(self.xbar.out_of_control(self.means)),
                "r": np.flatnonzero(self.r.out_of_control(self.ranges))}

    def plot(self, axes=None):  # pragma: no cover - graphics
        import matplotlib.pyplot as plt

        if axes is None:
            _, axes = plt.subplots(2, 1, figsize=(8, 6), sharex=True)
        for ax, vals, lim, name in ((axes[0], self.means, self.xbar, "mean degree"),
                                    (axes[1], self.ranges, self.r, "range of degrees")):
            j = np.arange(1, vals.size + 1)
            ax.plot(j, vals, "o-", color="0.2")
            for y, ls in ((lim.lcl, "--"), (lim.cl, "-"), (lim.ucl, "--")):
                ax.axhline(y, ls=ls, color="C3" if ls == "--" else "C0")
            bad = lim.out_of_control(vals)
            ax.plot(j[bad], vals[bad], "o", color="C3")
            ax.set_ylabel(name)
        axes[-1].set_xlabel("subgroup")
        return axes


def quality_charts(x, lsl, target, usl, method="beta-mle", p=0.0027, bandwidth=None):
    """X-bar and R charts for triangular fuzzy quality [ParchamiCharts2024; Ghaderi2025].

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
    """
    x = np.atleast_2d(np.asarray(x, dtype=float))
    if x.shape[1] < 2 or x.shape[0] < 2:
        raise ValueError("need at least two subgroups of at least two measurements")
    q = quality_degree(x, lsl, target, usl)
    means, ranges = q.mean(axis=1), q.max(axis=1) - q.min(axis=1)
    probs = np.array([p / 2, 0.5, 1 - p / 2])

    def limits(v):
        if method in ("beta-mle", "beta-mom"):
            a, b = fit_beta(v, method.split("-")[1])
            return ChartLimits(*stats.beta.ppf(probs, a, b), params=(a, b))
        if method == "empirical":
            return ChartLimits(*np.quantile(v, probs, method="nearest"))
        if method == "kde":
            return ChartLimits(*_tri_kde_quantiles(v, probs, bandwidth))
        raise ValueError("method must be 'beta-mle', 'beta-mom', 'empirical' or 'kde'")

    return QualityChart(q, means, ranges, limits(means), limits(ranges), method)
