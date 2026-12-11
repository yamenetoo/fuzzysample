"""Density estimation from fuzzy observations.

:class:`FuzzyKDE` implements the kernel-inspired estimator of Khalilpoor,
Parchami & Pourmousa [Khalilpoor2025]: each fuzzy observation's
membership function is divided by its area and used as a kernel,

    f(t) = (1/n) sum_i mu_i(t) / int mu_i,     F(t) = (1/n) sum_i int_{-inf}^t mu_i / int mu_i.

The spread of the observations plays the role of the bandwidth; an optional
crisp kernel can be added on top (``bandwidth``) to smooth narrow observations.
For crisp observations with ``bandwidth`` set, the classical kernel estimator is
recovered. Membership functions and their integrals are computed from the
alpha-cuts, so any fuzzy sample of the package is accepted.

:class:`FuzzyCopulaDensity` models a bivariate density from pairs of fuzzy
observations [Khalilpoor2026]: the margins are :class:`FuzzyKDE`
estimates and the dependence is a copula whose strength ``theta`` is the mean
of the Pearson correlations of the core midpoints, the support lower ends and
the support upper ends. Following the paper, FGM is used for
``0 <= theta < 0.15``, Ali-Mikhail-Haq for ``0.15 <= theta < 0.33`` and the
Gaussian copula above. The copula parameter is calibrated so that the copula's
Spearman rho equals ``theta`` (``3 theta`` for FGM, ``2 sin(pi theta / 6)`` for the
Gaussian copula, numerically for AMH); negative ``theta`` uses FGM or Gaussian.
This calibration is a choice of this package; the paper leaves it partly open.

References
----------
[Khalilpoor2025] Khalilpoor, P., Parchami, A., & Pourmousa, R. (2025). Density
    estimation based on fuzzy data by inspiration of kernel estimation method. Iranian
    Journal of Mathematical Sciences and Informatics (accepted). SSRN 4801965.
[Khalilpoor2026] Khalilpoor, P., Parchami, A., & Pourmousa, R. (2026). Modeling
    bivariate distributions with triangular fuzzy data and its application in
    hydrological studies: A copula-based approach. Iranian Journal of Fuzzy Systems,
    23(3), 1-13.
[Nelsen2006] Nelsen, R. B. (2006). An Introduction to Copulas (2nd ed.). Springer.
"""
from __future__ import annotations

import numpy as np
from scipy import integrate, optimize, stats

from .numbers import FuzzySample

__all__ = ["FuzzyKDE", "FuzzyCopulaDensity"]

_LEVELS = 201


class FuzzyKDE:
    """Kernel-inspired density estimate from a fuzzy sample [Khalilpoor2025].

    Parameters
    ----------
    sample : FuzzySample
        Fuzzy observations (each with positive area, unless ``bandwidth`` is given).
    bandwidth : float, optional
        Standard deviation of an extra Gaussian kernel convolved with every
        normalised membership function (default: none).
    levels : int
        Alpha levels used to integrate over the cuts.
    """

    def __init__(self, sample, bandwidth=None, levels=_LEVELS):
        if not isinstance(sample, FuzzySample):
            raise TypeError("sample must be a fuzzy sample")
        self.sample = sample
        self.bandwidth = None if bandwidth is None else float(bandwidth)
        self.alphas = np.linspace(0.0, 1.0, levels)
        self.lo, self.up = sample.alpha_cut(self.alphas)
        self.areas = integrate.trapezoid(self.up - self.lo, self.alphas, axis=1)
        if self.bandwidth is None and np.any(self.areas <= 0):
            raise ValueError("crisp observations need a bandwidth")

    def _chunked(self, fn, t):
        t = np.asarray(t, dtype=float).ravel()
        step = max(1, int(2_000_000 // (self.lo.shape[0] * self.alphas.size)))
        return np.concatenate([fn(t[i:i + step]) for i in range(0, t.size, step)] or
                              [np.zeros((self.lo.shape[0], 0))], axis=1)

    def _mass_below(self, t):
        return self._chunked(self._mass_below_block, t)

    def _density_raw(self, t):
        return self._chunked(self._density_raw_block, t)

    def _mass_below_block(self, t):
        # int_{-inf}^t mu_i(s) ds = int_0^1 |cut_alpha intersect (-inf, t]| d alpha
        t = np.asarray(t, dtype=float)
        lo, up = self.lo[:, None, :], self.up[:, None, :]
        if self.bandwidth is None:
            length = np.clip(t.reshape(1, -1, 1) - lo, 0.0, up - lo)
            return integrate.trapezoid(length, self.alphas, axis=2)
        h = self.bandwidth
        z = t.reshape(1, -1, 1)
        # convolution of the cut indicator with N(0, h^2), integrated up to t
        def g(u):
            return u * stats.norm.cdf(u / h) + h * stats.norm.pdf(u / h)
        val = g(z - lo) - g(z - up)
        return integrate.trapezoid(val, self.alphas, axis=2)

    def _density_raw_block(self, t):
        t = np.asarray(t, dtype=float)
        lo, up = self.lo[:, None, :], self.up[:, None, :]
        z = t.reshape(1, -1, 1)
        if self.bandwidth is None:
            inside = ((z >= lo) & (z <= up)).astype(float)
            return integrate.trapezoid(inside, self.alphas, axis=2)
        h = self.bandwidth
        val = stats.norm.cdf((z - lo) / h) - stats.norm.cdf((z - up) / h)
        return integrate.trapezoid(val, self.alphas, axis=2)

    def pdf(self, t):
        """Estimated density at ``t``."""
        t = np.asarray(t, dtype=float)
        mass = np.where(self.areas > 0, self.areas, 1.0)
        raw = self._density_raw(t.ravel())
        if self.bandwidth is not None:
            # crisp observations: unit mass split by the kernel
            raw = np.where(self.areas[:, None] > 0, raw,
                           stats.norm.pdf((t.ravel()[None, :] - self.lo[:, :1]) / self.bandwidth)
                           / self.bandwidth)
        return (raw / mass[:, None]).mean(axis=0).reshape(t.shape)

    def cdf(self, t):
        """Estimated distribution function at ``t``."""
        t = np.asarray(t, dtype=float)
        mass = np.where(self.areas > 0, self.areas, 1.0)
        raw = self._mass_below(t.ravel())
        if self.bandwidth is not None:
            crisp = self.areas <= 0
            out = np.where(crisp[:, None],
                           stats.norm.cdf((t.ravel()[None, :] - self.lo[:, :1]) / self.bandwidth),
                           raw / mass[:, None])
            return out.mean(axis=0).reshape(t.shape)
        return (raw / mass[:, None]).mean(axis=0).reshape(t.shape)

    def ppf(self, q):
        """Quantiles of the estimated distribution (numerical inversion)."""
        q = np.atleast_1d(np.asarray(q, dtype=float))
        a = float(self.lo[:, 0].min())
        b = float(self.up[:, 0].max())
        if self.bandwidth is not None:
            a, b = a - 8 * self.bandwidth, b + 8 * self.bandwidth
        out = [optimize.brentq(lambda x, v=v: float(self.cdf(x)) - v, a, b) for v in q]
        return np.array(out)

    def mean(self):
        """Mean of the estimated density: the average centroid of the observations."""
        return float(self.sample.centroid.mean())

    def sample_values(self, size, seed=None):
        """Draw crisp values from the estimated density."""
        rng = np.random.default_rng(seed)
        idx = rng.integers(0, self.sample.n, size)
        # draw a level with density proportional to the cut length, then a point in the cut
        lengths = self.up - self.lo
        out = np.empty(size)
        for k, i in enumerate(idx):
            w = lengths[i]
            if w.sum() <= 0:
                out[k] = self.lo[i, 0]
            else:
                cw = np.concatenate([[0], np.cumsum(0.5 * (w[1:] + w[:-1]) * np.diff(self.alphas))])
                lev = np.interp(rng.uniform(0, cw[-1]), cw, self.alphas)
                lo = np.interp(lev, self.alphas, self.lo[i])
                up = np.interp(lev, self.alphas, self.up[i])
                out[k] = rng.uniform(lo, up)
            if self.bandwidth is not None:
                out[k] += rng.normal(0, self.bandwidth)
        return out


def _amh_rho(t):
    # Spearman's rho of the Ali-Mikhail-Haq copula, 12 int int C - 3 [Nelsen2006]
    if abs(t) < 1e-8:
        return 0.0
    u = np.linspace(0, 1, 401)
    U, V = np.meshgrid(u, u)
    C = U * V / (1 - t * (1 - U) * (1 - V))
    return 12 * integrate.trapezoid(integrate.trapezoid(C, u, axis=1), u) - 3


class FuzzyCopulaDensity:
    """Bivariate density from fuzzy pairs via a copula [Khalilpoor2026].

    Parameters
    ----------
    x, y : FuzzySample
        Paired fuzzy observations of the two variables.
    family : {"auto", "fgm", "amh", "gaussian"}
        Copula family; ``"auto"`` applies the paper's rule on ``theta``.
    """

    def __init__(self, x, y, family="auto", levels=_LEVELS):
        if x.n != y.n:
            raise ValueError("x and y must have the same length")
        self.fx, self.fy = FuzzyKDE(x, levels=levels), FuzzyKDE(y, levels=levels)
        r = [np.corrcoef(a, b)[0, 1] for a, b in
             ((x.core_midpoint, y.core_midpoint), (x.support[0], y.support[0]),
              (x.support[1], y.support[1]))]
        self.correlations = tuple(float(v) for v in r)
        self.theta = float(np.nanmean(r))
        th = self.theta
        if family == "auto":
            family = "fgm" if th < 0.15 else ("amh" if th < 0.33 else "gaussian")
            if th <= -1 / 3:
                family = "gaussian"
        self.family = family
        if family == "fgm":
            self.param = float(np.clip(3 * th, -1, 1))
        elif family == "amh":
            self.param = float(optimize.brentq(lambda t: _amh_rho(t) - min(th, 0.478), -0.999,
                                               0.999999))
        elif family == "gaussian":
            self.param = float(np.clip(2 * np.sin(np.pi * th / 6), -0.999, 0.999))
        else:
            raise ValueError("family must be 'auto', 'fgm', 'amh' or 'gaussian'")

    def copula_density(self, u, v):
        u = np.clip(np.asarray(u, float), 1e-12, 1 - 1e-12)
        v = np.clip(np.asarray(v, float), 1e-12, 1 - 1e-12)
        t = self.param
        if self.family == "fgm":
            return 1 + t * (1 - 2 * u) * (1 - 2 * v)
        if self.family == "amh":
            d = 1 - t * (1 - u) * (1 - v)
            return (1 + t * ((1 + u) * (1 + v) - 3) + t ** 2 * (1 - u) * (1 - v)) / d ** 3
        a, b = stats.norm.ppf(u), stats.norm.ppf(v)
        r = t
        return np.exp(-(r ** 2 * (a ** 2 + b ** 2) - 2 * r * a * b) / (2 * (1 - r ** 2))) / np.sqrt(
            1 - r ** 2)

    def copula_cdf(self, u, v):
        u, v = np.asarray(u, float), np.asarray(v, float)
        t = self.param
        if self.family == "fgm":
            return u * v * (1 + t * (1 - u) * (1 - v))
        if self.family == "amh":
            return u * v / (1 - t * (1 - u) * (1 - v))
        a = stats.norm.ppf(np.clip(u, 1e-12, 1 - 1e-12))
        b = stats.norm.ppf(np.clip(v, 1e-12, 1 - 1e-12))
        pts = np.stack(np.broadcast_arrays(a, b), axis=-1)
        return stats.multivariate_normal(cov=[[1, t], [t, 1]]).cdf(pts)

    def pdf(self, x, y):
        """Joint density ``c(F_X(x), F_Y(y)) f_X(x) f_Y(y)``."""
        x, y = np.broadcast_arrays(np.asarray(x, float), np.asarray(y, float))
        u, v = self.fx.cdf(x.ravel()), self.fy.cdf(y.ravel())
        out = self.copula_density(u, v) * self.fx.pdf(x.ravel()) * self.fy.pdf(y.ravel())
        return out.reshape(x.shape)

    def cdf(self, x, y):
        """Joint distribution function ``C(F_X(x), F_Y(y))``."""
        x, y = np.broadcast_arrays(np.asarray(x, float), np.asarray(y, float))
        return np.asarray(self.copula_cdf(self.fx.cdf(x.ravel()), self.fy.cdf(y.ravel()))).reshape(
            x.shape)
