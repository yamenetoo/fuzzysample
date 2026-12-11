"""Likelihood inference from fuzzy observations.

A fuzzy observation ``x~`` of a random variable ``X`` with density ``f(.; theta)``
is a fuzzy event, whose probability is Zadeh's [Zadeh1968]

    P(x~) = int mu(x) f(x; theta) dx = int_0^1 P_theta(L_alpha <= X <= U_alpha) d alpha,

the second form following from the alpha-cut (layer-cake) representation of
``mu``. The fuzzy-data likelihood of a sample is the product of these
probabilities [Denoeux2011]. :func:`fuzzy_mle` maximises it for any
continuous ``scipy.stats`` family, and :func:`fuzzy_em_normal` runs the EM
algorithm for the normal model, as in Parchami's papers on the EM algorithm
with fuzzy (non-precise) observations [ParchamiEM2019; ParchamiEM2023]:

* E-step: ``E[X^k | x~]`` = ``int x^k mu(x) f(x) dx / P(x~)``, k = 1, 2, computed
  from truncated-normal moments on every alpha-cut;
* M-step: ``mu = mean E[X]``, ``sigma^2 = mean E[X^2] - mu^2``.

Both maximise the same likelihood; the EM iterates increase it monotonically.

References
----------
[Zadeh1968] Zadeh, L. A. (1968). Probability measures of fuzzy events. Journal of
    Mathematical Analysis and Applications, 23(2), 421-427.
[Dempster1977] Dempster, A. P., Laird, N. M., & Rubin, D. B. (1977). Maximum likelihood
    from incomplete data via the EM algorithm. JRSS B, 39(1), 1-38.
[Denoeux2011] Denoeux, T. (2011). Maximum likelihood estimation from fuzzy data using the
    EM algorithm. Fuzzy Sets and Systems, 183(1), 72-91.
[ParchamiEM2019] Parchami, A. (2019). EM algorithm based on fuzzy observations. Fuzzy
    Systems and its Applications, 1(2), 35-44.
[ParchamiEM2023] Parchami, A. (2023). Implementation of EM algorithm based on non-precise
    observations. Journal of Mahani Mathematical Research, 12(2), 503-512.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy import integrate, optimize, stats

from .numbers import FuzzySample

__all__ = ["fuzzy_event_probability", "fuzzy_loglik", "fuzzy_mle", "fuzzy_em_normal",
           "EMResult"]

_LEVELS = 101


def _cuts(sample, levels):
    a = np.linspace(0.0, 1.0, levels)
    lo, up = sample.alpha_cut(a)
    return a, lo, up


def fuzzy_event_probability(dist, event, levels=_LEVELS):
    """Zadeh probability ``int mu dF`` of each fuzzy number in ``event`` under ``dist``.

    ``dist`` is a frozen ``scipy.stats`` distribution [Zadeh1968].
    """
    if not isinstance(event, FuzzySample):
        raise TypeError("event must be a fuzzy sample")
    a, lo, up = _cuts(event, levels)
    return integrate.trapezoid(dist.cdf(up) - dist.cdf(lo), a, axis=1)


def fuzzy_loglik(dist, sample, levels=_LEVELS):
    """Log-likelihood of a fuzzy sample under a frozen distribution [Denoeux2011].

    Observations with zero spread (crisp values) contribute ``log f(x)``.
    """
    a, lo, up = _cuts(sample, levels)
    width = up[:, 0] - lo[:, 0]
    crisp = width <= 1e-12 * (1 + np.abs(lo[:, 0]))
    out = np.empty(sample.n)
    if np.any(~crisp):
        p = integrate.trapezoid(dist.cdf(up[~crisp]) - dist.cdf(lo[~crisp]), a, axis=1)
        out[~crisp] = np.log(np.maximum(p, 1e-300))
    if np.any(crisp):
        out[crisp] = dist.logpdf(lo[crisp, 0])
    return float(out.sum())


def fuzzy_mle(family, sample, x0=None, levels=_LEVELS, positive=None):
    """Maximum likelihood estimate of a ``scipy.stats`` family from fuzzy data [Denoeux2011].

    ``family`` is an unfrozen continuous distribution (e.g. ``scipy.stats.norm``).
    ``x0`` are starting parameters in scipy order (shapes, loc, scale); by default
    the family's MLE fitted to the centroids. ``positive`` flags parameters that must
    stay positive (default: shapes and scale). Returns ``(params, loglik)``.
    """
    centres = sample.centroid
    if x0 is None:
        x0 = family.fit(centres)
    x0 = np.asarray(x0, dtype=float)
    k = x0.size
    if positive is None:
        nshape = k - 2
        positive = [True] * nshape + [False, True]
    positive = np.asarray(positive, bool)

    def unpack(z):
        return np.where(positive, np.exp(z), z)

    def nll(z):
        try:
            val = -fuzzy_loglik(family(*unpack(z)), sample, levels)
        except (ValueError, FloatingPointError):
            return np.inf
        return val if np.isfinite(val) else np.inf

    z0 = np.where(positive, np.log(np.maximum(x0, 1e-12)), x0)
    res = optimize.minimize(nll, z0, method="Nelder-Mead",
                            options={"xatol": 1e-9, "fatol": 1e-10, "maxiter": 20000})
    params = unpack(res.x)
    return params, -float(res.fun)


@dataclass
class EMResult:
    """Result of :func:`fuzzy_em_normal`."""

    mean: float
    sd: float
    loglik: list
    iterations: int
    converged: bool


def _trunc_moments(m, s, lo, up):
    # mass, first and second partial moments of N(m, s^2) on [lo, up]
    a, b = (lo - m) / s, (up - m) / s
    Pa, Pb = stats.norm.cdf(a), stats.norm.cdf(b)
    pa, pb = stats.norm.pdf(a), stats.norm.pdf(b)
    mass = Pb - Pa
    # int_a^b z phi = pa - pb ; int_a^b z^2 phi = mass + a pa - b pb
    z1 = pa - pb
    z2 = mass + np.where(np.isfinite(a), a * pa, 0.0) - np.where(np.isfinite(b), b * pb, 0.0)
    m1 = m * mass + s * z1
    m2 = m ** 2 * mass + 2 * m * s * z1 + s ** 2 * z2
    return mass, m1, m2


def fuzzy_em_normal(sample, mean=None, sd=None, tol=1e-9, max_iter=1000, levels=_LEVELS):
    """EM algorithm for a normal sample observed as fuzzy numbers [ParchamiEM2019; Denoeux2011].

    Returns an :class:`EMResult` with the estimates and the log-likelihood path.
    """
    a, lo, up = _cuts(sample, levels)
    c = sample.centroid
    m = float(np.mean(c)) if mean is None else float(mean)
    s = float(np.std(c, ddof=0)) if sd is None else float(sd)
    s = max(s, 1e-6)
    crisp = (up[:, 0] - lo[:, 0]) <= 1e-12 * (1 + np.abs(lo[:, 0]))
    path = []
    converged = False
    it = 0
    while it < max_iter:
        it += 1
        mass, m1, m2 = _trunc_moments(m, s, lo, up)
        P = np.maximum(integrate.trapezoid(mass, a, axis=1), 1e-300)
        e1 = integrate.trapezoid(m1, a, axis=1) / P
        e2 = integrate.trapezoid(m2, a, axis=1) / P
        x0 = lo[crisp, 0]
        e1[crisp], e2[crisp] = x0, x0 ** 2
        ll = float(np.sum(np.log(P[~crisp]))
                   + np.sum(stats.norm.logpdf(x0, m, s)))
        path.append(ll)
        m_new = float(e1.mean())
        s_new = float(np.sqrt(max(e2.mean() - m_new ** 2, 1e-24)))
        done = abs(m_new - m) < tol * (1 + abs(m)) and abs(s_new - s) < tol * (1 + s)
        m, s = m_new, s_new
        if done:
            converged = True
            break
    return EMResult(m, s, path, it, converged)
