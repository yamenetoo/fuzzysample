"""Checks that a generated fuzzy sample does what it claims.
References
----------
[Virtanen2020] Virtanen, P., et al. (2020). SciPy 1.0: Fundamental algorithms for
    scientific computing in Python. Nature Methods, 17, 261-272.
"""
from __future__ import annotations

import numpy as np
from scipy import stats


def is_nested(sample, alphas=101, tol=1e-9):
    """True if every number's alpha-cuts shrink as alpha grows and the core is non-empty."""
    lo, up = sample.alpha_cut(np.linspace(0, 1, alphas))
    scale = tol * (1 + np.abs(lo).max() + np.abs(up).max())
    return bool(np.all(np.diff(lo, axis=1) >= -scale)
                and np.all(np.diff(up, axis=1) <= scale)
                and np.all(lo[:, -1] <= up[:, -1] + scale))


def coverage(sample):
    """Share of origins lying in the support and in the core of their fuzzy number."""
    if sample.origin is None:
        raise ValueError("this sample has no origin")
    x = sample.origin
    slo, sup = sample.support
    clo, cup = sample.core
    return {"support": float(np.mean((slo <= x) & (x <= sup))),
            "core": float(np.mean((clo <= x) & (x <= cup)))}


def ks_check(sample, dist, characteristic="centroid", dist_params=None):
    """Kolmogorov-Smirnov test of a characteristic of the sample against F.

    ``dist`` is a frozen scipy distribution or a name with ``dist_params``.
    """
    if isinstance(dist, str):
        dist = getattr(stats, dist)(**(dist_params or {}))
    values = sample.characteristic(characteristic)
    return stats.kstest(values, dist.cdf)
