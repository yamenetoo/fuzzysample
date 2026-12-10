"""Metrics between fuzzy numbers, computed from alpha-cuts.

With mid(alpha) = (lower + upper) / 2 and spr(alpha) = (upper - lower) / 2:

* ``bertoluzza``  d_theta(A, B)^2 = int_0^1 [ (mid_A - mid_B)^2 + theta (spr_A - spr_B)^2 ] d alpha
  (Bertoluzza et al. 1995; mid/spread form of Trutschnig et al. 2009);
* ``rho2``        the L2 metric, d_theta with theta = 1
  (= sqrt of half the integral of squared endpoint differences);
* ``hausdorff_sup`` d_inf(A, B) = sup_alpha max(|lower_A - lower_B|, |upper_A - upper_B|).

Every function works element-wise (A_i against B_i, with broadcasting of
length-1 samples) and integrates on a fine grid of levels.
"""
from __future__ import annotations

import numpy as np
from scipy.integrate import trapezoid

from .arithmetic import _cuts, _levels


def _grid(a, b, levels):
    al = _levels(a, b, levels=levels)
    (la, ua), (lb, ub) = _cuts(a, al), _cuts(b, al)
    return al, la, ua, lb, ub


def bertoluzza(a, b, theta=1.0 / 3.0, levels=401):
    """Bertoluzza-type mid/spread distance d_theta (theta > 0)."""
    al, la, ua, lb, ub = _grid(a, b, levels)
    dmid = (la + ua - lb - ub) / 2
    dspr = (ua - la - ub + lb) / 2
    return np.sqrt(trapezoid(dmid**2 + theta * dspr**2, al, axis=1))


def rho2(a, b, levels=401):
    """L2 metric between fuzzy numbers (d_theta with theta = 1)."""
    return bertoluzza(a, b, theta=1.0, levels=levels)


def hausdorff_sup(a, b, levels=401):
    """Supremum over alpha of the Hausdorff distance between the alpha-cuts."""
    _, la, ua, lb, ub = _grid(a, b, levels)
    return np.max(np.maximum(np.abs(la - lb), np.abs(ua - ub)), axis=1)


def distance_matrix(a, b=None, metric="bertoluzza", **kwargs):
    """Matrix of distances between every A_i and every B_j (B defaults to A)."""
    b = a if b is None else b
    f = {"bertoluzza": bertoluzza, "rho2": rho2, "hausdorff_sup": hausdorff_sup}[metric] \
        if isinstance(metric, str) else metric
    return np.stack([f(a[i : i + 1], b, **kwargs) for i in range(a.n)])
