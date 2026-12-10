"""Ranking fuzzy numbers.

A ranking index maps each fuzzy number to a real number; numbers are then
ordered by the index. Indices available in :func:`ranking_index`:

``"yager"``
    Yager's index Y(A) = int_0^1 (A_alpha^L + A_alpha^U)/2 d alpha [Yager1981].
    It coincides with the signed distance of A from 0 [YaoWu2000] and with the
    Dubois-Prade expected value.
``"centroid"``
    x-coordinate of the centroid of the area under the membership function.
``"cheng"``
    Cheng's distance index sqrt(x0^2 + y0^2), with (x0, y0) the centroid
    [Cheng1998]; y0 = int alpha w(alpha) d alpha / int w(alpha) d alpha,
    w the width of the alpha-cut (y0 = 1/2 for a crisp number).
``"liou_wang"``
    Total integral value lambda * int A^U + (1 - lambda) * int A^L with an
    index of optimism ``lam`` in [0, 1] [LiouWang1992].
``"abbasbandy_asady"``
    Sign distance s_p(A) = sign(int (A^L + A^U)) (int |A^L|^p + |A^U|^p)^(1/p)
    [AbbasbandyAsady2006]; ``p`` defaults to 2.
``"chen"``
    Chen's maximizing and minimizing sets [Chen1985]: U_T = (U_R + 1 - U_L)/2,
    with x_min, x_max taken over the whole sample (so the index depends on the
    other numbers being ranked) and exponent ``k`` (default 1).
``"value"``
    Delgado-Vila-Voxman value, int 2 alpha (A^L + A^U)/2 d alpha.

The pairwise :func:`possibility` degree Pos(A >= B) [DuboisPrade1983] does not
reduce to an index; :func:`preference_matrix` collects it for a whole sample.

References
----------
[Yager1981] Yager, R. R. (1981). A procedure for ordering fuzzy subsets of the unit
    interval. Information Sciences, 24(2), 143-161.
[YaoWu2000] Yao, J.-S., & Wu, K. (2000). Ranking fuzzy numbers based on decomposition
    principle and signed distance. Fuzzy Sets and Systems, 116(2), 275-288.
[Cheng1998] Cheng, C.-H. (1998). A new approach for ranking fuzzy numbers by distance
    method. Fuzzy Sets and Systems, 95(3), 307-317.
[LiouWang1992] Liou, T.-S., & Wang, M.-J. J. (1992). Ranking fuzzy numbers with
    integral value. Fuzzy Sets and Systems, 50(3), 247-255.
[AbbasbandyAsady2006] Abbasbandy, S., & Asady, B. (2006). Ranking of fuzzy numbers by
    sign distance. Information Sciences, 176(16), 2405-2416.
[Chen1985] Chen, S.-H. (1985). Ranking fuzzy numbers with maximizing set and
    minimizing set. Fuzzy Sets and Systems, 17(2), 113-129.
[DuboisPrade1983] Dubois, D., & Prade, H. (1983). Ranking fuzzy numbers in the setting
    of possibility theory. Information Sciences, 30(3), 183-224.
[DelgadoVilaVoxman1998] Delgado, M., Vila, M. A., & Voxman, W. (1998). On a canonical
    representation of fuzzy numbers. Fuzzy Sets and Systems, 93(1), 125-135.
"""
from __future__ import annotations

import numpy as np
from scipy.integrate import trapezoid
from scipy.stats import rankdata

from .arithmetic import _cuts
from .distances import _check_lengths
from .numbers import FuzzySample

_LEVELS = np.linspace(0.0, 1.0, 401)


def _ends(a, levels=_LEVELS):
    if not isinstance(a, FuzzySample):
        raise TypeError("expected a fuzzy sample")
    return a.alpha_cut(levels)


def _yager(a):
    lo, up = _ends(a)
    return trapezoid(0.5 * (lo + up), _LEVELS, axis=1)


def _centroid(a):
    return np.asarray(a.centroid, dtype=float)


def _y_centroid(a):
    lo, up = _ends(a)
    w = up - lo
    den = trapezoid(w, _LEVELS, axis=1)
    num = trapezoid(_LEVELS * w, _LEVELS, axis=1)
    with np.errstate(invalid="ignore", divide="ignore"):
        y = num / den
    return np.where(den > 0, y, 0.5)


def _cheng(a):
    return np.hypot(_centroid(a), _y_centroid(a))


def _liou_wang(a, lam=0.5):
    if not 0.0 <= lam <= 1.0:
        raise ValueError("lam (index of optimism) must lie in [0, 1]")
    lo, up = _ends(a)
    return lam * trapezoid(up, _LEVELS, axis=1) + (1 - lam) * trapezoid(lo, _LEVELS, axis=1)


def _abbasbandy_asady(a, p=2.0):
    if p < 1:
        raise ValueError("p must be >= 1")
    lo, up = _ends(a)
    mag = trapezoid(np.abs(lo) ** p + np.abs(up) ** p, _LEVELS, axis=1) ** (1.0 / p)
    return np.sign(trapezoid(lo + up, _LEVELS, axis=1)) * mag


def _chen(a, k=1.0):
    lo, up = _ends(a)
    xmin, xmax = lo.min(), up.max()
    if xmax == xmin:
        return np.full(a.n, 0.5)
    alpha = _LEVELS[None, :]
    mu_max = ((up - xmin) / (xmax - xmin)) ** k           # maximizing set on the right ends
    mu_min = ((xmax - lo) / (xmax - xmin)) ** k           # minimizing set on the left ends
    u_r = np.max(np.minimum(alpha, mu_max), axis=1)
    u_l = np.max(np.minimum(alpha, mu_min), axis=1)
    return 0.5 * (u_r + 1.0 - u_l)


def _value(a):
    return np.asarray(a.value, dtype=float)


METHODS = {
    "yager": _yager,
    "signed_distance": _yager,
    "centroid": _centroid,
    "cheng": _cheng,
    "liou_wang": _liou_wang,
    "abbasbandy_asady": _abbasbandy_asady,
    "chen": _chen,
    "value": _value,
}


def ranking_index(sample, method="yager", **kwargs):
    """Ranking index of every number in ``sample`` (larger index = larger number).

    ``method`` is a name in :data:`METHODS` (see the module docstring) or a
    callable ``f(sample) -> array``. Extra keywords: ``lam`` for
    ``"liou_wang"``, ``p`` for ``"abbasbandy_asady"``, ``k`` for ``"chen"``.
    [Yager1981; Cheng1998; LiouWang1992; AbbasbandyAsady2006; Chen1985]
    """
    if callable(method):
        return np.asarray(method(sample, **kwargs), dtype=float)
    try:
        f = METHODS[method]
    except KeyError:
        raise ValueError(f"unknown method {method!r}; choose from {sorted(METHODS)}") from None
    return f(sample, **kwargs)


def rank(sample, method="yager", descending=False, **kwargs):
    """Ranks 1..n of the numbers (ties get the average rank); ``descending`` puts the largest first."""
    idx = ranking_index(sample, method, **kwargs)
    return rankdata(-idx if descending else idx)


def argsort(sample, method="yager", descending=False, **kwargs):
    """Indices that sort the sample by the chosen ranking index."""
    idx = ranking_index(sample, method, **kwargs)
    order = np.argsort(idx, kind="stable")
    return order[::-1] if descending else order


def sort(sample, method="yager", descending=False, **kwargs):
    """The sample reordered by the chosen ranking index."""
    return sample[argsort(sample, method, descending, **kwargs)]


def compare(a, b, method="yager", tol=1e-12, **kwargs):
    """Element-wise comparison: +1 where A > B, -1 where A < B, 0 for ties.

    For ``"chen"`` the reference set x_min, x_max is taken over A and B together.
    """
    _check_lengths(a, b)
    if method == "chen":
        from .numbers import concat

        n = a.n
        both = concat([a, b])
        idx = ranking_index(both, method, **kwargs)
        ia, ib = idx[:n], idx[n:]
    else:
        ia, ib = ranking_index(a, method, **kwargs), ranking_index(b, method, **kwargs)
    d = ia - ib
    return np.where(np.abs(d) <= tol, 0, np.sign(d)).astype(int)


def possibility(a, b, levels=401):
    """Possibility degree Pos(A >= B) = sup{alpha : A^U_alpha >= B^L_alpha} [DuboisPrade1983].

    Equals 1 when the core of A is not to the left of the core of B. The
    necessity of strict dominance is ``1 - possibility(b, a)``.
    """
    _check_lengths(a, b)
    al = np.linspace(0.0, 1.0, levels)
    _, ua = _cuts(a, al)
    lb, _ = _cuts(b, al)
    ok = ua >= lb
    # ok is monotone in alpha (true up to a level); the sup is the last true level
    any_ok = ok.any(axis=1)
    last = levels - 1 - np.argmax(ok[:, ::-1], axis=1)
    out = np.where(any_ok, al[last], 0.0)
    if not any_ok.all() or (out < 1).any():
        # refine the crossing linearly between grid levels
        k = np.clip(last, 0, levels - 2)
        d0 = (ua - lb)[np.arange(ok.shape[0]), k]
        d1 = (ua - lb)[np.arange(ok.shape[0]), k + 1]
        with np.errstate(invalid="ignore", divide="ignore"):
            t = np.where(d0 != d1, d0 / (d0 - d1), 0.0)
        refined = al[k] + np.clip(t, 0, 1) * (al[k + 1] - al[k])
        out = np.where(any_ok & (out < 1), refined, out)
    return out


def preference_matrix(sample, levels=401):
    """Matrix P with P[i, j] = Pos(A_i >= A_j) for every pair in the sample [DuboisPrade1983]."""
    n = sample.n
    P = np.empty((n, n))
    for i in range(n):
        P[i] = possibility(sample[[i] * n], sample, levels=levels)
    return P
