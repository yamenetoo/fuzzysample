"""Metrics between fuzzy numbers, computed from alpha-cuts.

With mid(alpha) = (lower + upper) / 2 and spr(alpha) = (upper - lower) / 2:

* ``bertoluzza``  d_theta(A, B)^2 = int_0^1 [ (mid_A - mid_B)^2 + theta (spr_A - spr_B)^2 ] d alpha
  (Bertoluzza et al. 1995; mid/spread form of Trutschnig et al. 2009);
* ``rho2``        the L2 metric, d_theta with theta = 1
  (= sqrt of half the integral of squared endpoint differences);
* ``hausdorff_sup`` d_inf(A, B) = sup_alpha max(|lower_A - lower_B|, |upper_A - upper_B|);
* ``grzegorzewski`` the L_p family D_{p,q} on endpoints (Grzegorzewski 1998);
* ``signed_distance`` Yao & Wu (2000) signed distance;
* ``alpha_values`` and ``hesamian`` the alpha-value representation and the
  integral distance d_a of Hesamian (2020), with its fuzzy version
  ``hesamian_fuzzy``;
* ``generalized_difference``, ``fuzzy_abs`` and ``fuzzy_absolute_error``
  after Hesamian & Akbari (2018).

Every function works element-wise (A_i against B_i, with broadcasting of
length-1 samples) and integrates on a fine grid of levels.

References
----------
[DiamondKloeden1990] Diamond, P., & Kloeden, P. (1990). Metric spaces of fuzzy sets.
    Fuzzy Sets and Systems, 35(2), 241-249.
[Bertoluzza1995] Bertoluzza, C., Corral, N., & Salas, A. (1995). On a new class of
    distances between fuzzy numbers. Mathware & Soft Computing, 2(2), 71-84.
[Grzegorzewski1998] Grzegorzewski, P. (1998). Metrics and orders in space of fuzzy
    numbers. Fuzzy Sets and Systems, 97(1), 83-94.
[YaoWu2000] Yao, J.-S., & Wu, K. (2000). Ranking fuzzy numbers based on decomposition
    principle and signed distance. Fuzzy Sets and Systems, 116(2), 275-288.
[Trutschnig2009] Trutschnig, W., Gonzalez-Rodriguez, G., Colubi, A., & Gil, M. A.
    (2009). A new family of metrics for compact, convex (fuzzy) sets based on a
    generalized concept of mid and spread. Information Sciences, 179(23), 3964-3972.
[Hukuhara1967] Hukuhara, M. (1967). Integration des applications mesurables dont la
    valeur est un compact convexe. Funkcialaj Ekvacioj, 10, 205-223.
[Stefanini2010] Stefanini, L. (2010). A generalization of Hukuhara difference and
    division for interval and fuzzy arithmetic. Fuzzy Sets and Systems, 161(11),
    1564-1584.
[HesamianAkbari2018] Hesamian, G., & Akbari, M. G. (2018). Fuzzy absolute error distance
    measure based on a generalised difference operation. International Journal of
    Systems Science, 49(11), 2454-2462. https://doi.org/10.1080/00207721.2018.1505002
[Hesamian2020] Hesamian, G. (2020). A fuzzy distance measure for fuzzy numbers. Control
    and Optimization in Applied Mathematics, 5(1).
"""
from __future__ import annotations

import numpy as np
from scipy.integrate import trapezoid

from .arithmetic import _cuts, _levels, _result


def _check_lengths(a, b):
    na = a.n if hasattr(a, "n") else np.size(a)
    nb = b.n if hasattr(b, "n") else np.size(b)
    if na != nb and 1 not in (na, nb):
        raise ValueError(f"samples have lengths {na} and {nb}; they must be equal or one must be 1")


def _grid(a, b, levels):
    _check_lengths(a, b)
    al = _levels(a, b, levels=levels)
    (la, ua), (lb, ub) = _cuts(a, al), _cuts(b, al)
    return al, la, ua, lb, ub


def bertoluzza(a, b, theta=1.0 / 3.0, levels=401):
    """Bertoluzza-type mid/spread distance d_theta (theta > 0) [Bertoluzza1995; Trutschnig2009]."""
    al, la, ua, lb, ub = _grid(a, b, levels)
    dmid = (la + ua - lb - ub) / 2
    dspr = (ua - la - ub + lb) / 2
    return np.sqrt(trapezoid(dmid**2 + theta * dspr**2, al, axis=1))


def rho2(a, b, levels=401):
    """L2 metric between fuzzy numbers (d_theta with theta = 1) [DiamondKloeden1990]."""
    return bertoluzza(a, b, theta=1.0, levels=levels)


def hausdorff_sup(a, b, levels=401):
    """Supremum over alpha of the Hausdorff distance between the alpha-cuts [PuriRalescu1986]."""
    _, la, ua, lb, ub = _grid(a, b, levels)
    return np.max(np.maximum(np.abs(la - lb), np.abs(ua - ub)), axis=1)


def grzegorzewski(a, b, p=2.0, q=0.5, levels=401):
    """L_p distance D_{p,q} of Grzegorzewski (1998) on alpha-cut endpoints [Grzegorzewski1998].

    D_{p,q}(A, B) = [ (1 - q) int |A^L - B^L|^p + q int |A^U - B^U|^p ]^(1/p),
    1 <= p < inf, 0 <= q <= 1; p = inf gives
    max((1 - q) sup |A^L - B^L|, q sup |A^U - B^U|).
    """
    if not 0.0 <= q <= 1.0 or p < 1:
        raise ValueError("need p >= 1 and 0 <= q <= 1")
    al, la, ua, lb, ub = _grid(a, b, levels)
    dl, du = np.abs(la - lb), np.abs(ua - ub)
    if np.isinf(p):
        return np.maximum((1 - q) * dl.max(axis=1), q * du.max(axis=1))
    return ((1 - q) * trapezoid(dl**p, al, axis=1) + q * trapezoid(du**p, al, axis=1)) ** (1 / p)


def signed_distance(a, b, levels=401):
    """Signed distance of Yao & Wu (2000) [YaoWu2000]: 1/2 int (A^L + A^U - B^L - B^U) d alpha.

    Positive when A lies to the right of B; d(A, 0) ranks fuzzy numbers.
    """
    al, la, ua, lb, ub = _grid(a, b, levels)
    return 0.5 * trapezoid(la + ua - lb - ub, al, axis=1)


# ----------------------------------------------------------------------------
# alpha-values (Hesamian 2020; Hesamian & Akbari 2018)
# ----------------------------------------------------------------------------
def alpha_values(a, betas=None):
    """alpha-values of a fuzzy number: one non-decreasing function on [0, 1] [Hesamian2020].

    A_beta = A^L_{2 beta} for beta <= 1/2 and A^U_{2(1 - beta)} for beta >= 1/2,
    so A_0 and A_1 are the ends of the support and A_{1/2} the core.
    Returns (betas, values) with values of shape (n, len(betas)).
    """
    betas = np.linspace(0.0, 1.0, 801) if betas is None else np.asarray(betas, float)
    lev = np.where(betas <= 0.5, 2 * betas, 2 * (1 - betas))
    lev = np.clip(lev, 0.0, 1.0)
    uniq, inv = np.unique(lev, return_inverse=True)
    lo, up = _cuts(a, uniq)
    vals = np.where(betas <= 0.5, lo[:, inv], up[:, inv])
    return betas, vals


def _gl(m=64):
    x, w = np.polynomial.legendre.leggauss(m)
    return (x + 1) / 2, w / 2


def hesamian(a, b, nodes=64):
    """Crisp distance d_a of Hesamian (2020), Theorem 1 [Hesamian2020].

    d_a(A, B) = int_0^1 g(alpha) d alpha,
    g(alpha) = int_{alpha/2}^{1-alpha/2} |A_beta - B_beta| f_alpha(beta) d beta,
    with f_alpha the triangular density on (alpha/2, 1/2, 1 - alpha/2).
    Exchanging the integrals gives d_a = int_0^1 |A_beta - B_beta| w(beta) d beta
    with w(beta) = -4 beta - 2 log(1 - 2 beta) for beta < 1/2 (symmetric above);
    the log singularity is removed by beta = (1 - u^2)/2 and Gauss-Legendre.
    """
    _check_lengths(a, b)
    u, wu = _gl(nodes)
    s = u**2                                   # s = 1 - 2 beta  (left half)
    weight = (-2 * (1 - s) - 4 * np.log(u)) * u * wu   # w ds/2 with ds = 2u du
    beta = np.concatenate([(1 - s) / 2, (1 + s) / 2])
    _, va = alpha_values(a, beta)
    _, vb = alpha_values(b, beta)
    return np.abs(va - vb) @ np.concatenate([weight, weight])


def _g_matrix(betas, alphas):
    """Rows: discrete triangular densities on (alpha/2, 1/2, 1 - alpha/2)."""
    lo = alphas[:, None] / 2
    hi = 1 - lo
    dens = np.where(betas[None] <= 0.5, betas[None] - lo, hi - betas[None])
    dens = np.clip(dens, 0.0, None)
    step = np.gradient(betas)
    dens = dens * step[None]
    tot = dens.sum(axis=1, keepdims=True)
    centre = np.argmin(np.abs(betas - 0.5))
    point = np.zeros_like(dens)
    point[:, centre] = 1.0
    return np.where(tot > 1e-14, dens / np.where(tot > 0, tot, 1), point)


def hesamian_fuzzy(a, b, levels=101, grid=1601):
    """Fuzzy distance tilde d_a of Hesamian (2020), Lemma 2, as an AlphaCutSample [Hesamian2020].

    In alpha-values, (tilde d_a)_alpha is the average of g over [0, 2 alpha]
    (alpha <= 1/2) or over [2 alpha - 1, 1] (alpha >= 1/2), so its core is the
    crisp distance d_a and it reduces to |a - b| for crisp a, b. Nesting is
    enforced by running minima/maxima when g is not monotone.
    """
    _check_lengths(a, b)
    betas = np.linspace(0.0, 1.0, grid)
    _, va = alpha_values(a, betas)
    _, vb = alpha_values(b, betas)
    g_al = np.linspace(0.0, 1.0, grid)
    g = np.abs(va - vb) @ _g_matrix(betas, g_al).T          # (n, grid)
    cg = np.concatenate([np.zeros((g.shape[0], 1)),
                         np.cumsum((g[:, 1:] + g[:, :-1]) / 2 * np.diff(g_al), axis=1)], axis=1)
    gam = np.linspace(0.0, 1.0, levels)
    tot = cg[:, -1:]
    c_gam = np.stack([np.interp(gam, g_al, row) for row in cg])
    c_rev = np.stack([np.interp(1 - gam, g_al, row) for row in cg])
    with np.errstate(invalid="ignore", divide="ignore"):
        lower = np.where(gam > 0, c_gam / np.where(gam > 0, gam, 1), g[:, :1])
        upper = np.where(gam > 0, (tot - c_rev) / np.where(gam > 0, gam, 1), g[:, -1:])
    lower = np.maximum.accumulate(lower, axis=1)
    upper = np.minimum.accumulate(upper, axis=1)
    mid = np.minimum(lower[:, -1:], upper[:, -1:])
    lower, upper = np.minimum(lower, mid), np.maximum(upper, mid)
    return _result(gam, lower, upper)


def generalized_difference(a, b, levels=101, grid=1601):
    """Generalised difference A (-)_G B (Hesamian & Akbari 2018) as an AlphaCutSample
    [HesamianAkbari2018]; compare the (generalised) Hukuhara difference [Hukuhara1967;
    Stefanini2010].

    With f(beta) = A_beta - B_beta in alpha-values, the alpha-cut of A (-)_G B is
    [min f, max f] over beta in [alpha/2, 1 - alpha/2]: the alpha-values are
    inf_{beta in [alpha, 1-alpha]} f for alpha <= 1/2 and sup_{beta in [1-alpha, alpha]} f
    above. Unlike the (generalised) Hukuhara difference it always exists;
    A (-)_G A = 0, and A (-)_G B = A - b for crisp b.
    """
    _check_lengths(a, b)
    if grid % 2 == 0:
        grid += 1
    betas = np.linspace(0.0, 1.0, grid)
    _, va = alpha_values(a, betas)
    _, vb = alpha_values(b, betas)
    f = va - vb
    c = grid // 2
    left, right = f[:, c::-1], f[:, c:]
    run_min = np.minimum.accumulate(np.minimum(left, right), axis=1)   # k = 0..c
    run_max = np.maximum.accumulate(np.maximum(left, right), axis=1)
    half = np.linspace(0.0, 0.5, c + 1)          # distance of interval end from 1/2
    gam = np.linspace(0.0, 1.0, levels)
    k = (1 - gam) / 2                            # interval [gam/2, 1 - gam/2]
    lower = np.stack([np.interp(k, half, r) for r in run_min])
    upper = np.stack([np.interp(k, half, r) for r in run_max])
    return _result(gam, lower, upper)


def fuzzy_abs(a, levels=101):
    """Absolute value |A| by alpha-cuts: |[l, u]| = [max(0, l, -u), max(|l|, |u|)] [HesamianAkbari2018]."""
    al = _levels(a, levels=levels)
    lo, up = _cuts(a, al)
    lower = np.maximum(0.0, np.maximum(lo, -up))
    upper = np.maximum(np.abs(lo), np.abs(up))
    return _result(al, lower, upper)


def fuzzy_absolute_error(a, b, levels=101, grid=1601):
    """Fuzzy absolute error distance |A (-)_G B|, a fuzzy number [HesamianAkbari2018]."""
    return fuzzy_abs(generalized_difference(a, b, levels=levels, grid=grid), levels=levels)


METRICS = {
    "bertoluzza": bertoluzza,
    "rho2": rho2,
    "hausdorff_sup": hausdorff_sup,
    "grzegorzewski": grzegorzewski,
    "hesamian": hesamian,
}


def distance_matrix(a, b=None, metric="bertoluzza", **kwargs):
    """Matrix of distances between every A_i and every B_j (B defaults to A).

    ``metric`` is a name in ``METRICS`` or any function f(A, B) -> array.
    """
    b = a if b is None else b
    f = METRICS[metric] if isinstance(metric, str) else metric
    return np.stack([f(a[i : i + 1], b, **kwargs) for i in range(a.n)])
