"""Exact distributional results for the fuzzy-parameter quantile transform.

For X~ = Q(U; Theta~) (see :func:`fuzzysample.fuzzy_parameter`) and a family
whose quantile function is monotone in every parameter, with a direction that
does not depend on u, docs/theory.md (Theorem 4) shows

    P(x in X~_alpha)  = F(x; theta_alpha^L) - F(x; theta_alpha^U),
    E[mu_X~(x)]        = int_0^1 [F(x; theta_alpha^L) - F(x; theta_alpha^U)] d alpha,

where theta_alpha^L (theta_alpha^U) is the corner of the parameter cut that
gives the lowest (highest) quantile. The lower and upper endpoints of
X~_alpha follow F(theta_alpha^L) and F(theta_alpha^U) exactly.

References
----------
[Zadeh1975] Zadeh, L. A. (1975). The concept of a linguistic variable and its
    application to approximate reasoning - I. Information Sciences, 8(3), 199-249.
[Nguyen1978] Nguyen, H. T. (1978). A note on the extension principle for fuzzy sets.
    Journal of Mathematical Analysis and Applications, 64(2), 369-380.
"""
from __future__ import annotations

import itertools

import numpy as np
from scipy import stats
from scipy.integrate import trapezoid

from .generators import _param_cut


def extreme_parameters(family, params, alphas, check=(0.05, 0.5, 0.95)):
    """Corners theta^L(alpha), theta^U(alpha) of the parameter cuts.

    Returns two dicts mapping parameter names to arrays over ``alphas``.
    Raises ValueError when the minimising corner changes with u, i.e. when the
    exact results above do not apply.
    """
    if isinstance(family, str):
        family = getattr(stats, family)
    alphas = np.asarray(alphas, dtype=float)
    cuts = {k: _param_cut(v, alphas) for k, v in params.items()}
    names = list(cuts)
    corners = list(itertools.product(*[(0, 1) if cuts[k][2] else (0,) for k in names]))

    def corner_values(c):
        return {k: (cuts[k][0] if t == 0 else cuts[k][1]) for k, t in zip(names, c, strict=False)}

    lo_idx = hi_idx = None
    for u in check:
        q = np.stack([family.ppf(u, **corner_values(c)) for c in corners])  # (corners, K)
        li, hi = q.argmin(axis=0), q.argmax(axis=0)
        # ties (e.g. at alpha = 1) are harmless; compare only where cut is non-degenerate
        if lo_idx is None:
            lo_idx, hi_idx = li, hi
        else:
            spread = q.max(axis=0) - q.min(axis=0) > 1e-12
            if np.any((li != lo_idx)[spread]) or np.any((hi != hi_idx)[spread]):
                raise ValueError("the extreme corner depends on u: the quantile function "
                                 "is not monotone in a u-independent direction")
    def pick(idx):
        return {k: np.array([corner_values(corners[i])[k][j] for j, i in enumerate(idx)])
                            for k in names}
    return pick(lo_idx), pick(hi_idx)


def coverage_probability(x, alpha, family, params):
    """P(x in X~_alpha) = F(x; theta^L) - F(x; theta^U) for scalar alpha, array x."""
    if isinstance(family, str):
        family = getattr(stats, family)
    lo, hi = extreme_parameters(family, params, np.atleast_1d(alpha))
    x = np.asarray(x, dtype=float)
    return (family.cdf(x, **{k: v[0] for k, v in lo.items()})
            - family.cdf(x, **{k: v[0] for k, v in hi.items()}))


def expected_membership(x, family, params, levels=201):
    """E[mu_X~(x)]: the mean membership function of X~ = Q(U; Theta~) (docs/theory.md, Theorem 4)."""
    if isinstance(family, str):
        family = getattr(stats, family)
    alphas = np.linspace(0, 1, levels)
    lo, hi = extreme_parameters(family, params, alphas)
    x = np.asarray(x, dtype=float)[..., None]
    diff = (family.cdf(x, **{k: v for k, v in lo.items()})
            - family.cdf(x, **{k: v for k, v in hi.items()}))
    return trapezoid(diff, alphas, axis=-1)


def endpoint_distribution(family, params, alpha, side="lower"):
    """Frozen scipy distribution of the lower or upper endpoint of X~_alpha."""
    if isinstance(family, str):
        family = getattr(stats, family)
    lo, hi = extreme_parameters(family, params, np.atleast_1d(alpha))
    chosen = lo if side == "lower" else hi
    return family(**{k: float(v[0]) for k, v in chosen.items()})
