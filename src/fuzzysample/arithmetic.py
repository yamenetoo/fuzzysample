"""Element-wise fuzzy arithmetic by alpha-cuts (Zadeh's extension principle).

All operations act number by number: (A + B)_i = A_i + B_i. A sample of
length 1 is broadcast against a sample of length n, and crisp scalars or
arrays of length n are accepted wherever a fuzzy operand is.

LR results are kept in closed LR form when that is exact (sums of LR numbers
with equal shape exponents, scaling, negation); otherwise the result is an
:class:`~fuzzysample.numbers.AlphaCutSample` on a fine grid of levels.

References
----------
[Zadeh1975] Zadeh, L. A. (1975). The concept of a linguistic variable and its
    application to approximate reasoning - I. Information Sciences, 8(3), 199-249.
[Nguyen1978] Nguyen, H. T. (1978). A note on the extension principle for fuzzy sets.
    Journal of Mathematical Analysis and Applications, 64(2), 369-380.
[DuboisPrade1978] Dubois, D., & Prade, H. (1978). Operations on fuzzy numbers.
    International Journal of Systems Science, 9(6), 613-626.
"""
from __future__ import annotations

import numpy as np

from .numbers import AlphaCutSample, FuzzySample, LRSample

DEFAULT_LEVELS = 101


def _levels(*operands, levels=DEFAULT_LEVELS):
    a = np.linspace(0.0, 1.0, levels)
    for op in operands:
        if isinstance(op, AlphaCutSample):
            a = np.union1d(a, op.alphas)
    return a


def _cuts(x, alphas):
    """Alpha-cuts of a fuzzy or crisp operand as (lower, upper) arrays of shape (n or 1, K)."""
    if isinstance(x, FuzzySample):
        return x.alpha_cut(alphas)
    v = np.atleast_1d(np.asarray(x, dtype=float))[:, None]
    v = np.broadcast_to(v, (v.shape[0], alphas.size))
    return v, v


def _origin(x):
    return x.origin if isinstance(x, FuzzySample) else None


def _result(alphas, lo, up, origin=None):
    lo, up = np.broadcast_arrays(lo, up)
    return AlphaCutSample(alphas, lo.copy(), up.copy(), origin=origin)


def add(a, b):
    """A + B for fuzzy or crisp operands."""
    if not isinstance(a, FuzzySample):
        a, b = b, a
    if not isinstance(b, FuzzySample):  # translation keeps the representation
        return a.shift(np.asarray(b, dtype=float))
    if (isinstance(a, LRSample) and isinstance(b, LRSample)
            and np.array_equal(*np.broadcast_arrays(a.left_shape, b.left_shape))
            and np.array_equal(*np.broadcast_arrays(a.right_shape, b.right_shape))):
        return LRSample(a.core_lower + b.core_lower, a.core_upper + b.core_upper,
                        a.left_spread + b.left_spread, a.right_spread + b.right_spread,
                        np.broadcast_arrays(a.left_shape, b.left_shape)[0],
                        np.broadcast_arrays(a.right_shape, b.right_shape)[0])
    al = _levels(a, b)
    (la, ua), (lb, ub) = _cuts(a, al), _cuts(b, al)
    return _result(al, la + lb, ua + ub)


def neg(a):
    """-A."""
    if not isinstance(a, FuzzySample):
        return -np.asarray(a, dtype=float)
    o = None if a.origin is None else -a.origin
    if isinstance(a, LRSample):
        return LRSample(-a.core_upper, -a.core_lower, a.right_spread, a.left_spread,
                        a.right_shape, a.left_shape, origin=o)
    return AlphaCutSample(a.alphas, -a.upper, -a.lower, origin=o)


def mul(a, b):
    """A * B. Crisp factors scale; fuzzy factors use the four endpoint products [DuboisPrade1978]."""
    if not isinstance(a, FuzzySample):
        a, b = b, a
    if not isinstance(b, FuzzySample):
        c = np.asarray(b, dtype=float)
        o = None if a.origin is None else a.origin * c
        if isinstance(a, LRSample) and np.all(c >= 0):
            return LRSample(a.core_lower * c, a.core_upper * c, a.left_spread * c,
                            a.right_spread * c, a.left_shape, a.right_shape, origin=o)
        if isinstance(a, LRSample) and np.all(c <= 0):
            out = neg(mul(a, -c))
            out.origin = o
            return out
        al = _levels(a)
        lo, up = a.alpha_cut(al)
        c = np.atleast_1d(c)[:, None]
        return _result(al, np.minimum(c * lo, c * up), np.maximum(c * lo, c * up), o)
    al = _levels(a, b)
    (la, ua), (lb, ub) = _cuts(a, al), _cuts(b, al)
    p = np.stack(np.broadcast_arrays(la * lb, la * ub, ua * lb, ua * ub))
    return _result(al, p.min(axis=0), p.max(axis=0))


def reciprocal(a, levels=DEFAULT_LEVELS):
    """1 / A; the support of every A_i must exclude 0."""
    al = _levels(a, levels=levels)
    lo, up = _cuts(a, al)
    if np.any((lo[:, 0] <= 0) & (up[:, 0] >= 0)):
        raise ZeroDivisionError("a divisor's support contains 0")
    o = None if _origin(a) is None else 1.0 / a.origin
    return _result(al, 1.0 / up, 1.0 / lo, o)


def div(a, b):
    """A / B (the support of every B_i must exclude 0)."""
    if not isinstance(b, FuzzySample):
        return mul(a, 1.0 / np.asarray(b, dtype=float))
    return mul(a, reciprocal(b))


def apply(a, func, increasing=True, levels=DEFAULT_LEVELS):
    """f(A) for a continuous monotone f, applied cut by cut [Nguyen1978].

    For an increasing f the cut is [f(lower), f(upper)]; for a decreasing f
    it is [f(upper), f(lower)].
    """
    al = _levels(a, levels=levels)
    lo, up = a.alpha_cut(al)
    with np.errstate(invalid="ignore", divide="ignore"):
        flo, fup = func(lo), func(up)
    if not (np.all(np.isfinite(flo)) and np.all(np.isfinite(fup))):
        raise ValueError("the function is not finite on the support of every number "
                         "(e.g. log of a number whose support contains values <= 0)")
    o = None if a.origin is None else func(a.origin)
    return _result(al, flo, fup, o) if increasing else _result(al, fup, flo, o)


def minimum(a, b):
    """Element-wise fuzzy minimum (cut-wise min of endpoints)."""
    al = _levels(a, b)
    (la, ua), (lb, ub) = _cuts(a, al), _cuts(b, al)
    return _result(al, np.minimum(la, lb), np.minimum(ua, ub))


def maximum(a, b):
    """Element-wise fuzzy maximum (cut-wise max of endpoints)."""
    al = _levels(a, b)
    (la, ua), (lb, ub) = _cuts(a, al), _cuts(b, al)
    return _result(al, np.maximum(la, lb), np.maximum(ua, ub))
