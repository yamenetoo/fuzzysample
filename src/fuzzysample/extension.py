"""Zadeh's extension principle for functions of several fuzzy numbers.

``extend(f, A, B, ...)`` returns the fuzzy number ``f(A, B, ...)`` whose
alpha-cut is the range of ``f`` over the box ``A_alpha x B_alpha x ...``
[Zadeh1975; Nguyen1978]. This is the computation behind the fuzzy-number
calculator of Parchami (2019) and the R packages ``FuzzyNumbers.Ext.2`` and
``Calculator.LR.FNs`` [ParchamiCalculator2019; ParchamiPackages2017]: any
continuous crisp function, monotone or not, is applied to fuzzy arguments.

When ``f`` is known to be monotone in every argument, pass ``monotone`` (a
sequence of +1 / -1, one per argument): the cut ends are then exact and cheap.
Otherwise the range over each box is found by evaluating ``f`` on a regular
grid that includes all vertices (``grid`` points per argument) and, by
default, polishing the extreme grid points with a bounded optimiser.

References
----------
[Zadeh1975] Zadeh, L. A. (1975). The concept of a linguistic variable and its
    application to approximate reasoning - I. Information Sciences, 8(3), 199-249.
[Nguyen1978] Nguyen, H. T. (1978). A note on the extension principle for fuzzy sets.
    Journal of Mathematical Analysis and Applications, 64(2), 369-380.
[ParchamiCalculator2019] Parchami, A. (2019). Calculator for fuzzy numbers. Complex &
    Intelligent Systems, 5(3), 331-342.
[ParchamiPackages2017] Parchami, A. (2017). FPV, Fuzzy.p.value and FuzzyNumbers.Ext.2.
    R packages, CRAN.
"""
from __future__ import annotations

import itertools

import numpy as np
from scipy import optimize

from .numbers import AlphaCutSample, FuzzySample

__all__ = ["extend", "interval_range"]


def _operand_cuts(x, alphas):
    if isinstance(x, FuzzySample):
        return x.alpha_cut(alphas)
    v = np.atleast_1d(np.asarray(x, dtype=float))[:, None]
    v = np.broadcast_to(v, (v.shape[0], alphas.size))
    return v, v


def interval_range(func, lows, highs, monotone=None, grid=7, polish=True):
    """Range ``[min, max]`` of ``func`` over boxes ``prod [lows[j], highs[j]]``.

    ``lows`` and ``highs`` are sequences (one per argument) of equal-shape arrays;
    ``func`` must accept and broadcast arrays. Returns ``(lower, upper)`` arrays.
    """
    k = len(lows)
    lows = [np.asarray(v, dtype=float) for v in lows]
    highs = [np.asarray(v, dtype=float) for v in highs]
    if monotone is not None:
        if len(monotone) != k:
            raise ValueError("monotone needs one entry (+1 or -1) per argument")
        at_min = [lo if s > 0 else hi for lo, hi, s in zip(lows, highs, monotone, strict=True)]
        at_max = [hi if s > 0 else lo for lo, hi, s in zip(lows, highs, monotone, strict=True)]
        f1, f2 = np.asarray(func(*at_min), float), np.asarray(func(*at_max), float)
        return np.minimum(f1, f2), np.maximum(f1, f2)
    ts = np.linspace(0.0, 1.0, max(int(grid), 2))
    shape = np.broadcast(*lows, *highs).shape
    lo_b = [np.broadcast_to(v, shape) for v in lows]
    hi_b = [np.broadcast_to(v, shape) for v in highs]
    best_lo = np.full(shape, np.inf)
    best_hi = np.full(shape, -np.inf)
    arg_lo = np.zeros(shape + (k,))
    arg_hi = np.zeros(shape + (k,))
    for combo in itertools.product(ts, repeat=k):
        pts = [lo + t * (hi - lo) for lo, hi, t in zip(lo_b, hi_b, combo, strict=True)]
        val = np.broadcast_to(np.asarray(func(*pts), dtype=float), shape)
        m = val < best_lo
        best_lo = np.where(m, val, best_lo)
        arg_lo[m] = np.asarray(combo)
        m = val > best_hi
        best_hi = np.where(m, val, best_hi)
        arg_hi[m] = np.asarray(combo)
    if polish:
        flat_lo, flat_hi = best_lo.reshape(-1), best_hi.reshape(-1)
        L = np.stack([v.reshape(-1) for v in lo_b], axis=1)
        H = np.stack([v.reshape(-1) for v in hi_b], axis=1)
        a_lo, a_hi = arg_lo.reshape(-1, k), arg_hi.reshape(-1, k)
        for i in range(flat_lo.size):
            width = H[i] - L[i]
            if not np.any(width > 0):
                continue
            bounds = list(zip(L[i], H[i], strict=True))
            for sign, start, store in ((1.0, a_lo[i], flat_lo), (-1.0, a_hi[i], flat_hi)):
                x0 = L[i] + start * width
                res = optimize.minimize(lambda z, sg=sign: sg * float(func(*z)), x0, method="L-BFGS-B",
                                        bounds=bounds)
                if res.success or np.isfinite(res.fun):
                    cand = sign * float(res.fun)
                    store[i] = min(store[i], cand) if sign > 0 else max(store[i], cand)
        best_lo, best_hi = flat_lo.reshape(shape), flat_hi.reshape(shape)
    return best_lo, best_hi


def extend(func, *operands, levels=51, monotone=None, grid=7, polish=None):
    """Apply a crisp function to fuzzy (or crisp) operands by the extension principle.

    Parameters
    ----------
    func : callable
        Function of ``len(operands)`` real arguments; it must broadcast over arrays.
    *operands : FuzzySample or array_like
        Fuzzy samples (of length n, or 1 to broadcast) and crisp scalars or arrays.
    levels : int or array_like
        Number of equally spaced alpha levels in [0, 1], or the levels themselves.
    monotone : sequence of {+1, -1}, optional
        Direction in which ``func`` moves with each argument; exact and fast when known.
    grid : int
        Grid points per argument for the general (non-monotone) search.
    polish : bool, optional
        Refine the grid extremes with L-BFGS-B. Defaults to True when there are at
        most 600 (number, level) boxes, False above (the grid alone is then used).

    Returns
    -------
    AlphaCutSample
        The fuzzy values ``func(A_i, B_i, ...)``, i = 1..n, with nested alpha-cuts.

    Examples
    --------
    >>> import fuzzysample as fs
    >>> A, B = fs.triangular(1, 2, 3), fs.triangular(-1, 0, 1)
    >>> C = fs.extend(lambda a, b: a * a + b, A, B)   # [ParchamiCalculator2019]
    """
    if not operands:
        raise ValueError("extend needs at least one operand")
    alphas = np.linspace(0.0, 1.0, levels) if np.ndim(levels) == 0 else np.asarray(levels, float)
    for op in operands:
        if isinstance(op, AlphaCutSample):
            alphas = np.union1d(alphas, op.alphas)
    cuts = [_operand_cuts(op, alphas) for op in operands]
    n = max(c[0].shape[0] for c in cuts)
    for c in cuts:
        if c[0].shape[0] not in (1, n):
            raise ValueError("operands must have length 1 or a common length n")
    lows = [np.broadcast_to(c[0], (n, alphas.size)) for c in cuts]
    highs = [np.broadcast_to(c[1], (n, alphas.size)) for c in cuts]
    if polish is None:
        polish = n * alphas.size <= 600
    lo, up = interval_range(func, lows, highs, monotone=monotone, grid=grid,
                            polish=polish and monotone is None)
    if not (np.all(np.isfinite(lo)) and np.all(np.isfinite(up))):
        raise ValueError("the function is not finite on the alpha-cuts of the operands")
    # nestedness: a higher cut lies inside every lower one
    lo = np.minimum.accumulate(lo[:, ::-1], axis=1)[:, ::-1]
    up = np.maximum.accumulate(up[:, ::-1], axis=1)[:, ::-1]
    return AlphaCutSample(alphas, lo, up)
