"""Vectorised containers for samples of fuzzy numbers.

Two representations are provided:

* :class:`LRSample` -- LR fuzzy numbers with power shape functions
  ``L(t) = 1 - t**p``; ``p = 1`` gives triangular / trapezoidal numbers.
  All characteristics are computed in closed form.
* :class:`AlphaCutSample` -- fuzzy numbers given by their alpha-cuts on a
  common grid of levels, linearly interpolated between levels
  (piecewise-linear fuzzy numbers, PLFN).

Both store ``n`` fuzzy numbers at once, so a sample of 10^6 numbers is a
handful of numpy arrays, not a list of objects.
"""
from __future__ import annotations

import numpy as np

CHARACTERISTICS = ("centroid", "expected_value", "core_midpoint", "support_midpoint")


def _as_alpha(alpha):
    a = np.asarray(alpha, dtype=float)
    scalar = a.ndim == 0
    a = np.atleast_1d(a)
    if np.any((a < 0) | (a > 1)):
        raise ValueError("alpha levels must lie in [0, 1]")
    return a, scalar


class FuzzySample:
    """Common interface of a sample of ``n`` fuzzy numbers."""

    origin = None  # crisp value behind an epistemic observation, if any
    target = None  # value the chosen characteristic was matched to, if any

    # --- to be provided by subclasses ---------------------------------
    @property
    def n(self) -> int:  # pragma: no cover - abstract
        raise NotImplementedError

    def alpha_cut(self, alpha):  # pragma: no cover - abstract
        """Return ``(lower, upper)``: shape (n,) for a scalar alpha, (n, K) for K levels."""
        raise NotImplementedError

    def _integrals(self):  # pragma: no cover - abstract
        """Return (area, expected value, int x mu(x) dx) for every number."""
        raise NotImplementedError

    def shift(self, t):  # pragma: no cover - abstract
        """Translate number i by t[i]."""
        raise NotImplementedError

    def __getitem__(self, idx):  # pragma: no cover - abstract
        raise NotImplementedError

    # --- shared behaviour ----------------------------------------------
    def __len__(self):
        return self.n

    @property
    def core(self):
        return self.alpha_cut(1.0)

    @property
    def support(self):
        return self.alpha_cut(0.0)

    @property
    def area(self):
        """Area under the membership function (the number's 'cardinality')."""
        return self._integrals()[0]

    @property
    def expected_value(self):
        """Dubois-Prade expected value: integral over alpha of the cut midpoints."""
        return self._integrals()[1]

    @property
    def centroid(self):
        """Centre of gravity of the membership function (crisp numbers: their value)."""
        area, ev, xm = self._integrals()
        out = np.array(ev, dtype=float, copy=True)
        pos = area > 1e-14 * (1.0 + np.abs(ev))
        out[pos] = xm[pos] / area[pos]
        return out

    @property
    def core_midpoint(self):
        lo, up = self.core
        return 0.5 * (lo + up)

    @property
    def support_midpoint(self):
        lo, up = self.support
        return 0.5 * (lo + up)

    def characteristic(self, name):
        """Value of a crisp characteristic for every number.

        ``name`` is one of ``CHARACTERISTICS``, ``"origin"``, ``"target"``, or a
        callable ``f(sample) -> array of shape (n,)``.
        """
        if callable(name):
            return np.asarray(name(self), dtype=float)
        if name in CHARACTERISTICS:
            return getattr(self, name)
        if name in ("origin", "target"):
            val = getattr(self, name)
            if val is None:
                raise ValueError(f"this sample has no {name!r}")
            return val
        raise ValueError(f"unknown characteristic {name!r}; use one of {CHARACTERISTICS}")

    def membership(self, x, i=0):
        """Membership degrees of number ``i`` at the points ``x``."""
        x = np.asarray(x, dtype=float)
        alphas = np.linspace(0.0, 1.0, 1001)
        lo, up = self[i : i + 1].alpha_cut(alphas)
        lo, up = lo[0], up[0]
        mu = np.zeros_like(x)
        left = (x >= lo[0]) & (x < lo[-1])
        right = (x > up[-1]) & (x <= up[0])
        mu[(x >= lo[-1]) & (x <= up[-1])] = 1.0
        mu[left] = np.interp(x[left], lo, alphas)
        mu[right] = np.interp(x[right], up[::-1], alphas[::-1])
        return mu

    def to_alpha_cuts(self, alphas=11):
        """Convert to an :class:`AlphaCutSample` on the given levels."""
        alphas = np.linspace(0, 1, alphas) if np.ndim(alphas) == 0 else np.asarray(alphas, float)
        lo, up = self.alpha_cut(alphas)
        return AlphaCutSample(alphas, lo, up, origin=self.origin, target=self.target)

    def plot(self, idx=None, ax=None, **kwargs):
        """Plot membership functions of the selected numbers (needs matplotlib)."""
        import matplotlib.pyplot as plt

        idx = range(min(self.n, 10)) if idx is None else np.atleast_1d(idx)
        ax = ax or plt.gca()
        alphas = np.linspace(0, 1, 101)
        lo, up = self.alpha_cut(alphas)
        for i in idx:
            ax.plot(np.r_[lo[i], up[i][::-1]], np.r_[alphas, alphas[::-1]], **kwargs)
        ax.set_xlabel("x")
        ax.set_ylabel("membership")
        return ax

    def _slice_extra(self, idx):
        o = None if self.origin is None else np.atleast_1d(self.origin[idx])
        t = None if self.target is None else np.atleast_1d(self.target[idx])
        return o, t


class LRSample(FuzzySample):
    """``n`` LR fuzzy numbers with power shapes.

    Number i has core ``[core_lower[i], core_upper[i]]``, spreads
    ``left_spread[i], right_spread[i] >= 0`` and alpha-cuts::

        [core_lower - left_spread * (1 - a)**(1/left_shape),
         core_upper + right_spread * (1 - a)**(1/right_shape)]

    Shape 1 is linear (triangular/trapezoidal); shape > 1 gives fuller,
    shape < 1 thinner, membership functions.
    """

    def __init__(self, core_lower, core_upper, left_spread, right_spread,
                 left_shape=1.0, right_shape=1.0, origin=None, target=None):
        arrs = np.broadcast_arrays(*(np.atleast_1d(np.asarray(a, dtype=float)) for a in
                                     (core_lower, core_upper, left_spread, right_spread,
                                      left_shape, right_shape)))
        if arrs[0].ndim != 1:
            raise ValueError("parameters must be scalars or 1-D arrays")
        (self.core_lower, self.core_upper, self.left_spread, self.right_spread,
         self.left_shape, self.right_shape) = (np.array(a) for a in arrs)
        if np.any(self.core_lower > self.core_upper):
            raise ValueError("core_lower must not exceed core_upper")
        if np.any(self.left_spread < 0) or np.any(self.right_spread < 0):
            raise ValueError("spreads must be non-negative")
        if np.any(self.left_shape <= 0) or np.any(self.right_shape <= 0):
            raise ValueError("shape exponents must be positive")
        self.origin = None if origin is None else np.asarray(origin, dtype=float)
        self.target = None if target is None else np.asarray(target, dtype=float)

    @property
    def n(self):
        return self.core_lower.size

    def alpha_cut(self, alpha):
        a, scalar = _as_alpha(alpha)
        sl = (1.0 - a)[None, :] ** (1.0 / self.left_shape[:, None])
        sr = (1.0 - a)[None, :] ** (1.0 / self.right_shape[:, None])
        lo = self.core_lower[:, None] - self.left_spread[:, None] * sl
        up = self.core_upper[:, None] + self.right_spread[:, None] * sr
        return (lo[:, 0], up[:, 0]) if scalar else (lo, up)

    def _integrals(self):
        cl, cu, l, r = self.core_lower, self.core_upper, self.left_spread, self.right_spread
        pl, pr = self.left_shape, self.right_shape
        e1l, e1r = pl / (pl + 1), pr / (pr + 1)  # integral of (1-a)^(1/p)
        e2l, e2r = pl / (pl + 2), pr / (pr + 2)  # integral of (1-a)^(2/p)
        area = (cu - cl) + l * e1l + r * e1r
        ev = 0.5 * (cl + cu) + 0.5 * (r * e1r - l * e1l)
        xm = 0.5 * (cu**2 + 2 * cu * r * e1r + r**2 * e2r
                    - cl**2 + 2 * cl * l * e1l - l**2 * e2l)
        return area, ev, xm

    def membership(self, x, i=0):
        x = np.asarray(x, dtype=float)
        cl, cu = self.core_lower[i], self.core_upper[i]
        l, r = self.left_spread[i], self.right_spread[i]
        mu = np.zeros_like(x)
        mu[(x >= cl) & (x <= cu)] = 1.0
        if l > 0:
            m = (x >= cl - l) & (x < cl)
            mu[m] = 1.0 - ((cl - x[m]) / l) ** self.left_shape[i]
        if r > 0:
            m = (x > cu) & (x <= cu + r)
            mu[m] = 1.0 - ((x[m] - cu) / r) ** self.right_shape[i]
        return mu

    def shift(self, t):
        t = np.broadcast_to(np.asarray(t, dtype=float), self.core_lower.shape)
        return LRSample(self.core_lower + t, self.core_upper + t, self.left_spread,
                        self.right_spread, self.left_shape, self.right_shape,
                        origin=None if self.origin is None else self.origin + t,
                        target=self.target)

    def __getitem__(self, idx):
        o, t = self._slice_extra(idx)
        return LRSample(*(np.atleast_1d(a[idx]) for a in
                          (self.core_lower, self.core_upper, self.left_spread,
                           self.right_spread, self.left_shape, self.right_shape)),
                        origin=o, target=t)

    @property
    def is_triangular(self):
        return bool(np.all(self.core_lower == self.core_upper)
                    and np.all(self.left_shape == 1) and np.all(self.right_shape == 1))

    def to_dataframe(self):
        import pandas as pd

        df = pd.DataFrame({
            "core_lower": self.core_lower, "core_upper": self.core_upper,
            "left_spread": self.left_spread, "right_spread": self.right_spread,
            "left_shape": self.left_shape, "right_shape": self.right_shape,
        })
        if self.origin is not None:
            df["origin"] = self.origin
        if self.target is not None:
            df["target"] = self.target
        return df

    def __repr__(self):
        kind = "triangular" if self.is_triangular else "LR"
        return f"LRSample(n={self.n}, {kind})"


class AlphaCutSample(FuzzySample):
    """``n`` fuzzy numbers given by alpha-cuts on common levels.

    ``alphas`` must increase strictly from 0 to 1; ``lower`` and ``upper`` have
    shape (n, K). Between levels the cuts are linearly interpolated, so the
    numbers are piecewise-linear fuzzy numbers, and all integrals are exact
    for that representation.
    """

    def __init__(self, alphas, lower, upper, origin=None, target=None, u=None, tol=1e-9):
        self.alphas = np.asarray(alphas, dtype=float)
        self.lower = np.atleast_2d(np.asarray(lower, dtype=float))
        self.upper = np.atleast_2d(np.asarray(upper, dtype=float))
        a = self.alphas
        if a.ndim != 1 or a.size < 2 or a[0] != 0 or a[-1] != 1 or np.any(np.diff(a) <= 0):
            raise ValueError("alphas must increase strictly from 0 to 1")
        if self.lower.shape != self.upper.shape or self.lower.shape[1] != a.size:
            raise ValueError("lower and upper must both have shape (n, len(alphas))")
        scale = tol * (1.0 + np.abs(self.lower).max() + np.abs(self.upper).max())
        if (np.any(np.diff(self.lower, axis=1) < -scale)
                or np.any(np.diff(self.upper, axis=1) > scale)
                or np.any(self.lower[:, -1] > self.upper[:, -1] + scale)):
            raise ValueError("alpha-cuts are not nested")
        self.origin = None if origin is None else np.asarray(origin, dtype=float)
        self.target = None if target is None else np.asarray(target, dtype=float)
        self.u = None if u is None else np.asarray(u, dtype=float)

    @property
    def n(self):
        return self.lower.shape[0]

    def alpha_cut(self, alpha):
        a, scalar = _as_alpha(alpha)
        al = self.alphas
        j = np.clip(np.searchsorted(al, a, side="right") - 1, 0, al.size - 2)
        w = (a - al[j]) / (al[j + 1] - al[j])
        lo = self.lower[:, j] * (1 - w) + self.lower[:, j + 1] * w
        up = self.upper[:, j] * (1 - w) + self.upper[:, j + 1] * w
        return (lo[:, 0], up[:, 0]) if scalar else (lo, up)

    def _integrals(self):
        h = np.diff(self.alphas)[None, :]
        lo0, lo1 = self.lower[:, :-1], self.lower[:, 1:]
        up0, up1 = self.upper[:, :-1], self.upper[:, 1:]
        area = np.sum(h * ((up0 - lo0) + (up1 - lo1)) / 2, axis=1)
        ev = np.sum(h * (lo0 + lo1 + up0 + up1) / 4, axis=1)
        f0 = (up0**2 - lo0**2) / 2
        f1 = (up1**2 - lo1**2) / 2
        fm = (((up0 + up1) / 2) ** 2 - ((lo0 + lo1) / 2) ** 2) / 2
        xm = np.sum(h / 6 * (f0 + 4 * fm + f1), axis=1)  # Simpson: exact (quadratic)
        return area, ev, xm

    def shift(self, t):
        t = np.broadcast_to(np.asarray(t, dtype=float), (self.n,))
        return AlphaCutSample(self.alphas, self.lower + t[:, None], self.upper + t[:, None],
                              origin=None if self.origin is None else self.origin + t,
                              target=self.target, u=self.u)

    def __getitem__(self, idx):
        o, t = self._slice_extra(idx)
        u = None if self.u is None else np.atleast_1d(self.u[idx])
        return AlphaCutSample(self.alphas, np.atleast_2d(self.lower[idx]),
                              np.atleast_2d(self.upper[idx]), origin=o, target=t, u=u)

    def to_dataframe(self):
        import pandas as pd

        cols = {}
        for k, a in enumerate(self.alphas):
            cols[f"lower_{a:.4g}"] = self.lower[:, k]
            cols[f"upper_{a:.4g}"] = self.upper[:, k]
        df = pd.DataFrame(cols)
        if self.origin is not None:
            df["origin"] = self.origin
        if self.target is not None:
            df["target"] = self.target
        return df

    def __repr__(self):
        return f"AlphaCutSample(n={self.n}, levels={self.alphas.size})"


def triangular(a, b, c):
    """Triangular fuzzy numbers (a, b, c) with a <= b <= c."""
    a, b, c = (np.asarray(v, dtype=float) for v in (a, b, c))
    return LRSample(b, b, b - a, c - b)


def trapezoidal(a, b, c, d):
    """Trapezoidal fuzzy numbers (a, b, c, d) with a <= b <= c <= d."""
    a, b, c, d = (np.asarray(v, dtype=float) for v in (a, b, c, d))
    return LRSample(b, c, b - a, d - c)
