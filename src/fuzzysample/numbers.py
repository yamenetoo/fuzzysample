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

References
----------
[Zadeh1965] Zadeh, L. A. (1965). Fuzzy sets. Information and Control, 8(3), 338-353.
[DuboisPrade1978] Dubois, D., & Prade, H. (1978). Operations on fuzzy numbers.
    International Journal of Systems Science, 9(6), 613-626.
[DuboisPrade1987] Dubois, D., & Prade, H. (1987). The mean value of a fuzzy number.
    Fuzzy Sets and Systems, 24(3), 279-300.
[Heilpern1992] Heilpern, S. (1992). The expected value of a fuzzy number. Fuzzy Sets and
    Systems, 47(1), 81-86.
[DelgadoVilaVoxman1998] Delgado, M., Vila, M. A., & Voxman, W. (1998). On a canonical
    representation of fuzzy numbers. Fuzzy Sets and Systems, 93(1), 125-135.
[Coroianu2013] Coroianu, L., Gagolewski, M., & Grzegorzewski, P. (2013). Nearest
    piecewise linear approximation of fuzzy numbers. Fuzzy Sets and Systems, 233, 26-51.
[Harris2020] Harris, C. R., et al. (2020). Array programming with NumPy. Nature, 585,
    357-362.
"""
from __future__ import annotations

import numpy as np
from scipy.integrate import trapezoid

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
        """Number of fuzzy numbers in the sample."""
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
        """1-cuts ``(lower, upper)``: the set of points with membership one."""
        return self.alpha_cut(1.0)

    @property
    def support(self):
        """0-cuts ``(lower, upper)``: the closure of the set of points with positive membership."""
        return self.alpha_cut(0.0)

    @property
    def area(self):
        """Area under the membership function (the number's 'cardinality')."""
        return self._integrals()[0]

    @property
    def expected_value(self):
        """Dubois-Prade expected value: integral over alpha of the cut midpoints.

        [DuboisPrade1987; Heilpern1992]
        """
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
        """Midpoint of the core."""
        lo, up = self.core
        return 0.5 * (lo + up)

    @property
    def support_midpoint(self):
        """Midpoint of the support."""
        lo, up = self.support
        return 0.5 * (lo + up)

    def _weighted(self, weight, levels=401):
        a = np.linspace(0.0, 1.0, levels)
        if isinstance(self, AlphaCutSample):
            a = np.union1d(a, self.alphas)
        lo, up = self.alpha_cut(a)
        w = weight(a)[None, :]
        return trapezoid(w * (lo + up), a, axis=1), trapezoid(w * (up - lo), a, axis=1)

    @property
    def value(self):
        """Delgado-Vila-Voxman value: integral of alpha * (lower + upper) [DelgadoVilaVoxman1998]."""
        return self._weighted(lambda a: a)[0]

    @property
    def ambiguity(self):
        """Delgado-Vila-Voxman ambiguity: integral of alpha * (upper - lower) [DelgadoVilaVoxman1998]."""
        return self._weighted(lambda a: a)[1]

    @property
    def width(self):
        """Support length."""
        lo, up = self.support
        return up - lo

    def alpha_cut_rows(self, alpha):
        """Alpha-cut of number i at its own level alpha[i]; returns (lower, upper) of shape (n,)."""
        a = np.broadcast_to(np.asarray(alpha, dtype=float), (self.n,))
        if np.any((a < 0) | (a > 1)):
            raise ValueError("alpha levels must lie in [0, 1]")
        return self._alpha_cut_rows(a)

    def _alpha_cut_rows(self, a):  # pragma: no cover - abstract
        raise NotImplementedError

    def contains(self, x, alpha=0.0):
        """True where x[i] lies in the alpha-cut of number i."""
        lo, up = self.alpha_cut(alpha)
        x = np.asarray(x, dtype=float)
        return (lo <= x) & (x <= up)

    def describe(self):
        """Short numerical summary of the sample (a dict)."""
        out = {"n": self.n, "type": type(self).__name__}
        for name in ("centroid", "expected_value", "area", "width"):
            v = getattr(self, name)
            out[name] = {"mean": float(np.mean(v)), "sd": float(np.std(v, ddof=1)) if self.n > 1
                         else 0.0, "min": float(np.min(v)), "max": float(np.max(v))}
        if self.origin is not None:
            lo, up = self.support
            out["origin_in_support"] = float(np.mean((lo <= self.origin) & (self.origin <= up)))
        return out

    # --- arithmetic (alpha-cut / extension-principle based) -----------------
    def __add__(self, other):
        from .arithmetic import add
        return add(self, other)

    __radd__ = __add__

    def __neg__(self):
        from .arithmetic import neg
        return neg(self)

    def __sub__(self, other):
        from .arithmetic import add, neg
        return add(self, neg(other) if isinstance(other, FuzzySample) else -np.asarray(other))

    def __rsub__(self, other):
        from .arithmetic import add, neg
        return add(neg(self), other)

    def __mul__(self, other):
        from .arithmetic import mul
        return mul(self, other)

    __rmul__ = __mul__

    def __truediv__(self, other):
        from .arithmetic import div
        return div(self, other)

    def __rtruediv__(self, other):
        from .arithmetic import div
        return div(other, self)

    def apply(self, func, increasing=True, levels=101):
        """Image of every number under a monotone function (extension principle) [Zadeh1975; Nguyen1978]."""
        from .arithmetic import apply
        return apply(self, func, increasing=increasing, levels=levels)

    def characteristic(self, name):
        """Value of a crisp characteristic for every number.

        ``name`` is one of ``CHARACTERISTICS``, ``"value"``, ``"ambiguity"``,
        ``"width"``, ``"area"``, ``"origin"``, ``"target"``, or a callable
        ``f(sample) -> array of shape (n,)``.
        """
        if callable(name):
            return np.asarray(name(self), dtype=float)
        if name in CHARACTERISTICS or name in ("value", "ambiguity", "width", "area"):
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
    """``n`` LR fuzzy numbers with power shapes [DuboisPrade1978].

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
        if not all(np.all(np.isfinite(a)) for a in arrs):
            raise ValueError("LR parameters must be finite (no NaN or inf)")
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
        """Number of fuzzy numbers in the sample."""
        return self.core_lower.size

    def alpha_cut(self, alpha):
        a, scalar = _as_alpha(alpha)
        sl = (1.0 - a)[None, :] ** (1.0 / self.left_shape[:, None])
        sr = (1.0 - a)[None, :] ** (1.0 / self.right_shape[:, None])
        lo = self.core_lower[:, None] - self.left_spread[:, None] * sl
        up = self.core_upper[:, None] + self.right_spread[:, None] * sr
        return (lo[:, 0], up[:, 0]) if scalar else (lo, up)

    def _alpha_cut_rows(self, a):
        lo = self.core_lower - self.left_spread * (1.0 - a) ** (1.0 / self.left_shape)
        up = self.core_upper + self.right_spread * (1.0 - a) ** (1.0 / self.right_shape)
        return lo, up

    @classmethod
    def from_dataframe(cls, df):
        """Inverse of :meth:`to_dataframe`; also accepts columns a, b, c (triangular)."""
        cols = set(df.columns)
        extra = {k: df[k].to_numpy(float) for k in ("origin", "target") if k in cols}
        if {"core_lower", "core_upper", "left_spread", "right_spread"} <= cols:
            return cls(df["core_lower"], df["core_upper"], df["left_spread"], df["right_spread"],
                       df["left_shape"] if "left_shape" in cols else 1.0,
                       df["right_shape"] if "right_shape" in cols else 1.0, **extra)
        if {"a", "b", "c", "d"} <= cols:
            return cls(df["b"], df["c"], df["b"] - df["a"], df["d"] - df["c"], **extra)
        if {"a", "b", "c"} <= cols:
            return cls(df["b"], df["b"], df["b"] - df["a"], df["c"] - df["b"], **extra)
        raise ValueError("unrecognised columns for an LR sample")

    def _integrals(self):
        cl, cu, ls, r = self.core_lower, self.core_upper, self.left_spread, self.right_spread
        pl, pr = self.left_shape, self.right_shape
        e1l, e1r = pl / (pl + 1), pr / (pr + 1)  # integral of (1-a)^(1/p)
        e2l, e2r = pl / (pl + 2), pr / (pr + 2)  # integral of (1-a)^(2/p)
        area = (cu - cl) + ls * e1l + r * e1r
        ev = 0.5 * (cl + cu) + 0.5 * (r * e1r - ls * e1l)
        xm = 0.5 * (cu**2 + 2 * cu * r * e1r + r**2 * e2r
                    - cl**2 + 2 * cl * ls * e1l - ls**2 * e2l)
        return area, ev, xm

    def membership(self, x, i=0):
        x = np.asarray(x, dtype=float)
        cl, cu = self.core_lower[i], self.core_upper[i]
        ls, r = self.left_spread[i], self.right_spread[i]
        mu = np.zeros_like(x)
        mu[(x >= cl) & (x <= cu)] = 1.0
        if ls > 0:
            m = (x >= cl - ls) & (x < cl)
            mu[m] = 1.0 - ((cl - x[m]) / ls) ** self.left_shape[i]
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
        """True if every number is triangular or trapezoidal (both shape exponents equal to 1)."""
        return bool(np.all(self.core_lower == self.core_upper)
                    and np.all(self.left_shape == 1) and np.all(self.right_shape == 1))

    def to_dataframe(self):
        """Parameters as a pandas DataFrame (needs pandas)."""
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
    """``n`` fuzzy numbers given by alpha-cuts on common levels (PLFN) [Coroianu2013].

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
        if not (np.all(np.isfinite(self.lower)) and np.all(np.isfinite(self.upper))):
            raise ValueError("alpha-cuts must be finite (no NaN or inf); check the inputs or "
                             "the domain of the function applied")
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
        """Number of fuzzy numbers in the sample."""
        return self.lower.shape[0]

    def alpha_cut(self, alpha):
        a, scalar = _as_alpha(alpha)
        al = self.alphas
        j = np.clip(np.searchsorted(al, a, side="right") - 1, 0, al.size - 2)
        w = (a - al[j]) / (al[j + 1] - al[j])
        lo = self.lower[:, j] * (1 - w) + self.lower[:, j + 1] * w
        up = self.upper[:, j] * (1 - w) + self.upper[:, j + 1] * w
        return (lo[:, 0], up[:, 0]) if scalar else (lo, up)

    def _alpha_cut_rows(self, a):
        al = self.alphas
        j = np.clip(np.searchsorted(al, a, side="right") - 1, 0, al.size - 2)
        w = (a - al[j]) / (al[j + 1] - al[j])
        r = np.arange(self.n)
        lo = self.lower[r, j] * (1 - w) + self.lower[r, j + 1] * w
        up = self.upper[r, j] * (1 - w) + self.upper[r, j + 1] * w
        return lo, up

    @classmethod
    def from_dataframe(cls, df):
        """Inverse of :meth:`to_dataframe` (columns lower_<alpha>, upper_<alpha>)."""
        lcols = sorted((c for c in df.columns if c.startswith("lower_")),
                       key=lambda c: float(c[6:]))
        alphas = np.array([float(c[6:]) for c in lcols])
        ucols = [f"upper_{c[6:]}" for c in lcols]
        extra = {k: df[k].to_numpy(float) for k in ("origin", "target") if k in df.columns}
        return cls(alphas, df[lcols].to_numpy(float), df[ucols].to_numpy(float), **extra)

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
        """Alpha-cuts as a pandas DataFrame, columns ``lower_<alpha>``/``upper_<alpha>`` (needs pandas)."""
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
    if np.any(a > b) or np.any(b > c):
        raise ValueError("triangular numbers need a <= b <= c")
    return LRSample(b, b, b - a, c - b)


def trapezoidal(a, b, c, d):
    """Trapezoidal fuzzy numbers (a, b, c, d) with a <= b <= c <= d."""
    a, b, c, d = (np.asarray(v, dtype=float) for v in (a, b, c, d))
    if np.any(a > b) or np.any(b > c) or np.any(c > d):
        raise ValueError("trapezoidal numbers need a <= b <= c <= d")
    return LRSample(b, c, b - a, d - c)


def concat(samples):
    """Join several samples into one (same class; alpha-cut samples need equal levels)."""
    samples = list(samples)
    first = samples[0]

    def _join(attr):
        vals = [getattr(s, attr) for s in samples]
        return None if any(v is None for v in vals) else np.concatenate(vals)

    if all(isinstance(s, LRSample) for s in samples):
        return LRSample(*(np.concatenate([getattr(s, k) for s in samples]) for k in
                          ("core_lower", "core_upper", "left_spread", "right_spread",
                           "left_shape", "right_shape")),
                        origin=_join("origin"), target=_join("target"))
    alphas = first.alphas if isinstance(first, AlphaCutSample) else np.linspace(0, 1, 101)
    cuts = [s.alpha_cut(alphas) for s in samples]
    return AlphaCutSample(alphas, np.concatenate([c[0] for c in cuts]),
                          np.concatenate([c[1] for c in cuts]),
                          origin=_join("origin"), target=_join("target"))


def _pack(sample, prefix=""):
    data = {prefix + "kind": np.array(type(sample).__name__)}
    if isinstance(sample, LRSample):
        for k in ("core_lower", "core_upper", "left_spread", "right_spread",
                  "left_shape", "right_shape"):
            data[prefix + k] = getattr(sample, k)
    else:
        data.update({prefix + "alphas": sample.alphas, prefix + "lower": sample.lower,
                     prefix + "upper": sample.upper})
        if sample.u is not None:
            data[prefix + "u"] = sample.u
    for k in ("origin", "target"):
        if getattr(sample, k) is not None:
            data[prefix + k] = getattr(sample, k)
    return data


def _unpack(d, prefix=""):
    g = lambda k: d[prefix + k]  # noqa: E731
    extra = {k: g(k) for k in ("origin", "target") if prefix + k in d}
    if str(g("kind")) == "LRSample":
        return LRSample(g("core_lower"), g("core_upper"), g("left_spread"), g("right_spread"),
                        g("left_shape"), g("right_shape"), **extra)
    return AlphaCutSample(g("alphas"), g("lower"), g("upper"),
                          u=g("u") if prefix + "u" in d else None, **extra)


def save(sample, path):
    """Save a fuzzy, interval-valued or intuitionistic fuzzy sample to a compressed ``.npz`` file."""
    from .ifn import IFNSample
    from .ivfn import IVFNSample

    if isinstance(sample, IFNSample):
        data = {"kind": np.array("IFNSample"), "w": np.array(sample.w), "u": np.array(sample.u)}
        data.update(_pack(sample.mu, "mu__"))
        data.update(_pack(sample.outer, "outer__"))
        np.savez_compressed(path, **data)
        return
    if isinstance(sample, IVFNSample):
        data = {"kind": np.array("IVFNSample"), "height": np.array(sample.height)}
        data.update(_pack(sample.upper, "upper__"))
        data.update(_pack(sample.lower, "lower__"))
        np.savez_compressed(path, **data)
        return
    data = {"kind": np.array(type(sample).__name__)}
    if isinstance(sample, LRSample):
        for k in ("core_lower", "core_upper", "left_spread", "right_spread",
                  "left_shape", "right_shape"):
            data[k] = getattr(sample, k)
    else:
        data.update(alphas=sample.alphas, lower=sample.lower, upper=sample.upper)
        if sample.u is not None:
            data["u"] = sample.u
    for k in ("origin", "target"):
        if getattr(sample, k) is not None:
            data[k] = getattr(sample, k)
    np.savez_compressed(path, **data)


def load(path):
    """Load a sample written by :func:`save`."""
    with np.load(path) as d:
        if str(d["kind"]) == "IFNSample":
            from .ifn import IFNSample

            return IFNSample(_unpack(d, "mu__"), _unpack(d, "outer__"), float(d["w"]), float(d["u"]))
        if str(d["kind"]) == "IVFNSample":
            from .ivfn import IVFNSample

            return IVFNSample(_unpack(d, "upper__"), _unpack(d, "lower__"), float(d["height"]))
        extra = {k: d[k] for k in ("origin", "target") if k in d}
        if str(d["kind"]) == "LRSample":
            return LRSample(d["core_lower"], d["core_upper"], d["left_spread"],
                            d["right_spread"], d["left_shape"], d["right_shape"], **extra)
        return AlphaCutSample(d["alphas"], d["lower"], d["upper"],
                              u=d["u"] if "u" in d else None, **extra)
