"""Interval-valued fuzzy numbers (IVFNs).

An interval-valued fuzzy number Ã = [Ã⁻, Ã⁺] has an interval of membership
degrees [μ⁻(x), μ⁺(x)] at every x. Here

* the *upper* membership function μ⁺ is a normal fuzzy number (``upper``);
* the *lower* membership function is μ⁻ = h · μ₀, where μ₀ is a normal fuzzy
  number (``lower``, stored normalised) and 0 < h <= 1 is the height of the
  lower function (``height``, one value for the whole sample);
* μ⁻ <= μ⁺ everywhere, i.e. the α-cut of Ã⁻ at level α <= h, which is the
  α/h-cut of μ₀, lies inside the α-cut of Ã⁺.

The region between μ⁻ and μ⁺ is the footprint of uncertainty (FOU). With
h = 1 and Ã⁻ = Ã⁺ an IVFN reduces to an ordinary fuzzy number.

Arithmetic follows the extension principle applied to the lower and upper
functions separately (lower height of a result = min of the heights).

References
----------
[Gorzalczany1987] Gorzalczany, M. B. (1987). A method of inference in approximate
    reasoning based on interval-valued fuzzy sets. Fuzzy Sets and Systems, 21(1), 1-17.
[WangLi1998] Wang, G., & Li, X. (1998). The applications of interval-valued fuzzy
    numbers and interval-distribution numbers. Fuzzy Sets and Systems, 98(3), 331-335.
[Mendel2006] Mendel, J. M., John, R. I., & Liu, F. (2006). Interval type-2 fuzzy logic
    systems made simple. IEEE Transactions on Fuzzy Systems, 14(6), 808-821.
[YaoWu2000] Yao, J.-S., & Wu, K. (2000). Ranking fuzzy numbers based on decomposition
    principle and signed distance. Fuzzy Sets and Systems, 116(2), 275-288.
[Torkian2014] Torkian, F., Arefi, M., & Akbari, M. G. (2014). Multivariate least squares
    regression using interval-valued fuzzy data and based on extended Yao-Wu signed
    distance. International Journal of Computational Intelligence Systems, 7(1),
    172-185.
[AkbariHesamian2018] Akbari, M. G., & Hesamian, G. (2018). Signed-distance measures
    oriented to rank interval-valued fuzzy numbers. IEEE Transactions on Fuzzy Systems,
    26(6), 3506-3513.
[HesamianAkbari2020] Hesamian, G., & Akbari, M. G. (2020). An interval-valued fuzzy
    distance measure between two interval-valued fuzzy numbers. Computational and
    Applied Mathematics, 39(1). https://doi.org/10.1007/s40314-019-1005-3
"""
from __future__ import annotations

import numpy as np
from scipy import stats

from . import arithmetic as ar
from . import distances as ds
from .generators import _draw, _rng
from .numbers import AlphaCutSample, FuzzySample, LRSample, trapezoidal, triangular

_LEVELS = np.linspace(0.0, 1.0, 101)


def _rescale(lower, h_old, h_new, levels=_LEVELS):
    """Normalised lower function re-expressed for a smaller height h_new <= h_old.

    The true cut at level α <= h_new is the α/h_old-cut of ``lower``; in the
    new normalisation level s corresponds to α = s h_new.
    """
    if np.isclose(h_old, h_new):
        return lower
    lo, up = lower.alpha_cut(levels * h_new / h_old)
    return AlphaCutSample(levels, lo, up)


class IVFNSample:
    """``n`` interval-valued fuzzy numbers [lower, upper] with lower height ``height``
    [Gorzalczany1987; WangLi1998]."""

    def __init__(self, upper, lower=None, height=1.0, check=True, tol=1e-9):
        if not isinstance(upper, FuzzySample):
            raise TypeError("upper must be a FuzzySample")
        lower = upper if lower is None else lower
        if not isinstance(lower, FuzzySample):
            raise TypeError("lower must be a FuzzySample")
        if lower.n != upper.n:
            if lower.n == 1:
                lower = lower[np.zeros(upper.n, dtype=int)]
            elif upper.n == 1:
                upper = upper[np.zeros(lower.n, dtype=int)]
            else:
                raise ValueError("lower and upper must have the same length")
        h = float(height)
        if not 0.0 < h <= 1.0:
            raise ValueError("height must lie in (0, 1]")
        self.upper, self.lower, self.height = upper, lower, h
        if check and not self.is_valid(tol=tol):
            raise ValueError("the lower membership function must lie below the upper one")

    # ------------------------------------------------------------------ basics
    @property
    def n(self):
        """Number of IVFNs in the sample."""
        return self.upper.n

    def __len__(self):
        return self.n

    def __getitem__(self, idx):
        idx = np.atleast_1d(np.arange(self.n)[idx])
        return IVFNSample(self.upper[idx], self.lower[idx], self.height, check=False)

    def __repr__(self):
        return f"IVFNSample(n={self.n}, height={self.height:g})"

    def is_valid(self, levels=201, tol=1e-9):
        """True if every lower α-cut lies inside the upper α-cut (μ⁻ <= μ⁺)."""
        a = np.linspace(0.0, self.height, levels)
        llo, lup = self.lower.alpha_cut(a / self.height)
        ulo, uup = self.upper.alpha_cut(a)
        s = tol * (1 + np.abs(ulo).max() + np.abs(uup).max())
        return bool(np.all(llo >= ulo - s) and np.all(lup <= uup + s) and np.all(llo <= lup + s))

    # --------------------------------------------------------------- cuts, mu
    def alpha_cut_upper(self, alpha):
        """α-cut of the upper membership function (the larger interval)."""
        return self.upper.alpha_cut(alpha)

    def alpha_cut_lower(self, alpha):
        """α-cut of the lower membership function; NaN where α > height."""
        a = np.asarray(alpha, dtype=float)
        lo, up = self.lower.alpha_cut(np.clip(a / self.height, 0.0, 1.0))
        bad = a > self.height + 1e-12
        if np.any(bad):
            lo, up = np.where(bad, np.nan, lo), np.where(bad, np.nan, up)
        return lo, up

    def membership(self, x, i=0):
        """(μ⁻(x), μ⁺(x)) of number ``i`` at the points ``x``."""
        return self.height * self.lower.membership(x, i), self.upper.membership(x, i)

    # --------------------------------------------------------- characteristics
    @property
    def centroid_upper(self):
        """Centroids of the upper membership functions."""
        return self.upper.centroid

    @property
    def centroid_lower(self):
        """Centroids of the lower membership functions (unaffected by the height)."""
        return self.lower.centroid          # unaffected by the height scaling

    @property
    def centroid(self):
        """Midpoint of the lower and upper centroids (a common IVFN defuzzifier)."""
        return 0.5 * (self.centroid_lower + self.centroid_upper)

    @property
    def fou_area(self):
        """Area of the footprint of uncertainty: ∫ (μ⁺ − μ⁻) dx [Mendel2006]."""
        return self.upper.area - self.height * self.lower.area

    @property
    def expected_interval(self):
        """(expected value of the lower function, expected value of the upper function)."""
        return self.lower.expected_value, self.upper.expected_value

    def signed_value(self):
        """Signed distance from 0: mean of the Yao–Wu values of the two functions [YaoWu2000; Torkian2014]."""
        return 0.5 * (ds.signed_distance(self.lower, 0.0) + ds.signed_distance(self.upper, 0.0))

    def describe(self):
        """Short numerical summary of the sample (a dict)."""
        def s(v):
            return {"mean": float(np.mean(v)), "sd": float(np.std(v)),
                    "min": float(np.min(v)), "max": float(np.max(v))}
        return {"n": self.n, "type": "IVFNSample", "height": self.height,
                "centroid": s(self.centroid), "centroid_lower": s(self.centroid_lower),
                "centroid_upper": s(self.centroid_upper), "fou_area": s(self.fou_area)}

    # --------------------------------------------------------------- arithmetic
    def _binary(self, other, op):
        if isinstance(other, FuzzySample):          # ordinary fuzzy number: lower = upper, h = 1
            other = IVFNSample(other)
        if isinstance(other, IVFNSample):
            h = min(self.height, other.height)
            la, lb = _rescale(self.lower, self.height, h), _rescale(other.lower, other.height, h)
            return IVFNSample(op(self.upper, other.upper), op(la, lb), h, check=False)
        return IVFNSample(op(self.upper, other), op(self.lower, other), self.height, check=False)

    def __add__(self, other):
        return self._binary(other, ar.add)

    __radd__ = __add__

    def __neg__(self):
        return IVFNSample(ar.neg(self.upper), ar.neg(self.lower), self.height, check=False)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return (-self) + other

    def __mul__(self, other):
        return self._binary(other, ar.mul)

    __rmul__ = __mul__

    def __truediv__(self, other):
        return self._binary(other, ar.div)

    def apply(self, func, increasing=True):
        """Image of a monotone function, applied to both membership functions."""
        return IVFNSample(ar.apply(self.upper, func, increasing),
                          ar.apply(self.lower, func, increasing), self.height, check=False)

    # --------------------------------------------------------------- plotting
    def plot(self, idx=None, ax=None, color=None, alpha_fill=0.25, **kwargs):
        """Plot the FOU of the selected numbers (needs matplotlib)."""
        import matplotlib.pyplot as plt

        idx = range(min(self.n, 10)) if idx is None else np.atleast_1d(idx)
        ax = ax or plt.gca()
        a = np.linspace(0, 1, 201)
        ulo, uup = self.upper.alpha_cut(a)
        llo, lup = self.lower.alpha_cut(a)
        for i in idx:
            xu, yu = np.r_[ulo[i], uup[i][::-1]], np.r_[a, a[::-1]]
            xl, yl = np.r_[llo[i], lup[i][::-1]], self.height * np.r_[a, a[::-1]]
            line, = ax.plot(xu, yu, color=color, **kwargs)
            c = line.get_color()
            ax.plot(xl, yl, color=c, ls="--", **kwargs)
            ax.fill(np.r_[xu, xl[::-1]], np.r_[yu, yl[::-1]], color=c, alpha=alpha_fill, lw=0)
        ax.set_xlabel("x")
        ax.set_ylabel("membership")
        return ax


# ----------------------------------------------------------------------------
# constructors
# ----------------------------------------------------------------------------
def ivfn(upper, lower, height=1.0):
    """Single IVFN from (a, b, c) or (a, b, c, d) tuples for the upper and lower functions."""
    def make(t):
        t = tuple(t)
        return triangular(*t) if len(t) == 3 else trapezoidal(*t)
    return IVFNSample(make(upper), make(lower), height)


def from_fuzzy(sample, shrink=0.5, height=1.0, seed=None):
    """Turn a fuzzy sample into IVFNs by shrinking it towards its core.

    The given numbers become the upper functions. The normalised lower function
    of number i has cuts  core − λ_i (core − upper cut)  on each side, with
    λ_i in (0, 1] given by ``shrink`` (number, array, frozen distribution or
    callable); its height is ``height``. The result is always a valid IVFN with
    the same core as the original number. For LR numbers this is exact
    (spreads multiplied by λ_i).
    """
    rng = _rng(seed)
    lam = _draw(shrink, sample.n, rng, "shrink", kind="positive")
    if np.any(lam > 1):
        raise ValueError("shrink factors must lie in (0, 1]")
    if isinstance(sample, LRSample):
        lower = LRSample(sample.core_lower, sample.core_upper, lam * sample.left_spread,
                         lam * sample.right_spread, sample.left_shape, sample.right_shape)
    else:
        al = sample.alphas if isinstance(sample, AlphaCutSample) else _LEVELS
        lo, up = sample.alpha_cut(al)
        cl, cu = lo[:, -1:], up[:, -1:]
        lower = AlphaCutSample(al, cl - lam[:, None] * (cl - lo), cu + lam[:, None] * (up - cu))
    return IVFNSample(sample, lower, height)


def interval_valued(dist, n, method="matched", shrink=None, height=1.0,
                    seed=None, **kwargs):
    """Random IVFNs whose upper membership functions come from a fuzzy generator.

    ``method`` is ``"epistemic"``, ``"matched"`` or ``"piecewise"`` (keyword
    arguments are passed on), or a callable ``f(dist, n, seed=..., **kwargs)``.
    The property guaranteed by that generator (crisp origin ~ F, or a matched
    characteristic ~ F) holds for the upper functions; the lower functions are
    obtained with :func:`from_fuzzy` and share the core. ``height`` may be a
    number in (0, 1] or a distribution, from which one height is drawn.
    ``shrink`` defaults to Uniform(0.3, 0.9).
    """
    if shrink is None:
        shrink = stats.uniform(0.3, 0.6)
    from . import generators as g

    rng = _rng(seed)
    gen = {"epistemic": g.epistemic, "matched": g.matched, "piecewise": g.piecewise}[method] \
        if isinstance(method, str) else method
    upper = gen(dist, n, seed=rng, **kwargs)
    h = float(_draw(height, 1, rng, "height", kind="positive")[0])
    out = from_fuzzy(upper, shrink=shrink, height=min(h, 1.0), seed=rng)
    out.origin, out.target = upper.origin, upper.target
    return out


# ----------------------------------------------------------------------------
# distances and statistics
# ----------------------------------------------------------------------------
def ivfn_distance(a, b, metric="bertoluzza", weight=0.5, p=2.0, **kwargs):
    """Distance between IVFNs built from a fuzzy metric d:

    D(Ã, B̃) = [ w d(Ã⁺, B̃⁺)^p + (1 − w) d(Ã⁻, B̃⁻)^p ]^(1/p) + (1 − w) |h_A − h_B|,

    with the lower functions compared at the common height min(h_A, h_B).
    Any name in ``distances.METRICS`` or a callable may be used for d; the
    result is a metric whenever d is one.
    """
    f = ds.METRICS[metric] if isinstance(metric, str) else metric
    a, b = _as_ivfn(a), _as_ivfn(b)
    h = min(a.height, b.height)
    du = f(a.upper, b.upper, **kwargs)
    dl = f(_rescale(a.lower, a.height, h), _rescale(b.lower, b.height, h), **kwargs)
    if np.isinf(p):
        core = np.maximum(du, dl)
    else:
        core = (weight * du**p + (1 - weight) * dl**p) ** (1 / p)
    return core + (1 - weight) * abs(a.height - b.height)


def ivfn_hausdorff(a, b):
    """max of the sup-Hausdorff distances of the upper and lower functions."""
    return ivfn_distance(a, b, metric="hausdorff_sup", p=np.inf)


def ivfn_signed_distance(a, b):
    """Signed distance: mean of the Yao–Wu signed distances of the two functions
    [YaoWu2000; Torkian2014]. For the alpha-beta-value signed distances of
    [AkbariHesamian2018] and the interval-valued fuzzy distance of [HesamianAkbari2020],
    see those papers."""
    a, b = _as_ivfn(a), _as_ivfn(b)
    return 0.5 * (ds.signed_distance(a.lower, b.lower) + ds.signed_distance(a.upper, b.upper))


def ivfn_mean(sample):
    """Cut-wise (Aumann) mean of the lower and upper functions: one IVFN."""
    from .statistics import mean

    return IVFNSample(mean(sample.upper), mean(sample.lower), sample.height, check=False)


def ivfn_variance(sample, ddof=1, **kwargs):
    """Fréchet variance: average squared ``ivfn_distance`` to the IVFN mean."""
    if sample.n <= ddof:
        raise ValueError(f"variance needs more than ddof={ddof} numbers, got n={sample.n}")
    d = ivfn_distance(sample, ivfn_mean(sample), **kwargs)
    return float(np.sum(d**2) / (sample.n - ddof))


def _as_ivfn(x):
    if isinstance(x, IVFNSample):
        return x
    if isinstance(x, FuzzySample):
        return IVFNSample(x)
    v = np.atleast_1d(np.asarray(x, dtype=float))
    return IVFNSample(LRSample(v, v, 0.0, 0.0))
