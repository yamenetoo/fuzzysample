"""Intuitionistic fuzzy numbers (IFNs).

An intuitionistic fuzzy number A has a membership function mu_A and a
non-membership function nu_A with mu_A(x) + nu_A(x) <= 1 [Atanassov1986]; the
remainder pi_A(x) = 1 - mu_A(x) - nu_A(x) is the hesitation degree. Here

* mu_A = w * mu_0, with mu_0 a normal fuzzy number (``mu``) and 0 < w <= 1 the
  largest membership degree;
* nu_A = 1 - (1 - u) * mu_1, with mu_1 a normal fuzzy number (``outer``) and
  0 <= u < 1 the smallest non-membership degree;
* w + u <= 1 and every cut of mu_0 lies inside the cut of mu_1 at the same
  level, which together give mu_A + nu_A <= 1.

The triangular IFN <(a1, a2, a3); (a1', a2, a3')> with a1' <= a1 <= a2 <= a3 <= a3'
and heights w, u [Li2010] is mu_0 = (a1, a2, a3), mu_1 = (a1', a2, a3'). One value
of ``w`` and ``u`` is shared by the whole sample.

The interval [mu_A, 1 - nu_A] makes an IFN an interval-valued fuzzy number
[DeschrijverKerre2003]: :meth:`IFNSample.to_ivfn` and :func:`from_ivfn` convert
between the two (for u = 0), so the IVFN tools apply as well.

Arithmetic is component-wise (extension principle on mu_0 and mu_1); the result
has w = min of the w's and u = max of the u's [Li2010]. Distances combine a
fuzzy-number metric on both components with the differences of the heights
[SzmidtKacprzyk2000; Grzegorzewski2004]. Ranking uses the value and ambiguity
indices and the ratio index of [Li2010], computed from alpha-cuts so that they
apply to any LR or piecewise-linear shape and reduce to Li's closed forms for
triangular IFNs.

References
----------
[Atanassov1986] Atanassov, K. T. (1986). Intuitionistic fuzzy sets. Fuzzy Sets and
    Systems, 20(1), 87-96.
[DeschrijverKerre2003] Deschrijver, G., & Kerre, E. E. (2003). On the relationship
    between some extensions of fuzzy set theory. Fuzzy Sets and Systems, 133(2),
    227-235.
[SzmidtKacprzyk2000] Szmidt, E., & Kacprzyk, J. (2000). Distances between
    intuitionistic fuzzy sets. Fuzzy Sets and Systems, 114(3), 505-518.
[Grzegorzewski2004] Grzegorzewski, P. (2004). Distances between intuitionistic fuzzy
    sets and/or interval-valued fuzzy sets based on the Hausdorff metric. Fuzzy Sets
    and Systems, 148(2), 319-328.
[Li2010] Li, D.-F. (2010). A ratio ranking method of triangular intuitionistic fuzzy
    numbers and its application to MADM problems. Computers & Mathematics with
    Applications, 60(6), 1557-1570.
"""
from __future__ import annotations

import numpy as np
from scipy import stats
from scipy.integrate import trapezoid

from . import arithmetic as ar
from . import distances as ds
from .generators import _check_n, _draw, _rng
from .numbers import AlphaCutSample, FuzzySample, LRSample, trapezoidal, triangular

_LEVELS = np.linspace(0.0, 1.0, 1001)


class IFNSample:
    """``n`` intuitionistic fuzzy numbers [Atanassov1986].

    Parameters
    ----------
    mu : FuzzySample
        Normalised membership functions mu_0 (the core of the IFN).
    outer : FuzzySample, optional
        Normal fuzzy numbers mu_1 with nu = 1 - (1 - u) mu_1; must contain ``mu``
        cut by cut. Defaults to ``mu`` (no hesitation apart from the heights).
    w : float in (0, 1]
        Largest membership degree.
    u : float in [0, 1)
        Smallest non-membership degree; w + u <= 1.
    """

    def __init__(self, mu, outer=None, w=1.0, u=0.0, check=True, tol=1e-9):
        if not isinstance(mu, FuzzySample):
            raise TypeError("mu must be a FuzzySample")
        outer = mu if outer is None else outer
        if not isinstance(outer, FuzzySample):
            raise TypeError("outer must be a FuzzySample")
        if mu.n != outer.n:
            if mu.n == 1:
                mu = mu[np.zeros(outer.n, dtype=int)]
            elif outer.n == 1:
                outer = outer[np.zeros(mu.n, dtype=int)]
            else:
                raise ValueError("mu and outer must have the same length")
        w, u = float(w), float(u)
        if not 0.0 < w <= 1.0:
            raise ValueError("w must lie in (0, 1]")
        if not 0.0 <= u < 1.0:
            raise ValueError("u must lie in [0, 1)")
        if w + u > 1.0 + 1e-12:
            raise ValueError("w + u must not exceed 1")
        self.mu, self.outer, self.w, self.u = mu, outer, w, u
        if check and not self.is_valid(tol=tol):
            raise ValueError("every cut of mu must lie inside the cut of outer "
                             "(otherwise mu + nu > 1 somewhere)")

    # ------------------------------------------------------------------ basics
    @property
    def n(self):
        """Number of IFNs in the sample."""
        return self.mu.n

    def __len__(self):
        return self.n

    def __getitem__(self, idx):
        idx = np.atleast_1d(np.arange(self.n)[idx])
        return IFNSample(self.mu[idx], self.outer[idx], self.w, self.u, check=False)

    def __repr__(self):
        return f"IFNSample(n={self.n}, w={self.w:g}, u={self.u:g})"

    def is_valid(self, levels=201, tol=1e-9):
        """True if mu_A + nu_A <= 1 everywhere (cuts of ``mu`` inside cuts of ``outer``)."""
        a = np.linspace(0.0, 1.0, levels)
        ml, mu_ = self.mu.alpha_cut(a)
        ol, ou = self.outer.alpha_cut(a)
        s = tol * (1 + np.abs(ol).max() + np.abs(ou).max())
        return bool(np.all(ml >= ol - s) and np.all(mu_ <= ou + s))

    # ------------------------------------------------------------ cuts, grades
    def alpha_cut(self, alpha):
        """Cut {x: mu_A(x) >= alpha} for 0 <= alpha <= w (NaN above w)."""
        a = np.asarray(alpha, dtype=float)
        lo, up = self.mu.alpha_cut(np.clip(a / self.w, 0.0, 1.0))
        bad = a > self.w + 1e-12
        if np.any(bad):
            lo, up = np.where(bad, np.nan, lo), np.where(bad, np.nan, up)
        return lo, up

    def beta_cut(self, beta):
        """Cut {x: nu_A(x) <= beta} for u <= beta <= 1 (NaN below u)."""
        b = np.asarray(beta, dtype=float)
        lo, up = self.outer.alpha_cut(np.clip((1.0 - b) / (1.0 - self.u), 0.0, 1.0))
        bad = b < self.u - 1e-12
        if np.any(bad):
            lo, up = np.where(bad, np.nan, lo), np.where(bad, np.nan, up)
        return lo, up

    def membership(self, x, i=0):
        """mu_A(x) of number ``i``."""
        return self.w * self.mu.membership(x, i)

    def nonmembership(self, x, i=0):
        """nu_A(x) of number ``i``."""
        return 1.0 - (1.0 - self.u) * self.outer.membership(x, i)

    def hesitation(self, x, i=0):
        """pi_A(x) = 1 - mu_A(x) - nu_A(x) of number ``i``."""
        return 1.0 - self.membership(x, i) - self.nonmembership(x, i)

    # -------------------------------------------------- value, ambiguity, rank
    @staticmethod
    def _value_amb(sample):
        lo, up = sample.alpha_cut(_LEVELS)
        v = trapezoid(_LEVELS * (lo + up), _LEVELS, axis=1)   # (a1 + 4 a2 + a3)/6 for triangles
        a = trapezoid(_LEVELS * (up - lo), _LEVELS, axis=1)   # (a3 - a1)/6 for triangles
        return v, a

    @property
    def value_mu(self):
        """Value of the membership function, w * int alpha (L + U) [Li2010]."""
        return self.w * self._value_amb(self.mu)[0]

    @property
    def value_nu(self):
        """Value of the non-membership function, (1 - u) * int alpha (L' + U') [Li2010]."""
        return (1.0 - self.u) * self._value_amb(self.outer)[0]

    @property
    def ambiguity_mu(self):
        """Ambiguity of the membership function, w * int alpha (U - L) [Li2010]."""
        return self.w * self._value_amb(self.mu)[1]

    @property
    def ambiguity_nu(self):
        """Ambiguity of the non-membership function, (1 - u) * int alpha (U' - L') [Li2010]."""
        return (1.0 - self.u) * self._value_amb(self.outer)[1]

    def value(self, lam=0.5):
        """Weighted value lam * V_mu + (1 - lam) * V_nu [Li2010]."""
        return lam * self.value_mu + (1 - lam) * self.value_nu

    def ambiguity(self, lam=0.5):
        """Weighted ambiguity lam * A_mu + (1 - lam) * A_nu [Li2010]."""
        return lam * self.ambiguity_mu + (1 - lam) * self.ambiguity_nu

    def ratio_index(self, lam=0.5):
        """Li's ratio ranking index V(lam) / (1 + A(lam)); larger means larger [Li2010]."""
        return self.value(lam) / (1.0 + self.ambiguity(lam))

    @property
    def centroid(self):
        """Mean of the centroids of mu_0 and mu_1 (a point summary)."""
        return 0.5 * (self.mu.centroid + self.outer.centroid)

    def describe(self):
        """Summary of values, ambiguities and centroids."""
        def s(v):
            return f"mean {np.mean(v):.4g}, sd {np.std(v):.4g}"
        return "\n".join([repr(self), "V_mu:  " + s(self.value_mu), "V_nu:  " + s(self.value_nu),
                          "A_mu:  " + s(self.ambiguity_mu), "A_nu:  " + s(self.ambiguity_nu),
                          "centroid: " + s(self.centroid)])

    # -------------------------------------------------------------- arithmetic
    def _binary(self, other, op):
        if isinstance(other, IFNSample):
            return IFNSample(op(self.mu, other.mu), op(self.outer, other.outer),
                             min(self.w, other.w), max(self.u, other.u), check=False)
        if isinstance(other, FuzzySample):
            return self._binary(IFNSample(other), op)
        return IFNSample(op(self.mu, other), op(self.outer, other), self.w, self.u, check=False)

    def __add__(self, other):
        return self._binary(other, ar.add)

    __radd__ = __add__

    def __neg__(self):
        return IFNSample(ar.neg(self.mu), ar.neg(self.outer), self.w, self.u, check=False)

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
        """f(A) for a monotone function, applied to both components."""
        return IFNSample(ar.apply(self.mu, func, increasing), ar.apply(self.outer, func, increasing),
                         self.w, self.u, check=False)

    # -------------------------------------------------------------- conversion
    def to_ivfn(self):
        """The equivalent IVFN [mu_A, 1 - nu_A] (needs u = 0) [DeschrijverKerre2003]."""
        from .ivfn import IVFNSample

        if self.u > 0:
            raise ValueError("an IFN with u > 0 has a non-normal upper function; "
                             "IVFNSample needs u = 0")
        return IVFNSample(self.outer, self.mu, self.w, check=False)

    # --------------------------------------------------------------- plotting
    def plot(self, idx=None, ax=None, color=None, alpha_fill=0.25, **kwargs):
        """Plot mu_A (solid) and 1 - nu_A (dashed); the shaded band is the hesitation."""
        import matplotlib.pyplot as plt

        idx = range(min(self.n, 10)) if idx is None else np.atleast_1d(idx)
        ax = ax or plt.gca()
        a = _LEVELS
        ml, mu_ = self.mu.alpha_cut(a)
        ol, ou = self.outer.alpha_cut(a)
        for i in idx:
            xm, ym = np.r_[ml[i], mu_[i][::-1]], self.w * np.r_[a, a[::-1]]
            xo, yo = np.r_[ol[i], ou[i][::-1]], (1 - self.u) * np.r_[a, a[::-1]]
            line, = ax.plot(xm, ym, color=color, **kwargs)
            c = line.get_color()
            ax.plot(xo, yo, color=c, ls="--", **kwargs)
            ax.fill(np.r_[xo, xm[::-1]], np.r_[yo, ym[::-1]], color=c, alpha=alpha_fill, lw=0)
        ax.set_xlabel("x")
        ax.set_ylabel(r"$\mu$ (solid), $1-\nu$ (dashed)")
        return ax


# ----------------------------------------------------------------------------
# constructors and generator
# ----------------------------------------------------------------------------
def tifn(mu, outer, w=1.0, u=0.0):
    """Triangular (or trapezoidal) IFNs from vertex tuples [Li2010].

    ``tifn((a1, a2, a3), (a1p, a2, a3p), w, u)``; the entries may be arrays to build
    a sample. Four-entry tuples give trapezoidal IFNs.
    """
    def make(t):
        t = tuple(t)
        return triangular(*t) if len(t) == 3 else trapezoidal(*t)
    return IFNSample(make(mu), make(outer), w, u)


def _widen(sample, factor):
    """Same core, spreads (cut half-widths beyond the core) multiplied by ``factor`` >= 1."""
    if isinstance(sample, LRSample):
        return LRSample(sample.core_lower, sample.core_upper, sample.left_spread * factor,
                        sample.right_spread * factor, sample.left_shape, sample.right_shape)
    lo, up = sample.lower, sample.upper
    cl, cu = lo[:, -1:], up[:, -1:]
    f = np.asarray(factor, dtype=float)[:, None]
    return AlphaCutSample(sample.alphas, cl - f * (cl - lo), cu + f * (up - cu))


def from_fuzzy(sample, hesitation=0.5, w=1.0, u=0.0, seed=None):
    """IFNs whose membership is ``sample`` and whose 1 - nu widens it by 1 + ``hesitation``.

    ``hesitation`` >= 0 is a number, an array or a distribution (one draw per number):
    the spreads of mu_1 are (1 + hesitation) times those of mu_0, around the same core.
    """
    if not isinstance(sample, FuzzySample):
        raise TypeError("sample must be a FuzzySample")
    rng = _rng(seed)
    h = _draw(hesitation, sample.n, rng, "hesitation")
    return IFNSample(sample, _widen(sample, 1.0 + h), w, u)


def from_ivfn(sample):
    """The IFN equivalent to an IVFN: mu = lower function, 1 - nu = upper [DeschrijverKerre2003]."""
    return IFNSample(sample.lower, sample.upper, w=sample.height, u=0.0, check=False)


def intuitionistic(dist, n, method="matched", hesitation=None, w=1.0, u=0.0, seed=None, **kwargs):
    """Random IFNs whose membership functions come from a fuzzy generator.

    ``method`` is ``"epistemic"``, ``"matched"`` or ``"piecewise"`` (keyword arguments
    are passed on), or a callable ``f(dist, n, seed=..., **kwargs)``. The property
    guaranteed by that generator (crisp origin ~ F, or a matched characteristic ~ F)
    holds for the membership functions mu_0; the non-membership functions are
    obtained with :func:`from_fuzzy`. ``hesitation`` defaults to Uniform(0.2, 1.0).
    """
    from . import generators as g

    n = _check_n(n)
    rng = _rng(seed)
    gen = {"epistemic": g.epistemic, "matched": g.matched, "piecewise": g.piecewise}
    f = method if callable(method) else gen.get(method)
    if f is None:
        raise ValueError(f"unknown method {method!r}")
    mu = f(dist, n, seed=rng, **kwargs)
    hesitation = stats.uniform(0.2, 0.8) if hesitation is None else hesitation
    out = from_fuzzy(mu, hesitation, w, u, seed=rng)
    return out


# ----------------------------------------------------------------------------
# distances, ranking, statistics
# ----------------------------------------------------------------------------
def _as_ifn(x):
    return x if isinstance(x, IFNSample) else IFNSample(x)


def ifn_distance(a, b, metric="bertoluzza", p=2.0, **kwargs):
    """Distance between IFNs [SzmidtKacprzyk2000; Grzegorzewski2004].

    d = ( (d(mu_0^A, mu_0^B)^p + d(mu_1^A, mu_1^B)^p) / 2 )^(1/p) + |w_A - w_B| + |u_A - u_B|,

    with ``metric`` any name in ``fuzzysample.distances.METRICS`` or a callable. It is
    a metric on IFNs and reduces to the chosen fuzzy-number metric when both IFNs
    are ordinary fuzzy numbers (mu_0 = mu_1, w = 1, u = 0).
    """
    a, b = _as_ifn(a), _as_ifn(b)
    f = ds.METRICS[metric] if isinstance(metric, str) else metric
    d_mu = f(a.mu, b.mu, **kwargs)
    d_out = f(a.outer, b.outer, **kwargs)
    return (0.5 * (d_mu ** p + d_out ** p)) ** (1.0 / p) + abs(a.w - b.w) + abs(a.u - b.u)


def ifn_ranking_index(sample, method="ratio", lam=0.5):
    """Ranking index of IFNs: ``"ratio"`` (V/(1+A)) or ``"value"`` (V) of [Li2010]."""
    if method == "ratio":
        return sample.ratio_index(lam)
    if method == "value":
        return sample.value(lam)
    raise ValueError("method must be 'ratio' or 'value'")


def ifn_rank(sample, method="ratio", lam=0.5, descending=False):
    """Ranks 1..n of the IFNs by :func:`ifn_ranking_index` (ties averaged)."""
    from scipy.stats import rankdata

    idx = ifn_ranking_index(sample, method, lam)
    return rankdata(-idx if descending else idx)


def ifn_mean(sample):
    """Component-wise Aumann-type mean (one IFN)."""
    from .statistics import mean

    return IFNSample(mean(sample.mu), mean(sample.outer), sample.w, sample.u, check=False)


def ifn_variance(sample, ddof=1, **kwargs):
    """Frechet variance in :func:`ifn_distance`."""
    if sample.n <= ddof:
        raise ValueError(f"variance needs more than ddof={ddof} numbers, got n={sample.n}")
    d = ifn_distance(sample, ifn_mean(sample), **kwargs)
    return float(np.sum(d ** 2) / (sample.n - ddof))
