"""Four ways of generating a sample of fuzzy numbers from a given distribution F.

==================  ==============================================  =================
function            what follows F                                  returns
==================  ==============================================  =================
epistemic           the hidden crisp value (``origin``) behind      LRSample
                    each fuzzy observation
matched             a chosen characteristic of each fuzzy number    LRSample
                    (centroid, expected value, core midpoint, ...)
fuzzy_parameter     X~ = Q(U; Theta~): F with fuzzy parameters,     AlphaCutSample
                    propagated by the extension principle
piecewise           origin or a characteristic, with random         AlphaCutSample
                    piecewise-linear shapes (PLFN)
==================  ==============================================  =================

``dist`` arguments accept a frozen ``scipy.stats`` distribution, the name of a
``scipy.stats`` distribution together with ``dist_params``, or any callable
``f(size, rng) -> array``. Spread, width and shape arguments accept a
non-negative number (constant), a frozen distribution, a callable, or None.

References
----------
[Kwakernaak1978] Kwakernaak, H. (1978). Fuzzy random variables - I. Definitions and
    theorems. Information Sciences, 15(1), 1-29.
[PuriRalescu1986] Puri, M. L., & Ralescu, D. A. (1986). Fuzzy random variables. Journal
    of Mathematical Analysis and Applications, 114(2), 409-422.
[CousoDubois2014] Couso, I., & Dubois, D. (2014). Statistical reasoning with set-valued
    information: Ontic vs. epistemic views. International Journal of Approximate
    Reasoning, 55(7), 1502-1518.
[Zadeh1975] Zadeh, L. A. (1975). The concept of a linguistic variable and its
    application to approximate reasoning - I. Information Sciences, 8(3), 199-249.
[Nguyen1978] Nguyen, H. T. (1978). A note on the extension principle for fuzzy sets.
    Journal of Mathematical Analysis and Applications, 64(2), 369-380.
[Nelsen2006] Nelsen, R. B. (2006). An Introduction to Copulas (2nd ed.). Springer.
[Coroianu2013] Coroianu, L., Gagolewski, M., & Grzegorzewski, P. (2013). Nearest
    piecewise linear approximation of fuzzy numbers. Fuzzy Sets and Systems, 233, 26-51.
[Romaniuk2024] Romaniuk, M., Grzegorzewski, P., & Parchami, A. (2024). FuzzySimRes:
    Epistemic bootstrap - an efficient tool for statistical inference based on imprecise
    data. The R Journal, 16(1).
"""
from __future__ import annotations

import itertools

import numpy as np
from scipy import stats

from .numbers import AlphaCutSample, FuzzySample, LRSample


# ----------------------------------------------------------------------------
# helpers
# ----------------------------------------------------------------------------
def _check_n(n):
    if not isinstance(n, (int, np.integer)) or n < 0:
        raise ValueError(f"n must be a non-negative integer, got {n!r}")
    return int(n)


def _rng(seed):
    return seed if isinstance(seed, np.random.Generator) else np.random.default_rng(seed)


def _resolve_dist(dist, dist_params=None):
    if isinstance(dist, str):
        family = getattr(stats, dist, None)
        if family is None:
            raise ValueError(f"scipy.stats has no distribution named {dist!r}")
        return family(**(dist_params or {}))
    if dist_params:
        raise ValueError("dist_params is only used when dist is a name")
    return dist


class Conditional:
    """A spread/width/increment that depends on the crisp value x it surrounds.

    ``Conditional(fn, noise)`` draws ``fn(x) * noise``; ``noise`` is a number,
    frozen distribution or callable as for any other spec (default 1).
    Build one with :func:`proportional` or :func:`conditional`.
    """

    def __init__(self, fn, noise=1.0):
        self.fn = fn
        self.noise = noise

    def draw_given(self, x, size, rng):
        base = np.asarray(self.fn(np.asarray(x, dtype=float)), dtype=float)
        if len(size) == 2:
            base = base[:, None]
        return base * _draw(self.noise, size, rng, "noise", kind="any")


def proportional(c, noise=1.0):
    """Spread equal to ``c * |x| * noise`` (relative imprecision, like a measuring device)."""
    return Conditional(lambda x: c * np.abs(x), noise)


def conditional(fn, noise=1.0):
    """Spread equal to ``fn(x) * noise`` for any non-negative function ``fn``."""
    return Conditional(fn, noise)


def _draw(spec, size, rng, name="value", kind="nonneg", x=None):
    """Draw ``size`` values from a number / frozen distribution / callable / None.

    ``kind`` is "any", "nonneg" or "positive" and is checked on the result.
    A :class:`Conditional` spec is evaluated at the crisp values ``x``.
    """
    size = tuple(np.atleast_1d(size))
    if isinstance(spec, Conditional):
        if x is None:
            raise ValueError(f"{name}: a conditional spec needs the crisp values")
        out = spec.draw_given(x, size, rng)
    elif spec is None:
        out = np.zeros(size)
    elif np.ndim(spec) == 0 and isinstance(spec, (int, float, np.number)):
        out = np.full(size, float(spec))
    elif hasattr(spec, "rvs"):
        out = np.asarray(spec.rvs(size=size, random_state=rng), dtype=float)
    elif callable(spec):
        out = np.asarray(spec(size, rng), dtype=float)
    else:
        out = np.broadcast_to(np.asarray(spec, dtype=float), size).copy()
    if out.shape != size:
        out = np.broadcast_to(out, size).copy()
    if not np.all(np.isfinite(out)):
        raise ValueError(f"{name} contains NaN or infinite values")
    if kind == "positive" and np.any(out <= 0):
        raise ValueError(f"{name} must be positive")
    if kind == "nonneg" and np.any(out < 0):
        raise ValueError(f"{name} must be non-negative; use a distribution on [0, inf)")
    return out


def _sides(both, left, right, size, rng, name, kind="nonneg", x=None):
    left = both if left is None else left
    right = both if right is None else right
    return (_draw(left, size, rng, f"left {name}", kind, x),
            _draw(right, size, rng, f"right {name}", kind, x))


def _check_equivariant(sample, characteristic):
    c0 = sample.characteristic(characteristic)
    c1 = sample.shift(1.0).characteristic(characteristic)
    if not np.allclose(c1 - c0, 1.0, atol=1e-8):
        raise ValueError("the characteristic is not translation-equivariant "
                         "(f(A + t) = f(A) + t), so it cannot be matched by shifting")
    return c0


# ----------------------------------------------------------------------------
# 1. epistemic fuzzy data
# ----------------------------------------------------------------------------
def epistemic(dist, n, spread=None, left_spread=None, right_spread=None,
              core_width=0.0, shift=None, shape=1.0, left_shape=None, right_shape=None,
              dist_params=None, seed=None):
    """Fuzzy perceptions of a crisp sample X_1..X_n ~ F [Kwakernaak1978; CousoDubois2014].

    Each X_i (stored as ``sample.origin``) is observed as an LR fuzzy number
    whose core has width ``core_width`` and is centred at ``X_i + eps_i``
    (``eps_i`` drawn from ``shift``, default 0). Spreads are enlarged when
    needed so that X_i always lies in the support.

    Example
    -------
    >>> from scipy import stats
    >>> s = epistemic(stats.norm(10, 2), 500, spread=stats.expon(scale=0.5), seed=1)
    """
    n = _check_n(n)
    rng = _rng(seed)
    dist = _resolve_dist(dist, dist_params)
    spread = stats.expon(scale=1.0) if spread is None and left_spread is None \
        and right_spread is None else spread
    x = _draw(dist, n, rng, "draw from dist", kind="any")
    w = _draw(core_width, n, rng, "core width", x=x)
    eps = _draw(shift, n, rng, "shift", kind="any", x=x)
    l0, r0 = _sides(spread, left_spread, right_spread, n, rng, "spread", x=x)
    pl, pr = _sides(shape, left_shape, right_shape, n, rng, "shape", kind="positive")
    c = x + eps
    ls = l0 + np.maximum(0.0, eps - w / 2)
    rs = r0 + np.maximum(0.0, -eps - w / 2)
    return LRSample(c - w / 2, c + w / 2, ls, rs, pl, pr, origin=x)


# ----------------------------------------------------------------------------
# 2. characteristic-matched fuzzy random variables
# ----------------------------------------------------------------------------
def matched(dist, n, characteristic="centroid", spread=None, left_spread=None,
            right_spread=None, core_width=0.0, shape=1.0, left_shape=None,
            right_shape=None, dist_params=None, seed=None):
    """Fuzzy numbers whose ``characteristic`` is distributed exactly as F [PuriRalescu1986].

    Shape and spreads are drawn first, independently of F; each number is then
    translated so that its characteristic equals C_i ~ F. This works for any
    translation-equivariant characteristic f (f(A + t) = f(A) + t): centroid,
    expected value, core or support midpoint, or a user callable.
    """
    n = _check_n(n)
    rng = _rng(seed)
    dist = _resolve_dist(dist, dist_params)
    spread = stats.expon(scale=1.0) if spread is None and left_spread is None \
        and right_spread is None else spread
    target = _draw(dist, n, rng, "draw from dist", kind="any")
    w = _draw(core_width, n, rng, "core width", x=target)
    ls, rs = _sides(spread, left_spread, right_spread, n, rng, "spread", x=target)
    pl, pr = _sides(shape, left_shape, right_shape, n, rng, "shape", kind="positive")
    base = LRSample(-w / 2, w / 2, ls, rs, pl, pr)
    c0 = _check_equivariant(base, characteristic)
    out = base.shift(target - c0)
    out.target = target
    return out


# ----------------------------------------------------------------------------
# 3. fuzzy-parameter quantile transform
# ----------------------------------------------------------------------------
def _param_cut(spec, alphas):
    """Alpha-cuts of a parameter: crisp number, (a, b, c) triangle or (a, b, c, d) trapezoid."""
    if isinstance(spec, FuzzySample):
        if spec.n != 1:
            raise ValueError("a fuzzy parameter given as a sample must have length 1")
        lo, up = spec.alpha_cut(alphas)
        return lo[0], up[0], bool(np.any(up[0] > lo[0]))
    if np.ndim(spec) == 0:
        v = np.full(alphas.size, float(spec))
        return v, v, False
    spec = tuple(float(s) for s in spec)
    if len(spec) == 3:
        a, b, c = spec
        d, c = c, b
    elif len(spec) == 4:
        a, b, c, d = spec
    else:
        raise ValueError("a fuzzy parameter is (a, b, c) or (a, b, c, d)")
    if not a <= b <= c <= d:
        raise ValueError(f"fuzzy parameter {spec} is not ordered")
    return a + (b - a) * alphas, d - (d - c) * alphas, True


def fuzzy_parameter(family, n, params, alphas=21, search="vertices", grid=9, seed=None):
    """X~_i = Q(U_i; Theta~): the quantile function of F with fuzzy parameters [Zadeh1975; Nguyen1978].

    ``family`` is a ``scipy.stats`` distribution (or its name, or any object
    with a vectorised ``ppf``); ``params`` maps each parameter name (shape
    names, ``loc``, ``scale``) to a crisp number, a triangular ``(a, b, c)`` or
    trapezoidal ``(a, b, c, d)`` fuzzy number, or any fuzzy sample of length 1
    (e.g. an LR number with curved shapes).

    By the extension principle, the alpha-cut of X~_i is the range of
    ``Q(U_i; theta)`` over the alpha-cut box of the parameters. With
    ``search="vertices"`` only the box corners are evaluated: exact whenever Q
    is monotone in each parameter (true for location, scale and most shape
    parameters). ``search="grid"`` evaluates ``grid`` points per fuzzy
    parameter for non-monotone cases.

    If every fuzzy parameter has a one-point core, ``sample.origin`` holds
    Q(U_i; theta_core): an exact sample from F(theta_core) lying in each core.
    """
    n = _check_n(n)
    rng = _rng(seed)
    if isinstance(family, str):
        family = getattr(stats, family)
    alphas = np.linspace(0, 1, alphas) if np.ndim(alphas) == 0 else np.asarray(alphas, float)
    u = rng.uniform(size=n)

    cuts = {k: _param_cut(v, alphas) for k, v in params.items()}
    names = list(cuts)
    if search == "vertices":
        options = [(0.0, 1.0) if cuts[k][2] else (0.0,) for k in names]
    elif search == "grid":
        options = [tuple(np.linspace(0, 1, grid)) if cuts[k][2] else (0.0,) for k in names]
    else:
        raise ValueError("search must be 'vertices' or 'grid'")

    lower = np.full((n, alphas.size), np.inf)
    upper = np.full((n, alphas.size), -np.inf)
    with np.errstate(all="ignore"):
        for combo in itertools.product(*options):
            kw = {k: (cuts[k][0] + t * (cuts[k][1] - cuts[k][0]))[None, :]
                  for k, t in zip(names, combo, strict=False)}
            q = family.ppf(u[:, None], **kw)
            lower = np.fmin(lower, q)
            upper = np.fmax(upper, q)
    if not (np.all(np.isfinite(lower)) and np.all(np.isfinite(upper))):
        raise ValueError("quantile function returned non-finite values; "
                         "check that every parameter cut lies in the valid range")
    # points of a higher cut also belong to every lower cut: enforce nesting
    lower = np.minimum.accumulate(lower[:, ::-1], axis=1)[:, ::-1]
    upper = np.maximum.accumulate(upper[:, ::-1], axis=1)[:, ::-1]

    origin = None
    if all(cuts[k][0][-1] == cuts[k][1][-1] for k in names):
        origin = family.ppf(u, **{k: cuts[k][0][-1] for k in names})
    return AlphaCutSample(alphas, lower, upper, origin=origin, u=u)


# ----------------------------------------------------------------------------
# 4. random piecewise-linear fuzzy numbers
# ----------------------------------------------------------------------------
def piecewise(dist, n, knots=4, increment=None, left_increment=None, right_increment=None,
              core_width=0.0, characteristic="origin", dist_params=None, seed=None):
    """Random piecewise-linear fuzzy numbers (PLFN) with ``knots`` + 1 alpha levels [Coroianu2013].

    Starting from the core, each lower (upper) alpha-cut endpoint moves left
    (right) by an independent random ``increment``, so the shapes themselves
    are random. With ``characteristic="origin"`` the core is centred at
    X_i ~ F (epistemic reading); any other translation-equivariant
    characteristic is matched to F exactly, as in :func:`matched`.
    """
    n = _check_n(n)
    rng = _rng(seed)
    dist = _resolve_dist(dist, dist_params)
    if increment is None and left_increment is None and right_increment is None:
        increment = stats.expon(scale=1.0 / knots)
    alphas = np.linspace(0, 1, knots + 1)
    value = _draw(dist, n, rng, "draw from dist", kind="any")
    w = _draw(core_width, n, rng, "core width", x=value)
    dl, dr = _sides(increment, left_increment, right_increment, (n, knots), rng, "increment",
                    x=value)
    lower = -w[:, None] / 2 - np.concatenate([np.cumsum(dl[:, ::-1], axis=1)[:, ::-1],
                                              np.zeros((n, 1))], axis=1)
    upper = w[:, None] / 2 + np.concatenate([np.cumsum(dr[:, ::-1], axis=1)[:, ::-1],
                                             np.zeros((n, 1))], axis=1)
    if characteristic == "origin":
        base = AlphaCutSample(alphas, lower, upper, origin=np.zeros(n))
        return base.shift(value)
    base = AlphaCutSample(alphas, lower, upper)
    c0 = _check_equivariant(base, characteristic)
    out = base.shift(value - c0)
    out.target = value
    return out


# ----------------------------------------------------------------------------
# fuzzifying given data, multivariate data and regression data
# ----------------------------------------------------------------------------
def from_crisp(x, method="epistemic", seed=None, **kwargs):
    """Fuzzify given crisp data ``x`` with :func:`epistemic` (x becomes the origin)
    or :func:`matched` (x becomes the matched characteristic)."""
    x = np.asarray(x, dtype=float).ravel()
    if not np.all(np.isfinite(x)):
        raise ValueError("crisp data must be finite; remove or impute NaN values first")
    gen = {"epistemic": epistemic, "matched": matched, "piecewise": piecewise}[method]
    return gen(lambda size, rng: x, x.size, seed=seed, **kwargs)


def multivariate(dist, n, method="epistemic", seed=None, **kwargs):
    """Fuzzy samples whose underlying crisp vectors follow a joint law or copula [Nelsen2006].

    ``dist`` is a frozen multivariate scipy distribution (e.g.
    ``multivariate_normal``) or a callable ``f(size, rng) -> (size, d)``; any
    copula model can be passed this way. Each margin is fuzzified with
    ``method`` (epistemic, matched or piecewise) using ``kwargs``. Returns a
    list of d samples, one per coordinate; dependence lives in the origins
    (epistemic) or in the matched characteristics (matched).
    """
    rng = _rng(seed)
    z = dist.rvs(size=n, random_state=rng) if hasattr(dist, "rvs") else dist(n, rng)
    z = np.asarray(z, dtype=float).reshape(n, -1)
    return [from_crisp(z[:, j], method=method, seed=rng, **kwargs) for j in range(z.shape[1])]


def regression(X, coef, intercept=0.0, noise=None, method="matched", seed=None, **kwargs):
    """Simulated data for fuzzy regression: crisp inputs, fuzzy responses.

    y_i = intercept + X_i . coef + e_i with e_i drawn from ``noise`` (a frozen
    distribution, default N(0, 1)); the response is fuzzified with ``method``
    (matched: the chosen characteristic equals y_i; epistemic: y_i is the
    hidden origin). Spreads may depend on y through :func:`proportional` or
    :func:`conditional`. Returns the fuzzy response sample.
    """
    rng = _rng(seed)
    X = np.atleast_2d(np.asarray(X, dtype=float))
    if X.shape[0] == 1 and np.ndim(coef) == 0:
        X = X.T
    mu = intercept + X @ np.atleast_1d(np.asarray(coef, dtype=float))
    noise = stats.norm(0, 1) if noise is None else noise
    y = mu + _draw(noise, mu.size, rng, "noise", kind="any")
    out = from_crisp(y, method=method, seed=rng, **kwargs)
    return out
