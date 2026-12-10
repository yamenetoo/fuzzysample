"""Fuzzy linear regression: crisp inputs, fuzzy response.

Three estimators share one interface (``fit(X, Y)``, ``predict(X)``, ``score``):

PossibilisticRegression
    Tanaka's linear-programming model [TanakaUejimaAsai1982]. Coefficients are
    symmetric triangular fuzzy numbers A_j = (a_j; c_j); the prediction
    Y_hat(x) = (x'a; |x|'c) is the least-spread fuzzy linear function whose
    h-level set contains the h-level set of every observed response.
FuzzyLeastSquares
    Least squares in Diamond's metric for triangular numbers [Diamond1988]:
    d^2(A, B) = (m_A - m_B)^2 + ((m_A - l_A) - (m_B - l_B))^2
    + ((m_A + r_A) - (m_B + r_B))^2. ``spreads="linear"`` models centre and
    both spreads as linear functions of x (closed form); ``spreads="dlr"`` is
    the doubly linear model of [DUrsoGastaldi2000], where each spread is a
    linear function of the fitted centre.
FuzzyQuantileRegression
    Linear quantile regression [KoenkerBassett1978] fitted separately to the
    lower and upper ends of the alpha-cuts, then made nested again (lower ends
    non-decreasing and upper ends non-increasing in alpha, by monotone
    rearrangement). The tau-th conditional quantile of the fuzzy response is
    returned as an alpha-cut sample.

LR responses are reduced to triangular ones (centre = core midpoint, spreads
to the support) by the first two estimators; the quantile estimator uses the
alpha-cuts directly.

References
----------
[TanakaUejimaAsai1982] Tanaka, H., Uejima, S., & Asai, K. (1982). Linear regression
    analysis with fuzzy model. IEEE Transactions on Systems, Man, and Cybernetics,
    12(6), 903-907.
[Diamond1988] Diamond, P. (1988). Fuzzy least squares. Information Sciences, 46(3),
    141-157.
[DUrsoGastaldi2000] D'Urso, P., & Gastaldi, T. (2000). A least-squares approach to
    fuzzy linear regression analysis. Computational Statistics & Data Analysis, 34(4),
    427-440.
[KoenkerBassett1978] Koenker, R., & Bassett, G. (1978). Regression quantiles.
    Econometrica, 46(1), 33-50.
"""
from __future__ import annotations

import warnings

import numpy as np
from scipy.optimize import least_squares, linprog

from .distances import METRICS
from .numbers import AlphaCutSample, FuzzySample, LRSample


def _design(X, fit_intercept):
    X = np.asarray(X, dtype=float)
    if X.ndim == 1:
        X = X[:, None]
    if X.ndim != 2:
        raise ValueError("X must be a 1-D or 2-D array of crisp inputs")
    if not np.all(np.isfinite(X)):
        raise ValueError("X must be finite")
    return np.column_stack([np.ones(X.shape[0]), X]) if fit_intercept else X


def _response(Y, n):
    if not isinstance(Y, FuzzySample):
        raise TypeError("Y must be a fuzzy sample (LRSample or AlphaCutSample)")
    if Y.n != n:
        raise ValueError(f"X has {n} rows but Y has {Y.n} fuzzy numbers")
    return Y


def _triangular_parts(Y):
    """Centre, left and right spreads of the triangular reduction of Y."""
    (s_lo, s_up), (c_lo, c_up) = Y.support, Y.core
    m = 0.5 * (c_lo + c_up)
    return m, m - s_lo, s_up - m


class _FuzzyRegressor:
    """Shared interface: fit / predict / score / summary."""

    def __init__(self, fit_intercept=True):
        self.fit_intercept = fit_intercept
        self._fitted = False

    def _check(self):
        if not self._fitted:
            raise RuntimeError("call fit(X, Y) first")

    def score(self, X, Y, metric="bertoluzza", **kwargs):
        """Mean distance between predicted and observed fuzzy responses (lower is better).

        ``metric`` is a name from ``fuzzysample.distances.METRICS`` or a callable.
        """
        Yhat = self.predict(X)
        Y = _response(Y, Yhat.n)
        f = METRICS[metric] if isinstance(metric, str) else metric
        return float(np.mean(f(Yhat, Y, **kwargs)))

    def fit_predict(self, X, Y):
        """Fit the model and return the fitted fuzzy responses."""
        return self.fit(X, Y).predict(X)

    def _names(self, p):
        return (["intercept"] if self.fit_intercept else []) + \
            [f"x{j + 1}" for j in range(p - int(self.fit_intercept))]


# ----------------------------------------------------------------------------
class PossibilisticRegression(_FuzzyRegressor):
    """Tanaka's possibilistic linear regression [TanakaUejimaAsai1982].

    Parameters
    ----------
    h : float in [0, 1)
        Degree of fit: the h-level set of every prediction must contain the
        h-level set of the observed response. Larger h gives wider coefficients.
    fit_intercept : bool

    Attributes after fitting: ``center_`` (a), ``spread_`` (c), both of length
    p (+1 with intercept), and ``vagueness_`` = sum_i |x_i|'c, the minimised
    total spread.
    """

    def __init__(self, h=0.0, fit_intercept=True):
        super().__init__(fit_intercept)
        if not 0.0 <= h < 1.0:
            raise ValueError("h must lie in [0, 1)")
        self.h = float(h)

    def fit(self, X, Y):
        Z = _design(X, self.fit_intercept)
        Y = _response(Y, Z.shape[0])
        n, p = Z.shape
        lo, up = Y.alpha_cut(self.h)
        A = np.abs(Z)
        k = 1.0 - self.h
        # variables [a (free), c (>= 0)]; minimise sum_i |x_i|'c
        cost = np.concatenate([np.zeros(p), A.sum(axis=0)])
        # x'a + k|x|'c >= up   ->  -x'a - k|x|'c <= -up
        # x'a - k|x|'c <= lo
        A_ub = np.vstack([np.hstack([-Z, -k * A]), np.hstack([Z, -k * A])])
        b_ub = np.concatenate([-up, lo])
        bounds = [(None, None)] * p + [(0, None)] * p
        res = linprog(cost, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
        if res.status != 0:
            raise RuntimeError(f"linear program failed: {res.message}")
        self.center_, self.spread_ = res.x[:p], res.x[p:]
        self.vagueness_ = float(res.fun)
        self._fitted = True
        return self

    def predict(self, X):
        """Predicted fuzzy responses: symmetric triangular (x'a; |x|'c)."""
        self._check()
        Z = _design(X, self.fit_intercept)
        m, s = Z @ self.center_, np.abs(Z) @ self.spread_
        return LRSample(m, m, s, s)

    def summary(self):
        """Fitted fuzzy coefficients as text."""
        self._check()
        rows = [f"{nm:>10s}  ({a: .4f}; {c:.4f})" for nm, a, c in
                zip(self._names(self.center_.size), self.center_, self.spread_, strict=True)]
        return ("Possibilistic regression (Tanaka), h = %g\n" % self.h
                + "      coef  (centre; spread)\n" + "\n".join(rows)
                + f"\n vagueness  {self.vagueness_:.4f}")


# ----------------------------------------------------------------------------
class FuzzyLeastSquares(_FuzzyRegressor):
    """Fuzzy least squares in Diamond's metric [Diamond1988; DUrsoGastaldi2000].

    Parameters
    ----------
    spreads : {"linear", "dlr"}
        ``"linear"``: m = x'b, l = x'g_l, r = x'g_r (closed form, three OLS fits).
        ``"dlr"``: doubly linear model, l = d_l + e_l m and r = d_r + e_r m
        with m = x'b, fitted jointly by nonlinear least squares.
    fit_intercept : bool

    Predicted spreads that come out negative are set to 0 (with a warning).
    Attributes: ``coef_`` (centre model), ``left_coef_``/``right_coef_``
    (``"linear"``) or ``left_coef_ = (d_l, e_l)``/``right_coef_`` (``"dlr"``),
    and ``rss_``, the residual sum of squared Diamond distances.
    """

    def __init__(self, spreads="linear", fit_intercept=True):
        super().__init__(fit_intercept)
        if spreads not in ("linear", "dlr"):
            raise ValueError("spreads must be 'linear' or 'dlr'")
        self.spreads = spreads

    def fit(self, X, Y):
        Z = _design(X, self.fit_intercept)
        Y = _response(Y, Z.shape[0])
        m, ls, rs = _triangular_parts(Y)
        ols = lambda y: np.linalg.lstsq(Z, y, rcond=None)[0]  # noqa: E731
        b, u, v = ols(m), ols(m - ls), ols(m + rs)
        if self.spreads == "linear":
            self.coef_, self.left_coef_, self.right_coef_ = b, b - u, v - b
        else:
            mh = Z @ b
            dl, el = np.polyfit(mh, ls, 1)[::-1] if np.ptp(mh) > 0 else (ls.mean(), 0.0)
            dr, er = np.polyfit(mh, rs, 1)[::-1] if np.ptp(mh) > 0 else (rs.mean(), 0.0)
            p = Z.shape[1]

            def resid(theta):
                bb, (dl_, el_, dr_, er_) = theta[:p], theta[p:]
                c = Z @ bb
                lh, rh = dl_ + el_ * c, dr_ + er_ * c
                return np.concatenate([m - c, (m - ls) - (c - lh), (m + rs) - (c + rh)])

            sol = least_squares(resid, np.concatenate([b, [dl, el, dr, er]]))
            self.coef_ = sol.x[:p]
            self.left_coef_, self.right_coef_ = sol.x[p:p + 2], sol.x[p + 2:]
        Yh = self._parts(Z, warn=False)
        self.rss_ = float(np.sum((m - Yh[0]) ** 2 + ((m - ls) - (Yh[0] - Yh[1])) ** 2
                                 + ((m + rs) - (Yh[0] + Yh[2])) ** 2))
        self._fitted = True
        return self

    def _parts(self, Z, warn=True):
        c = Z @ self.coef_
        if self.spreads == "linear":
            ls, rs = Z @ self.left_coef_, Z @ self.right_coef_
        else:
            ls = self.left_coef_[0] + self.left_coef_[1] * c
            rs = self.right_coef_[0] + self.right_coef_[1] * c
        if warn and (np.any(ls < 0) or np.any(rs < 0)):
            warnings.warn("negative predicted spreads were set to 0 (extrapolation?)",
                          RuntimeWarning, stacklevel=3)
        return c, np.maximum(ls, 0.0), np.maximum(rs, 0.0)

    def predict(self, X):
        """Predicted triangular fuzzy responses (m; l, r)."""
        self._check()
        c, ls, rs = self._parts(_design(X, self.fit_intercept))
        return LRSample(c, c, ls, rs)

    def summary(self):
        """Fitted centre and spread models as text."""
        self._check()
        names = self._names(self.coef_.size)
        out = [f"Fuzzy least squares (Diamond metric), spreads = {self.spreads!r}",
               "centre:  " + ", ".join(f"{n} {v: .4f}" for n, v in zip(names, self.coef_, strict=True))]
        if self.spreads == "linear":
            out += ["left:    " + ", ".join(f"{n} {v: .4f}" for n, v in
                                           zip(names, self.left_coef_, strict=True)),
                    "right:   " + ", ".join(f"{n} {v: .4f}" for n, v in
                                           zip(names, self.right_coef_, strict=True))]
        else:
            out += ["left  = %.4f + %.4f * centre" % tuple(self.left_coef_),
                    "right = %.4f + %.4f * centre" % tuple(self.right_coef_)]
        return "\n".join(out + [f"RSS     {self.rss_:.4f}"])


# ----------------------------------------------------------------------------
def _quantile_fit(Z, y, tau):
    """Linear quantile regression by linear programming [KoenkerBassett1978]."""
    n, p = Z.shape
    # y = Z b + u - v, u, v >= 0; minimise tau*sum(u) + (1-tau)*sum(v)
    cost = np.concatenate([np.zeros(p), np.full(n, tau), np.full(n, 1.0 - tau)])
    A_eq = np.hstack([Z, np.eye(n), -np.eye(n)])
    bounds = [(None, None)] * p + [(0, None)] * (2 * n)
    res = linprog(cost, A_eq=A_eq, b_eq=y, bounds=bounds, method="highs")
    if res.status != 0:
        raise RuntimeError(f"quantile regression failed: {res.message}")
    return res.x[:p]


class FuzzyQuantileRegression(_FuzzyRegressor):
    """Alpha-cut-wise linear quantile regression of a fuzzy response [KoenkerBassett1978].

    Parameters
    ----------
    tau : float in (0, 1)
        Quantile level (0.5 gives a fuzzy median regression, robust to outliers).
    alphas : int or array
        Alpha levels at which the cut ends are modelled (default 11 levels).
    fit_intercept : bool

    Attributes: ``lower_coef_`` and ``upper_coef_``, arrays of shape
    (len(alphas), p), one quantile-regression fit per cut end and level.
    """

    def __init__(self, tau=0.5, alphas=11, fit_intercept=True):
        super().__init__(fit_intercept)
        if not 0.0 < tau < 1.0:
            raise ValueError("tau must lie in (0, 1)")
        self.tau = float(tau)
        self.alphas = np.linspace(0, 1, alphas) if np.ndim(alphas) == 0 \
            else np.sort(np.asarray(alphas, dtype=float))

    def fit(self, X, Y):
        Z = _design(X, self.fit_intercept)
        Y = _response(Y, Z.shape[0])
        lo, up = Y.alpha_cut(self.alphas)
        self.lower_coef_ = np.array([_quantile_fit(Z, lo[:, k], self.tau)
                                     for k in range(self.alphas.size)])
        self.upper_coef_ = np.array([_quantile_fit(Z, up[:, k], self.tau)
                                     for k in range(self.alphas.size)])
        self._fitted = True
        return self

    def predict(self, X):
        """Predicted tau-quantile fuzzy responses as an AlphaCutSample (nested by construction)."""
        self._check()
        Z = _design(X, self.fit_intercept)
        lo, up = Z @ self.lower_coef_.T, Z @ self.upper_coef_.T
        lo = np.maximum.accumulate(lo, axis=1)                    # non-decreasing in alpha
        up = np.minimum.accumulate(up, axis=1)                    # non-increasing in alpha
        # once the ends cross they stay crossed: collapse those levels to one point
        for i in np.flatnonzero(lo[:, -1] > up[:, -1]):
            k = int(np.argmax(lo[i] > up[i]))
            c = 0.5 * (lo[i, k] + up[i, k])
            if k > 0:
                c = min(max(c, lo[i, k - 1]), up[i, k - 1])
            lo[i, k:] = up[i, k:] = c
        return AlphaCutSample(self.alphas, lo, up)

    def summary(self):
        """Coefficients of the cut ends at alpha = 0 and alpha = 1."""
        self._check()
        names = self._names(self.lower_coef_.shape[1])
        fmt = lambda c: ", ".join(f"{n} {v: .4f}" for n, v in zip(names, c, strict=True))  # noqa: E731
        return "\n".join([f"Fuzzy quantile regression, tau = {self.tau:g}",
                          "support lower: " + fmt(self.lower_coef_[0]),
                          "support upper: " + fmt(self.upper_coef_[0]),
                          "core lower:    " + fmt(self.lower_coef_[-1]),
                          "core upper:    " + fmt(self.upper_coef_[-1])])
