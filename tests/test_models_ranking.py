"""Fuzzy regression estimators and ranking methods (added in 0.5.0)."""
import numpy as np
import pytest

import fuzzysample as fz
from fuzzysample import ranking


@pytest.fixture
def data():
    rng = np.random.default_rng(1)
    X = rng.uniform(0, 10, (80, 2))
    Y = fz.regression(X, [2.0, -1.0], intercept=3.0, method="epistemic", spread=1.0, seed=2)
    return X, Y


# --- regression -------------------------------------------------------------
def test_possibilistic_contains_data(data):
    X, Y = data
    for h in (0.0, 0.5):
        m = fz.PossibilisticRegression(h=h).fit(X, Y)
        lo, up = m.predict(X).alpha_cut(h)
        ylo, yup = Y.alpha_cut(h)
        assert np.all(lo <= ylo + 1e-7) and np.all(up >= yup - 1e-7)
        assert np.all(m.spread_ >= 0)
    # a higher h needs wider coefficients
    assert fz.PossibilisticRegression(h=0.5).fit(X, Y).vagueness_ > \
        fz.PossibilisticRegression(h=0.0).fit(X, Y).vagueness_


def test_least_squares_recovers_exact_model():
    X = np.linspace(0, 5, 30)
    m = 1 + 2 * X
    Y = fz.LRSample(m, m, 0.5 + 0.1 * X, 1.0 + 0.2 * X)
    est = fz.FuzzyLeastSquares().fit(X, Y)
    assert np.allclose(est.coef_, [1, 2]) and np.allclose(est.left_coef_, [0.5, 0.1])
    assert np.allclose(est.right_coef_, [1.0, 0.2]) and est.rss_ < 1e-18
    # spreads 0.5 + 0.05 m are exactly doubly linear
    Y2 = fz.LRSample(m, m, 0.5 + 0.05 * m, 0.2 * m)
    est2 = fz.FuzzyLeastSquares("dlr").fit(X, Y2)
    assert np.allclose(est2.left_coef_, [0.5, 0.05], atol=1e-6)
    assert np.allclose(est2.right_coef_, [0.0, 0.2], atol=1e-6)
    assert est2.score(X, Y2) < 1e-6


def test_least_squares_clips_negative_spreads():
    X = np.linspace(0, 1, 20)
    Y = fz.LRSample(X, X, 1 - X, 1 - X)
    est = fz.FuzzyLeastSquares().fit(X, Y)
    with pytest.warns(RuntimeWarning, match="negative predicted spreads"):
        out = est.predict([5.0])
    assert out.left_spread[0] == 0


def test_quantile_regression_is_nested_and_ordered(data):
    X, Y = data
    q1 = fz.FuzzyQuantileRegression(0.1).fit(X, Y).predict(X)
    q9 = fz.FuzzyQuantileRegression(0.9).fit(X, Y).predict(X)
    assert fz.is_nested(q1) and fz.is_nested(q9)
    assert np.mean(q9.centroid > q1.centroid) > 0.95
    med = fz.FuzzyQuantileRegression(0.5).fit(X, Y)
    assert np.allclose(med.lower_coef_[-1][1:], [2.0, -1.0], atol=0.3)


def test_regression_input_checks(data):
    X, Y = data
    with pytest.raises(ValueError, match="rows"):
        fz.FuzzyLeastSquares().fit(X[:10], Y)
    with pytest.raises(TypeError):
        fz.FuzzyLeastSquares().fit(X, np.zeros(80))
    with pytest.raises(RuntimeError, match="fit"):
        fz.PossibilisticRegression().predict(X)
    with pytest.raises(ValueError):
        fz.FuzzyQuantileRegression(tau=1.5)
    for est in (fz.PossibilisticRegression(), fz.FuzzyLeastSquares("dlr"),
                fz.FuzzyQuantileRegression()):
        assert isinstance(est.fit(X, Y).summary(), str)


# --- ranking ----------------------------------------------------------------
A = fz.triangular([1, 2, 0], [2, 3, 4], [3, 5, 5])


def test_ranking_index_known_values():
    assert np.allclose(fz.ranking_index(A, "yager"), [2, 3.25, 3.25])
    assert np.allclose(fz.ranking_index(A, "centroid"), [2, 10 / 3, 3])
    assert np.allclose(fz.ranking_index(A, "yager"), fz.ranking_index(A, "signed_distance"))
    # Liou-Wang with lam = 0.5 equals Yager; lam = 1 uses the right ends only
    assert np.allclose(fz.ranking_index(A, "liou_wang", lam=0.5), fz.ranking_index(A, "yager"))
    assert np.allclose(fz.ranking_index(A, "liou_wang", lam=1.0), [2.5, 4, 4.5])
    # triangle: y-centroid = 1/3
    assert np.allclose(fz.ranking_index(A, "cheng"), np.hypot([2, 10 / 3, 3], 1 / 3), atol=1e-4)


def test_rank_sort_compare():
    assert list(fz.rank(A, "centroid")) == [1, 3, 2]
    assert list(fz.rank(A, "centroid", descending=True)) == [3, 1, 2]
    assert np.allclose(fz.sort(A, "centroid").centroid, [2, 3, 10 / 3])
    assert list(fz.compare(A[[0, 1]], A[[1, 2]], "yager")) == [-1, 0]
    assert list(fz.compare(A[[0, 1]], A[[1, 2]], "centroid")) == [-1, 1]
    assert fz.compare(A[[0]], A[[2]], "chen")[0] == -1
    with pytest.raises(ValueError, match="unknown method"):
        fz.ranking_index(A, "nope")


def test_all_methods_order_shifted_numbers():
    B = A.shift(1.0)
    for m in ranking.METHODS:
        assert np.all(fz.compare(B, A, m) == 1), m


def test_possibility_degree():
    a, b = fz.triangular(0, 1, 2), fz.triangular(1.5, 2.5, 3.5)
    assert np.isclose(fz.possibility(a, b)[0], 0.25, atol=1e-6)
    assert fz.possibility(b, a)[0] == 1.0
    assert fz.possibility(fz.triangular(0, 0.5, 1), fz.triangular(2, 3, 4))[0] == 0.0
    P = fz.preference_matrix(A)
    assert np.allclose(np.diag(P), 1) and np.all(np.maximum(P, P.T) == 1)
    assert np.isclose(P[0, 1], 0.5, atol=1e-6)
