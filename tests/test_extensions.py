import numpy as np
import pytest
from scipy import stats

import fuzzysample as fs


# --- arithmetic --------------------------------------------------------------
def test_lr_addition_stays_lr_and_is_exact():
    a = fs.triangular([0, 1], [1, 2], [3, 4])
    b = fs.triangular([1, 1], [2, 1], [2, 5])
    c = a + b
    assert isinstance(c, fs.LRSample)
    assert np.allclose(c.alpha_cut(0)[0], [1, 2]) and np.allclose(c.alpha_cut(0)[1], [5, 9])
    assert np.allclose((a + b).centroid, a.centroid + b.centroid)


def test_subtraction_and_negation():
    a = fs.triangular(0, 1, 3)
    d = a - a
    lo, up = d.support
    assert np.allclose(lo, -3) and np.allclose(up, 3)  # A - A != 0 for fuzzy numbers
    assert np.allclose((-a).support[0], -3) and np.allclose((-a).support[1], 0)


def test_scalar_multiplication_signs():
    a = fs.LRSample(1.0, 2.0, 1.0, 3.0, 2.0, 0.5)
    m = a * -2
    assert isinstance(m, fs.LRSample)
    assert np.allclose(m.support[0], -10) and np.allclose(m.support[1], 0)
    assert np.allclose(m.centroid, -2 * a.centroid)


def test_fuzzy_product_and_division_match_interval_arithmetic():
    a = fs.triangular(1, 2, 3)
    b = fs.triangular(-1, 1, 2)
    p = a * b
    assert np.allclose(p.support[0], -3) and np.allclose(p.support[1], 6)
    q = a / fs.triangular(1, 2, 4)
    assert np.allclose(q.support[0], 0.25) and np.allclose(q.support[1], 3)
    with pytest.raises(ZeroDivisionError):
        a / b


def test_apply_monotone():
    a = fs.triangular(0.5, 1.0, 2.0)
    e = a.apply(np.exp)
    assert np.allclose(e.core[0], np.e) and np.allclose(e.support[1], np.exp(2))
    r = a.apply(lambda x: 1 / x, increasing=False)
    assert np.allclose(r.support[0], 0.5) and np.allclose(r.support[1], 2)


def test_broadcast_length_one():
    s = fs.matched(stats.norm(), 20, seed=0)
    t = s + fs.triangular(0, 1, 2)
    assert t.n == 20 and np.allclose(t.centroid, s.centroid + 1)


# --- distances -----------------------------------------------------------------
def test_distances_basic_properties():
    a = fs.triangular([0, 0], [1, 1], [2, 2])
    b = fs.triangular([0, 1], [1, 2], [2, 3])
    assert np.allclose(fs.rho2(a, a), 0)
    assert np.allclose(fs.rho2(a, b), [0, 1])          # pure translation by 1
    assert np.allclose(fs.hausdorff_sup(a, b), [0, 1])
    assert np.allclose(fs.bertoluzza(a, b), fs.bertoluzza(b, a))
    D = fs.distance_matrix(b)
    assert D.shape == (2, 2) and np.allclose(D, D.T) and np.allclose(np.diag(D), 0)


# --- statistics ----------------------------------------------------------------
def test_mean_variance_median():
    s = fs.matched(stats.norm(5, 1), 4000, spread=0.5, seed=1)
    m = fs.mean(s)
    assert m.n == 1 and abs(m.centroid[0] - 5) < 0.1
    assert abs(fs.variance(s, theta=1) - 1) < 0.1     # constant spreads: variance of centres
    assert fs.median(s).n == 1


def test_epistemic_bootstrap_inside_support_and_antithetic():
    s = fs.epistemic(stats.expon(), 300, spread=stats.uniform(0, 1), seed=2)
    xs = fs.epistemic_bootstrap(s, B=10, method="antithetic", seed=3)
    lo, up = s.support
    assert xs.shape == (10, 300)
    assert np.all((xs >= lo - 1e-12) & (xs <= up + 1e-12))
    # x + mirror = lower_a + upper_a, which for linear shapes lies between the
    # support and core endpoint sums
    pair = xs[:5] + xs[5:]
    clo, cup = s.core
    bounds = np.sort(np.stack([lo + up, clo + cup]), axis=0)
    assert np.all((pair >= bounds[0] - 1e-9) & (pair <= bounds[1] + 1e-9))
    est = fs.epistemic_estimate(s, np.mean, B=200, seed=4)
    assert abs(est["estimate"] - s.origin.mean()) < 0.2


def test_epistemic_test_and_fit():
    s = fs.epistemic(stats.gamma(3), 400, spread=0.3, seed=5)
    r = fs.epistemic_test(s, stats.gamma(3), B=30, seed=6)
    assert r["pvalue_median"] > 0.01
    two = fs.epistemic_test(s, other=fs.epistemic(stats.gamma(3), 400, spread=0.3, seed=7),
                            B=20, seed=8)
    assert 0 <= two["pvalue_mean"] <= 1
    fit = fs.fit_epistemic(s, stats.gamma, B=10, seed=9, floc=0)
    assert abs(fit["params"][0] - 3) < 0.8


# --- new generators ------------------------------------------------------------
def test_proportional_spreads():
    s = fs.epistemic(stats.uniform(1, 9), 1000, spread=fs.proportional(0.1), seed=10)
    assert np.allclose(s.left_spread, 0.1 * s.origin)
    m = fs.matched(stats.uniform(1, 9), 500, characteristic="centroid",
                   spread=fs.conditional(np.sqrt, stats.uniform(0.5, 1)), seed=11)
    assert np.allclose(m.centroid, m.target)


def test_from_crisp_keeps_data():
    x = np.array([1.0, 5.0, -2.0])
    s = fs.from_crisp(x, spread=0.5, seed=0)
    assert np.allclose(s.origin, x)
    m = fs.from_crisp(x, method="matched", characteristic="expected_value",
                      left_spread=1.0, right_spread=2.0)
    assert np.allclose(m.expected_value, x)


def test_multivariate_preserves_dependence():
    mv = stats.multivariate_normal([0, 0], [[1, 0.8], [0.8, 1]])
    xs = fs.multivariate(mv, 3000, method="matched", spread=0.3, seed=12)
    assert len(xs) == 2
    r = np.corrcoef(xs[0].centroid, xs[1].centroid)[0, 1]
    assert abs(r - 0.8) < 0.05


def test_regression_data_recovers_coefficients():
    rng = np.random.default_rng(13)
    X = rng.normal(size=(2000, 2))
    y = fs.regression(X, [2.0, -1.0], intercept=3.0, noise=stats.norm(0, 0.5),
                      spread=fs.proportional(0.05), seed=14)
    A = np.column_stack([np.ones(len(X)), X])
    beta = np.linalg.lstsq(A, y.centroid, rcond=None)[0]
    assert np.allclose(beta, [3, 2, -1], atol=0.1)


def test_fuzzy_parameter_with_curved_fuzzy_parameter():
    scale = fs.LRSample(2.0, 2.0, 0.5, 1.0, 2.0, 0.5)
    s = fs.fuzzy_parameter(stats.expon, 200, {"scale": scale}, alphas=41, seed=15)
    e = -np.log1p(-s.u)
    lo, up = scale.alpha_cut(s.alphas)
    assert np.allclose(s.lower, e[:, None] * lo) and np.allclose(s.upper, e[:, None] * up)
    assert np.allclose(s.origin, 2 * e)


# --- containers, io --------------------------------------------------------------
def test_value_ambiguity_triangular():
    a = fs.triangular(0, 1, 3)
    # value = int a (lo+up) = int a (a + 3 - 2a) = int (3a - a^2) = 3/2 - 1/3
    assert np.allclose(a.value, 1.5 - 1 / 3, atol=1e-4)
    # ambiguity = int a (up - lo) = int a (3 - 3a) = 1/2
    assert np.allclose(a.ambiguity, 0.5, atol=1e-4)


def test_save_load_roundtrip(tmp_path):
    s = fs.epistemic(stats.norm(), 50, seed=16)
    fs.save(s, tmp_path / "a.npz")
    t = fs.load(tmp_path / "a.npz")
    assert np.allclose(t.centroid, s.centroid) and np.allclose(t.origin, s.origin)
    p = fs.fuzzy_parameter(stats.expon, 20, {"scale": (1, 2, 3)}, seed=17)
    fs.save(p, tmp_path / "b.npz")
    q = fs.load(tmp_path / "b.npz")
    assert np.allclose(q.lower, p.lower) and np.allclose(q.u, p.u)


def test_dataframe_roundtrip():
    pytest.importorskip("pandas")
    s = fs.matched(stats.norm(), 30, shape=2.0, seed=18)
    t = fs.LRSample.from_dataframe(s.to_dataframe())
    assert np.allclose(t.centroid, s.centroid)
    a = fs.piecewise(stats.norm(), 30, knots=4, seed=19)
    b = fs.AlphaCutSample.from_dataframe(a.to_dataframe())
    assert np.allclose(b.lower, a.lower)


def test_concat_and_contains_and_describe():
    a = fs.epistemic(stats.norm(), 10, seed=20)
    b = fs.epistemic(stats.norm(), 5, seed=21)
    c = fs.concat([a, b])
    assert c.n == 15 and np.all(c.contains(c.origin))
    d = c.describe()
    assert d["n"] == 15 and d["origin_in_support"] == 1.0


# --- theory: exact laws of the fuzzy-parameter transform -----------------------------
from fuzzysample import theory  # noqa: E402

# gamma: Q increasing in both shape a and scale for every u (stochastic order)
P = {"a": (1.5, 2.0, 2.6), "scale": (2.5, 3.0, 3.8)}


def test_coverage_probability_matches_simulation():
    s = fs.fuzzy_parameter(stats.gamma, 40000, P, alphas=11, seed=30)
    x = np.array([1.0, 2.5, 4.0, 6.0])
    for alpha in (0.0, 0.4, 0.8):
        emp = np.array([np.mean(s.contains(np.full(s.n, xi), alpha)) for xi in x])
        exact = theory.coverage_probability(x, alpha, stats.gamma, P)
        assert np.allclose(emp, exact, atol=0.01)


def test_endpoint_law_is_exact():
    s = fs.fuzzy_parameter(stats.gamma, 5000, P, alphas=[0, 0.5, 1], seed=31)
    for k, alpha in enumerate([0, 0.5]):
        lower_law = theory.endpoint_distribution(stats.gamma, P, alpha, "lower")
        upper_law = theory.endpoint_distribution(stats.gamma, P, alpha, "upper")
        assert stats.kstest(s.lower[:, k], lower_law.cdf).pvalue > 0.01
        assert stats.kstest(s.upper[:, k], upper_law.cdf).pvalue > 0.01


def test_expected_membership_matches_simulation():
    s = fs.fuzzy_parameter(stats.gamma, 20000, P, alphas=101, seed=32)
    x = np.array([1.0, 3.0, 5.0])
    al = np.linspace(0, 1, 101)
    emp = np.array([np.trapezoid([np.mean(s.contains(np.full(s.n, xi), a)) for a in al], al)
                    if hasattr(np, "trapezoid") else
                    np.trapz([np.mean(s.contains(np.full(s.n, xi), a)) for a in al], al)
                    for xi in x])
    assert np.allclose(emp, theory.expected_membership(x, stats.gamma, P), atol=0.01)


def test_extreme_parameters_detects_u_dependent_direction():
    # Weibull shape c: Q = (-log(1-u))**(1/c) rises in c for u < 1 - 1/e, falls above it
    with pytest.raises(ValueError):
        theory.extreme_parameters(stats.weibull_min, {"c": (1.5, 2, 3)}, np.linspace(0, 1, 5))
    with pytest.raises(ValueError):
        theory.extreme_parameters(stats.lognorm, {"s": (0.2, 0.5, 1.0)}, np.linspace(0, 1, 5))
