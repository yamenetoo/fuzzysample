import numpy as np
import pytest
from scipy import stats

import fuzzysample as fs

A1 = fs.LRSample(7, 7, 1.3, 0.7)          # (7; 1.3, 0.7)_T  -- Hesamian (2020), Example 2
A2 = fs.LRSample(3, 3, 0.4, 0.2)


def test_alpha_values_ends_and_core():
    b, v = fs.alpha_values(A1, [0.0, 0.25, 0.5, 0.75, 1.0])
    assert np.allclose(v[0], [5.7, 6.35, 7.0, 7.35, 7.7])
    assert np.all(np.diff(v[0]) >= 0)


def test_hesamian_matches_definition():
    # Closed form for this pair: 3.1*0.5 + 1.8*5/24 + 3.5*0.5 + 7/24 = 3.96667
    assert fs.hesamian(A1, A2)[0] == pytest.approx(3.9666667, abs=1e-5)


def test_hesamian_metric_properties():
    s = fs.matched(stats.norm(0, 3), 40, spread=stats.expon(), seed=1)
    t = fs.piecewise(stats.norm(0, 3), 40, seed=2)
    u = fs.epistemic(stats.norm(0, 3), 40, spread=0.5, seed=3)
    assert np.allclose(fs.hesamian(s, s), 0)
    assert np.allclose(fs.hesamian(s, t), fs.hesamian(t, s))
    assert np.all(fs.hesamian(s, u) <= fs.hesamian(s, t) + fs.hesamian(t, u) + 1e-8)
    assert np.allclose(fs.hesamian(s + 2.5, t + 2.5), fs.hesamian(s, t), atol=1e-6)
    assert np.allclose(fs.hesamian(s * -2, t * -2), 2 * fs.hesamian(s, t), atol=1e-6)
    assert fs.hesamian(1.0, 4.0)[0] == pytest.approx(3.0)


def test_hesamian_fuzzy_core_and_crisp_case():
    d = fs.hesamian_fuzzy(A1, A2)
    lo, up = d.core
    assert lo[0] == pytest.approx(fs.hesamian(A1, A2)[0], abs=1e-3)
    c = fs.hesamian_fuzzy(fs.triangular(2, 2, 2), 5.0)
    assert np.allclose(c.support, 3.0, atol=1e-9)
    assert fs.is_nested(d)


def test_generalized_difference():
    assert np.allclose(fs.generalized_difference(A1, A1).support, 0.0)
    gd = fs.generalized_difference(A1, 2.0)           # A - b for crisp b
    lo, up = gd.alpha_cut(np.array([0.0, 0.5, 1.0]))
    elo, eup = (A1 - 2.0).alpha_cut(np.array([0.0, 0.5, 1.0]))
    assert np.allclose(lo, elo, atol=1e-3) and np.allclose(up, eup, atol=1e-3)
    # always exists, even where the gH-difference does not
    a, b = fs.triangular(0, 2, 4), fs.trapezoidal(0, 1, 2, 3)
    assert fs.is_nested(fs.generalized_difference(a, b))


def test_fuzzy_abs_and_absolute_error():
    x = fs.triangular(-1, 1, 3)
    lo, up = fs.fuzzy_abs(x).alpha_cut(np.array([0.0, 1.0]))
    assert np.allclose(lo[0], [0, 1]) and np.allclose(up[0], [3, 1])
    e1, e2 = fs.fuzzy_absolute_error(A1, A2), fs.fuzzy_absolute_error(A2, A1)
    assert np.allclose(e1.support, e2.support, atol=1e-6)
    assert np.all(e1.support[0] >= 0)


def test_grzegorzewski_and_signed():
    s = fs.matched(stats.gamma(2), 30, spread=0.3, seed=4)
    t = fs.matched(stats.gamma(2), 30, spread=0.6, seed=5)
    # rho2^2 = 1/2 int (dL^2 + dU^2) = D_{2,1/2}^2
    assert np.allclose(fs.grzegorzewski(s, t, p=2, q=0.5), fs.rho2(s, t), rtol=1e-6)
    assert np.allclose(fs.grzegorzewski(s, s), 0)
    assert np.allclose(fs.grzegorzewski(s, t, p=np.inf, q=0.5) * 2, fs.hausdorff_sup(s, t))
    sd = fs.signed_distance(s, t)
    assert np.allclose(sd, -fs.signed_distance(t, s))
    assert fs.signed_distance(fs.triangular(1, 2, 3), 0.0)[0] == pytest.approx(2.0)
    with pytest.raises(ValueError):
        fs.grzegorzewski(s, t, q=2)


def test_distance_matrix_names():
    s = fs.matched(stats.norm(), 5, spread=0.2, seed=6)
    for m in fs.distances.METRICS:
        D = fs.distance_matrix(s, metric=m)
        assert D.shape == (5, 5) and np.allclose(np.diag(D), 0, atol=1e-9)


def test_references():
    assert "Hesamian" in fs.cite("HesamianAkbari2018")
    assert "fuzzysample" in fs.cite() and "@software" in fs.BIBTEX
    with pytest.raises(KeyError):
        fs.cite("Nobody1900")
