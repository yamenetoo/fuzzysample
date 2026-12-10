import numpy as np
import pytest
from scipy import stats

import fuzzysample as fs

F = stats.gamma(3, scale=2)


def test_construction_and_characteristics():
    x = fs.ivfn((1, 3, 6), (2, 3, 4), height=0.8)
    assert x.fou_area[0] == pytest.approx(2.5 - 0.8 * 1.0)
    lo, up = x.membership(np.array([2.5, 3.0, 5.0]))
    assert np.allclose(lo, [0.4, 0.8, 0.0]) and np.allclose(up, [0.75, 1.0, 1 / 3])
    assert x.signed_value()[0] == pytest.approx(0.5 * (3.0 + 3.25))
    assert x.centroid[0] == pytest.approx(0.5 * (3.0 + 10 / 3))
    assert np.isnan(x.alpha_cut_lower(0.9)[0][0])


def test_invalid_ivfn_rejected():
    with pytest.raises(ValueError):
        fs.ivfn((2, 3, 4), (1, 3, 6))            # lower wider than upper
    with pytest.raises(ValueError):
        fs.ivfn((1, 3, 6), (2, 3, 4), height=1.5)


def test_ordinary_fuzzy_number_is_degenerate_ivfn():
    a = fs.triangular(1, 2, 4)
    x = fs.IVFNSample(a)
    assert x.fou_area[0] == pytest.approx(0.0)
    assert x.centroid[0] == pytest.approx(a.centroid[0])


def test_generator_keeps_property_of_upper_functions():
    s = fs.interval_valued(F, 4000, spread=stats.expon(scale=0.5), height=0.9, seed=1)
    assert s.is_valid() and s.height == 0.9
    assert fs.ks_check(s.upper, F, "centroid").pvalue > 1e-3
    lo_core, up_core = s.lower.core
    assert np.allclose(lo_core, s.upper.core[0]) and np.allclose(up_core, s.upper.core[1])
    e = fs.interval_valued(F, 300, method="epistemic", spread=0.3, seed=2)
    assert e.origin is not None and e.is_valid()


def test_from_fuzzy_alpha_cut_sample():
    p = fs.piecewise(stats.norm(), 50, seed=3)
    s = fs.from_fuzzy(p, shrink=stats.uniform(0.2, 0.5), height=0.6, seed=4)
    assert s.is_valid()
    with pytest.raises(ValueError):
        fs.from_fuzzy(p, shrink=1.5)


def test_arithmetic_stays_valid_and_matches_components():
    s = fs.interval_valued(F, 200, spread=0.4, height=0.9, seed=5)
    x = fs.ivfn((1, 3, 6), (2, 3, 4), height=0.7)
    for r in (s + x, s - x, 2 * s, s * x, s + fs.triangular(0, 1, 2), -s, s + 1.5):
        assert r.is_valid()
    r = s + x
    assert r.height == 0.7
    assert np.allclose(r.upper.centroid, (s.upper + x.upper).centroid)
    # lower cut of the sum at level a <= 0.7 is the sum of the lower cuts
    a = 0.5
    lo = r.alpha_cut_lower(a)[0]
    assert np.allclose(lo, s.alpha_cut_lower(a)[0] + x.alpha_cut_lower(a)[0], atol=1e-2)


def test_distances_and_statistics():
    s = fs.interval_valued(F, 100, spread=0.4, seed=6)
    t = fs.interval_valued(F, 100, spread=0.8, height=0.7, seed=7)
    u = fs.interval_valued(F, 100, method="piecewise", seed=8)
    for d in (fs.ivfn_distance, fs.ivfn_hausdorff):
        assert np.allclose(d(s, s), 0, atol=1e-9)
        assert np.allclose(d(s, t), d(t, s))
        assert np.all(d(s, u) <= d(s, t) + d(t, u) + 1e-8)
    assert np.allclose(fs.ivfn_signed_distance(s, t), -fs.ivfn_signed_distance(t, s))
    assert np.allclose(fs.ivfn_distance(s, t, metric="hesamian"),
                       fs.ivfn_distance(t, s, metric="hesamian"))
    m = fs.ivfn_mean(s)
    assert m.n == 1 and m.is_valid()
    assert fs.ivfn_variance(s) > 0
