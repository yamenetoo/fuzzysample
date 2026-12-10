import numpy as np
import pytest
from scipy import stats

import fuzzysample as fs


# --- containers ------------------------------------------------------------
def test_triangular_closed_forms():
    t = fs.triangular([0.0, 1.0], [1.0, 2.0], [3.0, 2.5])
    assert np.allclose(t.centroid, [(0 + 1 + 3) / 3, (1 + 2 + 2.5) / 3])
    assert np.allclose(t.expected_value, [(0 + 2 + 3) / 4, (1 + 4 + 2.5) / 4])
    assert np.allclose(t.area, [1.5, 0.75])


def test_lr_exact_integrals_match_piecewise_on_fine_grid():
    s = fs.LRSample([0, 1], [0.5, 1], [1, 2], [2, 0.5], [0.5, 3], [2, 1])
    fine = s.to_alpha_cuts(4001)
    for name in ("centroid", "expected_value", "area"):
        assert np.allclose(getattr(s, name), getattr(fine, name), atol=1e-4)


def test_membership_agrees_with_alpha_cuts():
    s = fs.LRSample(1.0, 2.0, 1.0, 3.0, 2.0, 0.5)
    lo, up = s.alpha_cut(0.3)
    assert np.allclose(s.membership([lo[0], up[0]]), 0.3)
    generic = fs.FuzzySample.membership(s, np.array([lo[0], up[0], 1.5]))
    assert np.allclose(generic, [0.3, 0.3, 1.0], atol=1e-3)


def test_crisp_number_centroid():
    s = fs.LRSample(2.0, 2.0, 0.0, 0.0)
    assert np.allclose(s.centroid, 2.0)


def test_non_nested_rejected():
    with pytest.raises(ValueError):
        fs.AlphaCutSample([0, 1], [[0.0, -1.0]], [[2.0, 1.0]])


# --- 1. epistemic ----------------------------------------------------------
@pytest.mark.parametrize("shift", [None, stats.norm(0, 1)])
def test_epistemic_origin_in_support(shift):
    s = fs.epistemic(stats.gamma(2, scale=3), 3000, spread=stats.expon(scale=0.5),
                     core_width=stats.uniform(0, 0.4), shift=shift,
                     shape=stats.uniform(0.5, 2), seed=1)
    assert fs.coverage(s)["support"] == 1.0
    assert fs.is_nested(s)
    assert fs.ks_check(s, stats.gamma(2, scale=3), "origin").pvalue > 0.01


def test_epistemic_dist_by_name():
    s = fs.epistemic("weibull_min", 100, dist_params={"c": 2}, spread=0.2, seed=0)
    assert s.n == 100 and np.allclose(s.left_spread, 0.2)


# --- 2. matched --------------------------------------------------------------
@pytest.mark.parametrize("char", ["centroid", "expected_value", "core_midpoint",
                                  "support_midpoint"])
def test_matched_characteristic_is_exact(char):
    s = fs.matched(stats.lognorm(0.5), 2000, characteristic=char,
                   left_spread=stats.expon(scale=1), right_spread=stats.gamma(2),
                   core_width=stats.expon(scale=0.3), shape=stats.uniform(0.3, 3), seed=2)
    assert np.allclose(s.characteristic(char), s.target)
    assert fs.ks_check(s, stats.lognorm(0.5), char).pvalue > 0.01


def test_matched_rejects_non_equivariant():
    with pytest.raises(ValueError):
        fs.matched(stats.norm(), 10, characteristic=lambda a: a.area, seed=0)


# --- 3. fuzzy parameter -------------------------------------------------------
def test_fuzzy_parameter_exponential_closed_form():
    # Exp with fuzzy scale (1, 2, 4): Q(u; s) = -s log(1-u), increasing in s
    s = fs.fuzzy_parameter(stats.expon, 500, {"scale": (1, 2, 4)}, alphas=11, seed=3)
    e = -np.log1p(-s.u)
    a = s.alphas
    assert np.allclose(s.lower, e[:, None] * (1 + a)[None, :])
    assert np.allclose(s.upper, e[:, None] * (4 - 2 * a)[None, :])
    assert np.allclose(s.origin, 2 * e)
    assert fs.coverage(s)["core"] == 1.0
    assert fs.ks_check(s, stats.expon(scale=2), "origin").pvalue > 0.01


def test_fuzzy_parameter_grid_agrees_with_vertices_when_monotone():
    p = {"c": (1.5, 2, 3), "scale": (0.8, 1, 1.1, 1.3)}
    v = fs.fuzzy_parameter("weibull_min", 300, p, search="vertices", seed=4)
    g = fs.fuzzy_parameter("weibull_min", 300, p, search="grid", grid=7, seed=4)
    assert np.allclose(v.lower, g.lower) and np.allclose(v.upper, g.upper)
    assert v.origin is None  # trapezoidal scale has no one-point core
    assert fs.is_nested(v)


class _NonMonotone:
    """Toy family with Q(u; a) = u + (a - 1)**2: not monotone in a around a = 1."""

    @staticmethod
    def ppf(q, a):
        return q + (a - 1.0) ** 2


def test_fuzzy_parameter_non_monotone_needs_grid():
    p = {"a": (0.0, 0.5, 2.0)}
    v = fs.fuzzy_parameter(_NonMonotone, 50, p, alphas=3, search="vertices", seed=5)
    g = fs.fuzzy_parameter(_NonMonotone, 50, p, alphas=3, search="grid", grid=21, seed=5)
    # true alpha=0 cut is [u, u + 1]; corners alone miss the interior minimum at a = 1
    assert np.allclose(g.lower[:, 0], g.u) and np.allclose(g.upper[:, 0], g.u + 1)
    assert np.all(v.lower[:, 0] > g.lower[:, 0] + 0.05)
    assert np.allclose(g.origin, g.u + 0.25)


# --- 4. piecewise -------------------------------------------------------------
def test_piecewise_origin_and_matched():
    s = fs.piecewise(stats.beta(2, 5), 2000, knots=5, seed=6)
    assert fs.coverage(s)["core"] == 1.0 and fs.is_nested(s)
    m = fs.piecewise(stats.beta(2, 5), 2000, knots=5, characteristic="centroid",
                     core_width=0.05, seed=6)
    assert np.allclose(m.centroid, m.target)
    assert fs.ks_check(m, stats.beta(2, 5), "centroid").pvalue > 0.01


def test_reproducible_seed():
    a = fs.matched(stats.norm(), 50, seed=9)
    b = fs.matched(stats.norm(), 50, seed=9)
    assert np.array_equal(a.core_lower, b.core_lower)
