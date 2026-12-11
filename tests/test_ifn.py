"""Intuitionistic fuzzy numbers (added in 0.6.0)."""
import numpy as np
import pytest
from scipy import stats

import fuzzysample as fz

A = fz.tifn((1, 2, 3), (0, 2, 4), w=0.8, u=0.1)
B = fz.tifn((2, 3, 4), (1, 3, 6))


def test_grades_and_cuts():
    x = np.array([1.5, 2.0, 3.5])
    mu, nu = A.membership(x), A.nonmembership(x)
    assert np.allclose(mu, [0.4, 0.8, 0.0])
    assert np.allclose(nu, [1 - 0.9 * 0.75, 0.1, 1 - 0.9 * 0.25])
    assert np.all(mu + nu <= 1 + 1e-12)
    assert np.allclose(A.hesitation(x), 1 - mu - nu)
    assert np.allclose(np.r_[A.alpha_cut(0.4)], [1.5, 2.5])
    assert np.allclose(np.r_[A.beta_cut(0.55)], [1.0, 3.0])
    assert np.isnan(A.alpha_cut(0.9)[0][0]) and np.isnan(A.beta_cut(0.05)[0][0])


def test_li_closed_forms():
    # Li (2010): V_mu = w(a1+4a2+a3)/6, V_nu = (1-u)(a1'+4a2+a3')/6, A_mu = w(a3-a1)/6, ...
    assert np.allclose(A.value_mu, 0.8 * 12 / 6)
    assert np.allclose(A.value_nu, 0.9 * 12 / 6)
    assert np.allclose(A.ambiguity_mu, 0.8 * 2 / 6, atol=1e-5)
    assert np.allclose(A.ambiguity_nu, 0.9 * 4 / 6, atol=1e-5)
    lam = 0.3
    V = lam * A.value_mu + (1 - lam) * A.value_nu
    Am = lam * A.ambiguity_mu + (1 - lam) * A.ambiguity_nu
    assert np.allclose(A.ratio_index(lam), V / (1 + Am))


def test_validation():
    with pytest.raises(ValueError, match="inside"):
        fz.tifn((0, 2, 4), (1, 2, 3))
    with pytest.raises(ValueError, match="w \\+ u"):
        fz.tifn((1, 2, 3), (0, 2, 4), w=0.8, u=0.3)
    with pytest.raises(ValueError):
        fz.tifn((1, 2, 3), (0, 2, 4), w=0.0)


def test_arithmetic():
    C = A + B
    assert C.w == 0.8 and C.u == 0.1
    assert np.allclose(np.r_[C.mu.support], [3, 7]) and np.allclose(np.r_[C.outer.support], [1, 10])
    assert np.allclose((2 * A).value_mu, 2 * A.value_mu)
    assert np.allclose((A - A).centroid, 0, atol=1e-9)
    assert (A + 1.0).is_valid() and (A * B).is_valid()
    assert np.allclose((A + B.mu).value_mu, (A + fz.IFNSample(B.mu)).value_mu)


def test_distance_is_metric_and_reduces():
    S = fz.intuitionistic(stats.norm(), 30, spread=0.5, seed=3)
    T = fz.intuitionistic(stats.norm(), 30, spread=0.5, seed=4)
    d = fz.ifn_distance(S, T)
    assert np.all(d >= 0) and np.allclose(fz.ifn_distance(S, S), 0, atol=1e-12)
    assert np.allclose(d, fz.ifn_distance(T, S))
    # ordinary fuzzy numbers: equals the underlying metric
    assert np.allclose(fz.ifn_distance(fz.IFNSample(S.mu), fz.IFNSample(T.mu)),
                       fz.bertoluzza(S.mu, T.mu))
    assert np.allclose(fz.ifn_distance(A, fz.tifn((1, 2, 3), (0, 2, 4), w=0.6, u=0.1)), 0.2)


def test_generator_keeps_property():
    F = stats.gamma(3)
    S = fz.intuitionistic(F, 2000, method="matched", spread=0.5, w=0.9, u=0.05, seed=1)
    assert S.is_valid() and S.w == 0.9 and S.u == 0.05
    assert fz.ks_check(S.mu, F).pvalue > 0.01
    E = fz.intuitionistic(F, 500, method="epistemic", spread=0.5, seed=2)
    assert E.mu.origin is not None and E.is_valid()


def test_ivfn_roundtrip_ranking_statistics(tmp_path):
    iv = fz.tifn((1, 2, 3), (0, 2, 4), w=0.8).to_ivfn()
    assert isinstance(iv, fz.IVFNSample) and iv.height == 0.8
    back = fz.ifn_from_ivfn(iv)
    assert np.allclose(back.value_mu, 0.8 * 2) and back.u == 0
    with pytest.raises(ValueError, match="u = 0"):
        A.to_ivfn()
    S = fz.concat([A.mu, B.mu])
    ranks = fz.ifn_rank(fz.IFNSample(S, fz.concat([A.outer, B.outer]), 0.8, 0.1))
    assert list(ranks) == [1, 2]
    T = fz.intuitionistic(stats.norm(), 50, spread=0.3, seed=5)
    assert fz.ifn_mean(T).n == 1 and fz.ifn_variance(T) > 0
    f = tmp_path / "ifn.npz"
    fz.save(A, f)
    L = fz.load(f)
    assert isinstance(L, fz.IFNSample) and L.w == 0.8 and L.u == 0.1
    assert np.allclose(L.value_nu, A.value_nu)
