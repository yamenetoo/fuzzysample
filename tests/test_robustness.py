"""Input validation and edge cases (added in 0.4.2)."""
import numpy as np
import pytest
from scipy import stats

import fuzzysample as fz


def test_variance_needs_two_numbers():
    s = fz.epistemic(stats.norm(), 1, spread=0.5, seed=1)
    with pytest.raises(ValueError, match="variance needs"):
        fz.variance(s)


def test_negative_n_rejected():
    with pytest.raises(ValueError, match="non-negative integer"):
        fz.epistemic(stats.norm(), -3, spread=0.5)


def test_nan_spread_rejected():
    with pytest.raises(ValueError, match="NaN or infinite"):
        fz.epistemic(stats.norm(), 5, spread=np.nan)


def test_from_crisp_rejects_nan():
    with pytest.raises(ValueError, match="finite"):
        fz.from_crisp([1.0, np.nan, 2.0], spread=0.3)


def test_apply_outside_domain():
    s = fz.triangular([-1.0], [1.0], [2.0])
    with pytest.raises(ValueError, match="not finite"):
        fz.apply(s, np.log, increasing=True)


def test_triangular_order_message():
    with pytest.raises(ValueError, match="a <= b <= c"):
        fz.triangular(3, 2, 1)
    with pytest.raises(ValueError, match="a <= b <= c <= d"):
        fz.trapezoidal(1, 3, 2, 4)


def test_save_load_ivfn(tmp_path):
    s = fz.interval_valued(stats.gamma(3), 20, spread=0.5, seed=2)
    f = tmp_path / "iv.npz"
    fz.save(s, f)
    t = fz.load(f)
    assert isinstance(t, fz.IVFNSample)
    assert np.allclose(t.centroid, s.centroid)
    assert np.allclose(t.height, s.height)


def test_distance_length_mismatch():
    a = fz.epistemic(stats.norm(), 5, spread=0.5, seed=1)
    b = fz.epistemic(stats.norm(), 7, spread=0.5, seed=2)
    with pytest.raises(ValueError, match="lengths 5 and 7"):
        fz.bertoluzza(a, b)
    with pytest.raises(ValueError, match="lengths 5 and 7"):
        fz.hesamian(a, b)
    # broadcasting against a single number still works
    assert fz.bertoluzza(a, b[0]).shape == (5,)
