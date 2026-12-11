"""Tests for the methods of A. Parchami and co-authors (0.7.0).

Numerical targets marked "paper" are values printed in the cited articles.
"""
import numpy as np
import pytest
from scipy import integrate, stats

import fuzzysample as fs
from fuzzysample import testing as T


# --- extension principle ---------------------------------------------------------------------

def test_extend_monotone_matches_arithmetic():
    A, B = fs.triangular(1, 2, 3), fs.triangular(-1, 0, 1)
    C = fs.extend(lambda a, b: a + b, A, B, monotone=(1, 1))
    D = A + B
    al = np.linspace(0, 1, 11)
    assert np.allclose(C.alpha_cut(al), D.alpha_cut(al))


def test_extend_non_monotone_square():
    A = fs.triangular(1, 2, 3)
    D = fs.extend(lambda a: (a - 2) ** 2, A)
    lo, up = D.alpha_cut([0.0, 0.5, 1.0])
    assert np.allclose(lo, 0.0, atol=1e-9)
    assert np.allclose(up, [[1.0, 0.25, 0.0]], atol=1e-6)


def test_extend_two_variable_nonmonotone():
    A, B = fs.triangular(1, 2, 3), fs.triangular(-1, 0, 1)
    C = fs.extend(lambda a, b: a * a + b, A, B)
    lo, up = C.alpha_cut([0.0, 1.0])
    assert np.allclose(lo, [[0.0, 4.0]], atol=1e-6)
    assert np.allclose(up, [[10.0, 4.0]], atol=1e-6)


def test_extend_vectorised_and_nested():
    S = fs.LRSample([1, 2, 3], [1, 2, 3], 0.5, 0.5)
    R = fs.extend(np.sin, S, polish=False)
    assert R.n == 3 and fs.is_nested(R)


# --- fuzzy p-value ---------------------------------------------------------------------------

def test_crisp_fuzzy_p_value_equals_classical():
    res = T.normal_mean_test(1327, 1300, 120, 36, "greater")
    p = stats.norm.sf(27 / 20)
    assert np.allclose(res.core, (p, p)) and np.allclose(res.support, (p, p))
    assert res.decision == "H0"


def test_fuzzy_p_value_lamp_example():
    # FPV package example: t = T(1315, 1327, 1342), H0b = T(1275, 1300, 1325)
    t, h0 = fs.triangular(1315, 1327, 1342), fs.triangular(1275, 1300, 1325)
    res = T.normal_mean_test(t, h0, 120, 36, "greater", sig=fs.triangular(0, 0.05, 0.1))
    lo, up = res.support
    assert lo == pytest.approx(stats.norm.sf((1342 - 1275) / 20), rel=1e-9)
    assert up == pytest.approx(stats.norm.sf((1315 - 1325) / 20), rel=1e-9)
    assert res.core[0] == pytest.approx(stats.norm.sf(27 / 20))
    assert res.degree_h0 + res.degree_h1 == pytest.approx(1.0)


def test_compare_fuzzy_symmetry():
    d_ps, d_sp, deg = T.compare_fuzzy(fs.triangular(0.2, 0.3, 0.4), 0.05)
    assert d_sp == 0 and deg == 1.0
    d_ps, d_sp, deg = T.compare_fuzzy(fs.triangular(0.001, 0.01, 0.02), 0.05)
    assert d_ps == 0 and deg == 0.0


def test_poisson_test_crisp():
    res = T.poisson_test(18, 1.0, n=12, alternative="greater")
    assert res.core[0] == pytest.approx(stats.poisson.sf(17, 12), rel=1e-6)


# --- weighted p-values: examples of [ParchamiTaheri2016] -----------------------------------------

@pytest.mark.parametrize("args, p01, p10, dec, cf", [
    ((2.25, T.smaller(0, 3), T.bigger(0, 3), 1, 1, (-5, 8), "greater"), 0.156, 0.572, "H1", 0.786),
    ((1.75, T.triangular_hypothesis(3, 4, 5), T.triangular_hypothesis(0, 1, 2), 1, 1, (-5, 10),
      "less"), 0.019, 0.244, "H1", 0.927),
    ((1327, T.triangular_hypothesis(1200, 1300, 1400), T.triangular_hypothesis(1400, 1500, 1600),
      120, 36, (1100, 1700), "greater"), 0.285, 2.95e-7, "H0", 0.999),
    ((1.80, T.smaller(0.2, 3), T.bigger(0.2, 3), 0.479, 25, (-1, 4), "greater"), 0.185, 0.328,
     "H1", 0.639),
])
def test_weighted_paper_examples(args, p01, p10, dec, cf):
    xbar, h0, h1, sd, n, bounds, alt = args
    r = T.weighted_normal_mean_test(xbar, h0, h1, sd, n, bounds, alternative=alt)
    assert r.p01 == pytest.approx(p01, abs=2e-3)
    assert r.p10 == pytest.approx(p10, rel=2e-2, abs=2e-3)
    assert r.decision == dec
    assert r.confidence == pytest.approx(cf, abs=4e-3)


# --- capability --------------------------------------------------------------------------------

def test_capability_crisp_classical():
    r = fs.capability_indices(10.5, 0.5, 7, 13, target=10)
    core = {k: float(v.core[0][0]) for k, v in r.items()}
    assert core["cp"] == pytest.approx(2.0)
    assert core["cpk"] == pytest.approx(5 / 3)
    assert core["cpm"] == pytest.approx(6 / (6 * np.sqrt(0.25 + 0.25)))


def test_capability_fuzzy_limits_cp_cuts():
    lsl, usl = fs.triangular(6.5, 7, 7.5), fs.triangular(12.5, 13, 13.5)
    cp = fs.capability_indices(10, 0.5, lsl, usl, indices=("cp",))["cp"]
    lo, up = cp.alpha_cut([0.0, 1.0])
    assert np.allclose(lo, [[5 / 3, 2.0]]) and np.allclose(up, [[7 / 3, 2.0]])


def test_fuzzy_estimate_cp_support_is_ci():
    rng = np.random.default_rng(1)
    x = rng.normal(10, 0.5, 40)
    e = fs.fuzzy_estimate(x, "cp", 7, 13, alpha0=0.05)
    c = 6 / (6 * x.std(ddof=1))
    lo, up = e.support
    assert lo[0] == pytest.approx(c * np.sqrt(stats.chi2.ppf(0.025, 39) / 39))
    assert up[0] == pytest.approx(c * np.sqrt(stats.chi2.ppf(0.975, 39) / 39))
    assert e.core[0][0] == pytest.approx(c * np.sqrt(stats.chi2.ppf(0.5, 39) / 39))


@pytest.mark.parametrize("index", ["cpk", "cpm", "mean", "variance"])
def test_fuzzy_estimate_nested(index):
    x = np.random.default_rng(2).normal(10, 0.5, 30)
    assert fs.is_nested(fs.fuzzy_estimate(x, index, 7, 13))


def test_capability_test_crisp_and_fuzzy():
    x = np.random.default_rng(1).normal(10, 0.5, 50)
    crisp = fs.capability_test(x, 7, 13, 1.33)
    s = x.std(ddof=1)
    p = stats.chi2.cdf(49 * 1.33 ** 2 / (6 / (6 * s)) ** 2, 49)
    assert crisp.core[0] == pytest.approx(p)
    fuzzy = fs.capability_test(x, 7, 13, fs.triangular(1.6, 1.75, 1.9))
    assert fuzzy.support[0] < fuzzy.core[0] < fuzzy.support[1]


# --- ANOVA -----------------------------------------------------------------------------------

def test_fuzzy_anova_reduces_to_classical():
    rng = np.random.default_rng(0)
    g = [rng.normal(m, 1, 6) for m in (0, 0.5, 2)]
    r = fs.fuzzy_anova(g)
    ref = stats.f_oneway(*g)
    assert r.f == pytest.approx(ref.statistic) and r.p_value == pytest.approx(ref.pvalue)


@pytest.mark.parametrize("shape, m", [("triangular", 1.0), ("triangular", 2.0), ("normal", 1.0)])
def test_fuzzy_anova_distance_formula(shape, m):
    rng = np.random.default_rng(4)
    g = [rng.normal(mu, 1, 5) for mu in (0, 1)]
    s = [np.abs(x) / 5 + 0.1 for x in g]
    r = fs.fuzzy_anova(g, s, shape=shape, m=m)
    a = np.linspace(1e-9, 1, 40001)
    w = (m + 1) / 2 * a ** m
    k = (1 - a) if shape == "triangular" else np.sqrt(-np.log(a))
    c, sc = np.concatenate(g), np.concatenate(s)
    lo, up = c[:, None] - sc[:, None] * k, c[:, None] + sc[:, None] * k
    glo, gup = c.mean() - sc.mean() * k, c.mean() + sc.mean() * k
    sst = integrate.trapezoid(w * ((lo - glo) ** 2 + (up - gup) ** 2), a, axis=1).sum()
    assert r.sst == pytest.approx(sst, rel=2e-3)
    assert r.sst == pytest.approx(r.sstr + r.sse)


def test_fuzzy_anova_lrsample_and_cuts():
    rng = np.random.default_rng(5)
    g = [rng.normal(mu, 1, 8) for mu in (0, 0, 3)]
    G = [fs.LRSample(x, x, 0.2, 0.2) for x in g]
    assert fs.fuzzy_anova(G).decision() == "H1"
    res = fs.fuzzy_anova_cuts(G)
    assert res.decision == "H1" and res.core[0] == pytest.approx(stats.f_oneway(*g).pvalue)


# --- fuzzy quality control charts ------------------------------------------------------------

def test_quality_degree():
    d = fs.quality_degree([0.5, 1.25, 1.5, 1.75, 2.5], 1, 1.5, 2)
    assert np.allclose(d, [0, 0.5, 1, 0.5, 0])


def test_beta_limits_paper_table():
    # Table 4 of [Ghaderi2025]: limits from the fitted beta parameters of Table 3
    pr = [0.00135, 0.5, 0.99865]
    assert np.allclose(stats.beta.ppf(pr, 26.8868, 7.3408), [0.5440, 0.7911, 0.9430], atol=1e-4)
    assert np.allclose(stats.beta.ppf(pr, 4.3061, 7.7661), [0.0581, 0.3485, 0.7642], atol=1e-4)


def test_fit_beta_recovers_parameters():
    v = stats.beta(6, 2).rvs(4000, random_state=1)
    assert np.allclose(fs.fit_beta(v, "mle"), (6, 2), rtol=0.08)
    assert np.allclose(fs.fit_beta(v, "mom"), (6, 2), rtol=0.1)


@pytest.mark.parametrize("method", ["beta-mle", "beta-mom", "empirical", "kde"])
def test_quality_charts(method):
    rng = np.random.default_rng(3)
    x = rng.normal(1.5, 0.12, (30, 5))
    c = fs.quality_charts(x, 1, 1.5, 2, method=method)
    assert c.xbar.lcl < c.xbar.cl < c.xbar.ucl and c.r.lcl < c.r.cl < c.r.ucl
    assert c.means.shape == (30,) and set(c.signals()) == {"xbar", "r"}


# --- density ---------------------------------------------------------------------------------

def test_fuzzy_kde_integrates_and_is_consistent():
    S = fs.LRSample([2, 3, 4, 3.5], [2, 3, 4, 3.5], [1, 0.5, 1, 2], [1, 1.5, 0.5, 1])
    k = fs.FuzzyKDE(S)
    xs = np.linspace(-2, 9, 4001)
    assert integrate.trapezoid(k.pdf(xs), xs) == pytest.approx(1, abs=1e-3)
    assert np.allclose(k.cdf([-5, 20]), [0, 1])
    assert integrate.trapezoid(xs * k.pdf(xs), xs) == pytest.approx(k.mean(), abs=1e-2)
    q = k.ppf([0.3])
    assert k.cdf(q)[0] == pytest.approx(0.3, abs=1e-8)


def test_fuzzy_kde_single_triangle_is_triangular_density():
    k = fs.FuzzyKDE(fs.triangular(0, 1, 3))
    assert k.pdf(np.array([1.0]))[0] == pytest.approx(2 / 3, abs=1e-2)
    assert k.cdf(np.array([1.0]))[0] == pytest.approx(1 / 3, abs=1e-3)


def test_fuzzy_kde_crisp_with_bandwidth_is_classical():
    k = fs.FuzzyKDE(fs.LRSample([1.0, 2.0], [1.0, 2.0], 0, 0), bandwidth=0.5)
    x = np.array([0.3, 1.5, 2.2])
    ref = 0.5 * (stats.norm.pdf(x, 1, 0.5) + stats.norm.pdf(x, 2, 0.5))
    assert np.allclose(k.pdf(x), ref)


@pytest.mark.parametrize("family", ["auto", "fgm", "amh", "gaussian"])
def test_copula_density(family):
    rng = np.random.default_rng(0)
    z = rng.multivariate_normal([0, 0], [[1, 0.6], [0.6, 1]], 60)
    X = fs.LRSample(z[:, 0], z[:, 0], 0.3, 0.3)
    Y = fs.LRSample(z[:, 1], z[:, 1], 0.2, 0.4)
    c = fs.FuzzyCopulaDensity(X, Y, family=family, levels=41)
    g = np.linspace(-5, 5, 81)
    G1, G2 = np.meshgrid(g, g)
    mass = integrate.trapezoid(integrate.trapezoid(c.pdf(G1, G2), g, axis=1), g)
    assert mass == pytest.approx(1, abs=0.02)
    assert c.cdf(10, 10) == pytest.approx(1, abs=1e-6)
    assert 0.4 < c.theta < 0.8


# --- likelihood ------------------------------------------------------------------------------

def test_fuzzy_event_probability_triangle():
    p = fs.fuzzy_event_probability(stats.norm(0, 1), fs.triangular(-1, 0, 1))[0]
    exact = 2 * ((stats.norm.cdf(1) - 0.5) - (stats.norm.pdf(0) - stats.norm.pdf(1)))
    assert p == pytest.approx(exact, abs=1e-4)


def test_em_matches_direct_mle_and_increases():
    S = fs.epistemic(stats.norm(5, 2), 150, spread=1.0, seed=3)
    r = fs.fuzzy_em_normal(S)
    assert r.converged and np.all(np.diff(r.loglik) > -1e-9)
    p, ll = fs.fuzzy_mle(stats.norm, S)
    assert np.allclose(p, [r.mean, r.sd], rtol=1e-5)
    assert ll == pytest.approx(r.loglik[-1], abs=1e-6)


def test_fuzzy_mle_crisp_is_classical():
    x = stats.norm(1, 2).rvs(100, random_state=4)
    S = fs.LRSample(x, x, 0, 0)
    p, _ = fs.fuzzy_mle(stats.norm, S)
    assert np.allclose(p, stats.norm.fit(x), rtol=1e-4)
