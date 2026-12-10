"""Fuzzy data in, statistics out: arithmetic, distances, epistemic inference, theory."""
import numpy as np
from scipy import stats

import fuzzysample as fs

# imprecise measurements of a gamma quantity: 5 % relative imprecision
s = fs.epistemic(stats.gamma(3, scale=2), 500, spread=fs.proportional(0.05), seed=1)

print("fuzzy mean (core):", fs.mean(s).core)
print("Frechet variance:", round(fs.variance(s), 3))

est = fs.epistemic_estimate(s, np.median, B=300, seed=2)
print("median: %.3f (imprecision sd %.4f)" % (est["estimate"], est["sd"]))

fit = fs.fit_epistemic(s, stats.gamma, B=50, seed=3, floc=0)
print("gamma fit (a, loc, scale):", np.round(fit["params"], 3))

test = fs.epistemic_test(s, stats.gamma(3, scale=2), B=100, seed=4)
print("KS p-value: median %.3f, range %s" % (test["pvalue_median"],
                                             np.round(test["pvalue_range"], 3)))

# arithmetic and distances
t = fs.triangular(1, 2, 4)
print("(s + t) centroid of first 3:", np.round((s + t).centroid[:3], 3))
print("distance of first 3 to t:", np.round(fs.bertoluzza(s[:3], t), 3))

# exact theory for X~ = Q(U; a~, scale~), gamma family
P = {"a": (2.5, 3, 3.5), "scale": (1.8, 2, 2.3)}
x = np.array([2.0, 6.0, 12.0])
print("P(x in X~_0.5):", np.round(fs.theory.coverage_probability(x, 0.5, stats.gamma, P), 3))
print("E membership at x:", np.round(fs.theory.expected_membership(x, stats.gamma, P), 3))
