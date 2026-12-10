"""Draw a few fuzzy numbers with each of the four generators and save demo.png."""
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import stats

import fuzzysample as fs

F = stats.weibull_min(c=2, scale=3)
samples = {
    "1. epistemic (origin ~ F)": fs.epistemic(
        F, 8, spread=stats.expon(scale=0.6), core_width=stats.uniform(0, 0.3), seed=1),
    "2. matched (centroid ~ F)": fs.matched(
        F, 8, characteristic="centroid", left_spread=stats.expon(scale=0.4),
        right_spread=stats.expon(scale=1.0), shape=stats.uniform(0.5, 2), seed=2),
    "3. fuzzy parameter  Q(U; c~, scale~)": fs.fuzzy_parameter(
        stats.weibull_min, 8, {"c": (1.6, 2, 2.5), "scale": (2.7, 3, 3.4)}, seed=3),
    "4. piecewise-linear (origin ~ F)": fs.piecewise(F, 8, knots=4, seed=4),
}

fig, axes = plt.subplots(2, 2, figsize=(10, 7), sharex=True, sharey=True)
for ax, (title, s) in zip(axes.flat, samples.items()):
    s.plot(ax=ax, lw=1.4)
    if s.origin is not None:
        ax.plot(s.origin, [0] * s.n, "k|", ms=12, label="origin")
        ax.legend(loc="upper right", frameon=False)
    ax.set_title(title, fontsize=10)
    print(f"{title:40s} {s!r}  nested={fs.is_nested(s)}")
fig.tight_layout()
fig.savefig("demo.png", dpi=130)

big = fs.matched(F, 20000, characteristic="centroid", seed=0)
print("KS p-value, centroid vs F:", round(fs.ks_check(big, F, "centroid").pvalue, 3))
