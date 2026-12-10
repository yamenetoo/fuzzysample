"""Interval-valued fuzzy numbers: simulation, arithmetic and distances."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import stats

import fuzzysample as fs

F = stats.gamma(3, scale=2)
s = fs.interval_valued(F, 200, spread=stats.expon(scale=0.6),
                       shrink=stats.uniform(0.3, 0.5), height=0.8, seed=1)
x = fs.ivfn((1, 3, 6), (2, 3, 4), height=0.7)

fig, axes = plt.subplots(1, 2, figsize=(10, 3.6))
s.plot(range(5), ax=axes[0])
axes[0].set_title("Simulated IVFNs (upper: solid, lower: dashed)")
(s[:3] + x).plot(ax=axes[1])
axes[1].set_title("Sum with (1, 3, 6) / 0.7(2, 3, 4)")
fig.tight_layout()
fig.savefig("examples/ivfn_demo.png", dpi=130)

print(s.describe())
print("distance:", fs.ivfn_distance(s[:3], x))
print("mean:", fs.ivfn_mean(s).centroid, "variance:", fs.ivfn_variance(s))
