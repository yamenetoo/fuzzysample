"""Intuitionistic fuzzy numbers: a triangular IFN and a random sample from Gamma(3)."""
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from scipy import stats  # noqa: E402

import fuzzysample as fz  # noqa: E402

A = fz.tifn((1, 2, 3), (0, 2, 4), w=0.8, u=0.1)
S = fz.intuitionistic(stats.gamma(3), 6, method="matched", spread=0.6, w=0.9, u=0.05, seed=7)

fig, axes = plt.subplots(1, 2, figsize=(10, 3.6))
A.plot(ax=axes[0], color="#2a6f97")
axes[0].set_title("TIFN <(1,2,3); (0,2,4)>, w = 0.8, u = 0.1")
S.plot(ax=axes[1])
axes[1].set_title("6 random IFNs, centroids of mu ~ Gamma(3)")
for ax in axes:
    ax.set_ylim(0, 1.02)
fig.tight_layout()
fig.savefig("examples/ifn_demo.png", dpi=130)
