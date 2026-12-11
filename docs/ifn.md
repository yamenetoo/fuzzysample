# Intuitionistic fuzzy numbers

An intuitionistic fuzzy number (IFN) A carries two grades at every point: a membership degree μ_A(x) and a non-membership degree ν_A(x), with μ_A(x) + ν_A(x) ≤ 1 [[Atanassov1986](references.md#atanassov1986)]. The remainder π_A(x) = 1 − μ_A(x) − ν_A(x) is the **hesitation degree**: how undecided the evidence is about x.

![A triangular IFN and a random IFN sample](https://raw.githubusercontent.com/yamenetoo/fuzzysample/main/examples/ifn_demo.png)

The solid line is μ_A, the dashed line is 1 − ν_A, and the shaded band between them is the hesitation.

## Representation

`IFNSample(mu, outer, w, u)` stores *n* IFNs through two normal fuzzy samples and two heights:

| Part | Meaning |
|---|---|
| `mu` (μ₀) | normalised membership functions; μ_A = w · μ₀ |
| `outer` (μ₁) | normal fuzzy numbers with ν_A = 1 − (1 − u) · μ₁; each cut of μ₀ must lie inside the cut of μ₁ |
| `w` | largest membership degree, 0 < w ≤ 1 |
| `u` | smallest non-membership degree, 0 ≤ u < 1, with w + u ≤ 1 |

The triangular IFN ⟨(a₁, a₂, a₃); (a₁′, a₂, a₃′)⟩ with a₁′ ≤ a₁ ≤ a₂ ≤ a₃ ≤ a₃′ [[Li2010](references.md#li2010)] is built with `tifn`:

```python
import fuzzysample as fz

A = fz.tifn((1, 2, 3), (0, 2, 4), w=0.8, u=0.1)
A.membership([1.5, 2.0])      # [0.4, 0.8]
A.nonmembership([1.5, 2.0])   # [0.325, 0.1]
A.hesitation([1.5, 2.0])      # [0.275, 0.1]
A.alpha_cut(0.4)              # {x : mu >= 0.4}  -> [1.5, 2.5]
A.beta_cut(0.55)              # {x : nu <= 0.55} -> [1.0, 3.0]
```

## Random IFNs

`intuitionistic(dist, n, method, hesitation, w, u, seed, **kwargs)` draws the membership functions with any generator of the package (`"matched"`, `"epistemic"`, `"piecewise"` or a callable), so the generator's guarantee holds for μ₀. The non-membership side widens each spread by a factor 1 + h, where h is drawn from `hesitation` (default Uniform(0.2, 1.0)).

```python
from scipy import stats

S = fz.intuitionistic(stats.gamma(3), 1000, method="matched", spread=0.5,
                      w=0.9, u=0.05, seed=1)
fz.ks_check(S.mu, stats.gamma(3)).pvalue    # 0.874: centroids of mu ~ Gamma(3)
```

`ifn_from_fuzzy(sample, hesitation, w, u)` builds IFNs around an existing fuzzy sample.

## Arithmetic

`+ − × ÷` and `apply` act on μ₀ and μ₁ separately by the extension principle. The result keeps the smaller w and the larger u [[Li2010](references.md#li2010)]. Crisp numbers and ordinary fuzzy samples can be mixed in.

```python
B = fz.tifn((2, 3, 4), (1, 3, 6))
C = A + B      # IFNSample(n=1, w=0.8, u=0.1); mu support [3, 7], 1 - nu support [1, 10]
```

## Value, ambiguity and ranking

Following [[Li2010](references.md#li2010)], computed from α-cuts so that any LR or piecewise-linear shape is allowed:

| Index | Definition | Triangular case |
|---|---|---|
| `value_mu` | w ∫₀¹ α (L₀ + U₀) dα | w (a₁ + 4a₂ + a₃) / 6 |
| `value_nu` | (1 − u) ∫₀¹ α (L₁ + U₁) dα | (1 − u)(a₁′ + 4a₂ + a₃′) / 6 |
| `ambiguity_mu` | w ∫₀¹ α (U₀ − L₀) dα | w (a₃ − a₁) / 6 |
| `ambiguity_nu` | (1 − u) ∫₀¹ α (U₁ − L₁) dα | (1 − u)(a₃′ − a₁′) / 6 |
| `ratio_index(λ)` | V(λ) / (1 + A(λ)), with V(λ) = λV_μ + (1 − λ)V_ν and A(λ) defined the same way | |

```python
A.value_mu, A.value_nu          # 1.6, 1.8
A.ratio_index(0.5)              # 1.186
fz.ifn_rank(S[:5])              # ranks by the ratio index
```

## Distances and statistics

`ifn_distance(A, B, metric="bertoluzza", p=2)` combines a fuzzy-number metric on both components with the differences of the heights [[SzmidtKacprzyk2000](references.md#szmidtkacprzyk2000)], [[Grzegorzewski2004](references.md#grzegorzewski2004)]:

d(A, B) = ( [d(μ₀ᴬ, μ₀ᴮ)ᵖ + d(μ₁ᴬ, μ₁ᴮ)ᵖ] / 2 )^{1/p} + |w_A − w_B| + |u_A − u_B|.

It is a metric, and it reduces to the chosen fuzzy-number metric when both arguments are ordinary fuzzy numbers. `ifn_mean` gives the component-wise mean, and `ifn_variance` the Fréchet variance in this distance.

## Relation to interval-valued fuzzy numbers

The interval [μ_A(x), 1 − ν_A(x)] makes every IFN an interval-valued fuzzy number [[DeschrijverKerre2003](references.md#deschrijverkerre2003)]. `A.to_ivfn()` (for u = 0) and `ifn_from_ivfn(iv)` convert between the two, so all the [IVFN tools](ivfn.md) can be used on intuitionistic data. `save` and `load` support `IFNSample`.

---

[Documentation home](index.md) · [Interval-valued fuzzy numbers](ivfn.md) · [Ranking](ranking.md) · [API reference](api.md) · [References](references.md)
