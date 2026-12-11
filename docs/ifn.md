# Intuitionistic fuzzy numbers

An intuitionistic fuzzy number (IFN) $A$ carries two grades at every point: a membership degree $\mu_A(x)$ and a non-membership degree $\nu_A(x)$, with $\mu_A(x) + \nu_A(x) \le 1$ [[Atanassov1986](references.md#atanassov1986)]. The remainder

$$
\pi_A(x) = 1 - \mu_A(x) - \nu_A(x)
$$

is the **hesitation degree**: how undecided the evidence is about $x$.

![A triangular IFN and a random IFN sample](https://raw.githubusercontent.com/yamenetoo/fuzzysample/main/examples/ifn_demo.png)

The solid line is $\mu_A$, the dashed line is $1 - \nu_A$, and the shaded band between them is the hesitation.

## Representation

`IFNSample(mu, outer, w, u)` stores $n$ IFNs through two normal fuzzy samples and two heights:

| Part | Meaning |
|---|---|
| `mu` ($\mu_0$) | normalised membership functions; $\mu_A = w\,\mu_0$ |
| `outer` ($\mu_1$) | normal fuzzy numbers with $\nu_A = 1 - (1 - u)\,\mu_1$; each cut of $\mu_0$ must lie inside the cut of $\mu_1$ |
| `w` | largest membership degree, $0 < w \le 1$ |
| `u` | smallest non-membership degree, $0 \le u < 1$, with $w + u \le 1$ |

The triangular IFN $\langle (a_1, a_2, a_3);\ (a_1', a_2, a_3') \rangle$ with $a_1' \le a_1 \le a_2 \le a_3 \le a_3'$ [[Li2010](references.md#li2010)] is built with `tifn`:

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

`intuitionistic(dist, n, method, hesitation, w, u, seed, **kwargs)` draws the membership functions with any generator of the package (`"matched"`, `"epistemic"`, `"piecewise"` or a callable), so the generator's guarantee holds for $\mu_0$. The non-membership side widens each spread by a factor $1 + h$, where $h$ is drawn from `hesitation` (default $\mathcal U(0.2, 1.0)$).

```python
from scipy import stats

S = fz.intuitionistic(stats.gamma(3), 1000, method="matched", spread=0.5,
                      w=0.9, u=0.05, seed=1)
fz.ks_check(S.mu, stats.gamma(3)).pvalue    # 0.874: centroids of mu ~ Gamma(3)
```

`ifn_from_fuzzy(sample, hesitation, w, u)` builds IFNs around an existing fuzzy sample.

## Arithmetic

`+ - * /` and `apply` act on $\mu_0$ and $\mu_1$ separately by the extension principle. The result keeps the smaller $w$ and the larger $u$ [[Li2010](references.md#li2010)]. Crisp numbers and ordinary fuzzy samples can be mixed in.

```python
B = fz.tifn((2, 3, 4), (1, 3, 6))
C = A + B      # IFNSample(n=1, w=0.8, u=0.1); mu support [3, 7], 1 - nu support [1, 10]
```

## Value, ambiguity and ranking

Following [[Li2010](references.md#li2010)], and computed from $\alpha$-cuts so that any LR or piecewise-linear shape is allowed ($[L_0, U_0]$ and $[L_1, U_1]$ are the cuts of $\mu_0$ and $\mu_1$):

| Index | Definition | Triangular case |
|---|---|---|
| `value_mu` | $w\int_0^1 \alpha\,(L_0 + U_0)\,d\alpha$ | $w\,(a_1 + 4a_2 + a_3)/6$ |
| `value_nu` | $(1-u)\int_0^1 \alpha\,(L_1 + U_1)\,d\alpha$ | $(1-u)(a_1' + 4a_2 + a_3')/6$ |
| `ambiguity_mu` | $w\int_0^1 \alpha\,(U_0 - L_0)\,d\alpha$ | $w\,(a_3 - a_1)/6$ |
| `ambiguity_nu` | $(1-u)\int_0^1 \alpha\,(U_1 - L_1)\,d\alpha$ | $(1-u)(a_3' - a_1')/6$ |

With $V(\lambda) = \lambda V_\mu + (1-\lambda) V_\nu$ and $A(\lambda) = \lambda A_\mu + (1-\lambda) A_\nu$, the ratio ranking index is

$$
R(\lambda) = \frac{V(\lambda)}{1 + A(\lambda)}, \qquad \lambda \in [0, 1].
$$

```python
A.value_mu, A.value_nu          # 1.6, 1.8
A.ratio_index(0.5)              # 1.186
fz.ifn_rank(S[:5])              # ranks by the ratio index
```

## Distances and statistics

`ifn_distance(A, B, metric="bertoluzza", p=2)` combines a fuzzy-number metric $d$ on both components with the differences of the heights [[SzmidtKacprzyk2000](references.md#szmidtkacprzyk2000)], [[Grzegorzewski2004](references.md#grzegorzewski2004)]:

$$
D(A, B) = \left( \frac{d(\mu_0^A, \mu_0^B)^p + d(\mu_1^A, \mu_1^B)^p}{2} \right)^{1/p} + \lvert w_A - w_B\rvert + \lvert u_A - u_B\rvert .
$$

It is a metric, and it reduces to $d$ when both arguments are ordinary fuzzy numbers. `ifn_mean` gives the component-wise mean, and `ifn_variance` the Fréchet variance in this distance.

## Relation to interval-valued fuzzy numbers

The interval $[\mu_A(x),\ 1 - \nu_A(x)]$ makes every IFN an interval-valued fuzzy number [[DeschrijverKerre2003](references.md#deschrijverkerre2003)]. `A.to_ivfn()` (for $u = 0$) and `ifn_from_ivfn(iv)` convert between the two, so all the [IVFN tools](ivfn.md) can be used on intuitionistic data. `save` and `load` support `IFNSample`. The proof that every generated sample is valid is in [Theory, section 8](theory.md#8-intuitionistic-fuzzy-numbers).
