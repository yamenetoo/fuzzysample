# Ranking fuzzy numbers

Fuzzy numbers are not totally ordered, so ranking them needs a method. Most methods map each number to a real **ranking index**; one, the possibility degree, compares pairs.

```python
fz.ranking_index(sample, method="yager")      # index of every number
fz.rank(sample, method, descending=False)       # ranks 1..n (ties get the average rank)
fz.argsort(sample, method) / fz.sort(sample, method)
fz.compare(a, b, method)                        # +1, 0 or -1 element-wise
fz.possibility(a, b)                            # Pos(A >= B), element-wise
fz.preference_matrix(sample)                    # P[i, j] = Pos(A_i >= A_j)
```

## Methods

| `method` | Index | Reference |
|---|---|---|
| `"yager"` | $\int_0^1 \frac{A^L_\alpha + A^U_\alpha}{2}\,d\alpha$; equal to the signed distance from 0 and to the Dubois–Prade expected value | [[Yager1981](references.md#yager1981)], [[YaoWu2000](references.md#yaowu2000)] |
| `"signed_distance"` | alias of `"yager"` | [[YaoWu2000](references.md#yaowu2000)] |
| `"centroid"` | $x$-coordinate of the centroid, $\int x\,\mu_A(x)\,dx \big/ \int \mu_A(x)\,dx$ | |
| `"cheng"` | distance of the centroid $(x_0, y_0)$ from the origin, $\sqrt{x_0^2 + y_0^2}$ | [[Cheng1998](references.md#cheng1998)] |
| `"liou_wang"` | $\lambda\int_0^1 A^U_\alpha\,d\alpha + (1-\lambda)\int_0^1 A^L_\alpha\,d\alpha$, with index of optimism $\lambda$ = `lam` | [[LiouWang1992](references.md#liouwang1992)] |
| `"abbasbandy_asady"` | sign distance $\operatorname{sign}\!\big(\int (A^L_\alpha + A^U_\alpha)\big)\big(\int \lvert A^L_\alpha\rvert^p + \lvert A^U_\alpha\rvert^p\big)^{1/p}$, $p$ = `p` (default 2) | [[AbbasbandyAsady2006](references.md#abbasbandyasady2006)] |
| `"chen"` | maximizing and minimizing sets with exponent `k`; depends on the whole sample | [[Chen1985](references.md#chen1985)] |
| `"value"` | Delgado–Vila–Voxman value, $\int_0^1 2\alpha\,\frac{A^L_\alpha + A^U_\alpha}{2}\,d\alpha$ | [[DelgadoVilaVoxman1998](references.md#delgadovilavoxman1998)] |

A callable `f(sample) -> array` can be passed as `method` as well.

## Example

Three triangular numbers, $A_1 = (1, 2, 3)$, $A_2 = (2, 3, 5)$, $A_3 = (0, 4, 5)$: $A_2$ and $A_3$ have the same Yager index but different shapes, so the methods disagree on their order.

```python
A = fz.triangular([1, 2, 0], [2, 3, 4], [3, 5, 5])
for m in ["yager", "centroid", "cheng", "abbasbandy_asady", "chen", "value"]:
    print(m, fz.ranking_index(A, m).round(4), fz.rank(A, m))
```

```text
yager             [2.     3.25   3.25  ]  [1.  2.5 2.5]
centroid          [2.     3.3333 3.    ]  [1.  3.  2. ]
cheng             [2.0276 3.35   3.0185]  [1.  3.  2. ]
abbasbandy_asady  [2.9439 4.761  5.0662]  [1.  2.  3. ]
chen              [0.4168 0.607  0.639 ]  [1.  2.  3. ]
value             [2.     3.1667 3.5   ]  [1.  2.  3. ]
```

## Possibility degree

$$
\mathrm{Pos}(A \ge B) = \sup\{\alpha : A^U_\alpha \ge B^L_\alpha\}
$$

[[DuboisPrade1983](references.md#duboisprade1983)] is the height at which the right side of $A$ meets the left side of $B$. It is 1 when $A$ is not to the left of $B$, and the necessity of strict dominance is $1 - \mathrm{Pos}(B \ge A)$.

```python
fz.preference_matrix(A).round(3)
# [[1.    0.5   0.6  ]
#  [1.    1.    0.833]
#  [1.    1.    1.   ]]
```
