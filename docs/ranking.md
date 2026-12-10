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
| `"yager"` | ∫₀¹ (A^L_α + A^U_α)/2 dα; equal to the signed distance from 0 and to the Dubois–Prade expected value | [[Yager1981](references.md#yager1981)], [[YaoWu2000](references.md#yaowu2000)] |
| `"signed_distance"` | alias of `"yager"` | [[YaoWu2000](references.md#yaowu2000)] |
| `"centroid"` | x-coordinate of the centroid of the membership function | |
| `"cheng"` | distance of the centroid (x₀, y₀) from the origin, √(x₀² + y₀²) | [[Cheng1998](references.md#cheng1998)] |
| `"liou_wang"` | λ∫A^U + (1−λ)∫A^L, with index of optimism `lam` | [[LiouWang1992](references.md#liouwang1992)] |
| `"abbasbandy_asady"` | sign distance with exponent `p` (default 2) | [[AbbasbandyAsady2006](references.md#abbasbandyasady2006)] |
| `"chen"` | maximizing and minimizing sets with exponent `k`; depends on the whole sample | [[Chen1985](references.md#chen1985)] |
| `"value"` | Delgado–Vila–Voxman value, ∫ 2α (A^L_α + A^U_α)/2 dα | [[DelgadoVilaVoxman1998](references.md#delgadovilavoxman1998)] |

A callable `f(sample) -> array` can be passed as `method` as well.

## Example

Three triangular numbers, A₁ = (1, 2, 3), A₂ = (2, 3, 5), A₃ = (0, 4, 5): A₂ and A₃ have the same Yager index but different shapes, so the methods disagree on their order.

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

Pos(A ≥ B) = sup{α : A^U_α ≥ B^L_α} [[DuboisPrade1983](references.md#duboisprade1983)] is the height at which the right side of A meets the left side of B. It is 1 when A is not to the left of B, and the necessity of strict dominance is 1 − Pos(B ≥ A).

```python
fz.preference_matrix(A).round(3)
# [[1.    0.5   0.6  ]
#  [1.    1.    0.833]
#  [1.    1.    1.   ]]
```

---

[Documentation home](index.md) · [User guide](user-guide.md) · [Distances](distances.md) · [Fuzzy regression](regression.md) · [API reference](api.md) · [References](references.md)
