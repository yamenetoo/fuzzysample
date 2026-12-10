# Fuzzy regression

`fuzzysample` fits linear models with **crisp inputs and a fuzzy response**. All three estimators share one interface:

```python
est.fit(X, Y)        # X: (n, p) crisp array, Y: fuzzy sample of length n
est.predict(X_new)   # fuzzy sample of predictions
est.score(X, Y)      # mean distance between predictions and observations (lower is better)
est.summary()        # fitted coefficients as text
```

`score` accepts any metric name from `fuzzysample.distances.METRICS` (`"bertoluzza"` by default) or a callable.

| Estimator | Model | Fitted by | Output |
|---|---|---|---|
| `PossibilisticRegression(h)` | coefficients are symmetric triangular fuzzy numbers [[TanakaUejimaAsai1982](references.md#tanakauejimaasai1982)] | linear programming: least total spread such that every h-cut of the data lies in the h-cut of the prediction | symmetric triangular |
| `FuzzyLeastSquares("linear")` | centre and both spreads linear in x | least squares in Diamond's metric [[Diamond1988](references.md#diamond1988)], closed form | triangular |
| `FuzzyLeastSquares("dlr")` | centre linear in x, each spread linear in the centre [[DUrsoGastaldi2000](references.md#dursogastaldi2000)] | nonlinear least squares in Diamond's metric | triangular |
| `FuzzyQuantileRegression(tau)` | each alpha-cut end linear in x | quantile regression [[KoenkerBassett1978](references.md#koenkerbassett1978)] per end and level, then monotone rearrangement | alpha-cut sample |

LR responses are reduced to triangular numbers (centre = core midpoint, spreads to the support) by the first two estimators; the quantile estimator works on the alpha-cuts directly.

## Example

Simulated data with a known truth: y = 3 + 2x + N(0,1), fuzzified with spreads equal to 15% of the response.

```python
import numpy as np
import fuzzysample as fz

rng = np.random.default_rng(1)
X = rng.uniform(0, 10, (100, 1))
Y = fz.regression(X, [2.0], intercept=3.0, method="matched",
                  spread=fz.proportional(0.15), seed=4)

for est in [fz.PossibilisticRegression(h=0.2),
            fz.FuzzyLeastSquares("dlr"),
            fz.FuzzyQuantileRegression(0.5)]:
    est.fit(X, Y)
    print(est.summary(), "\nscore =", round(est.score(X, Y), 4))
```

```text
Possibilistic regression (Tanaka), h = 0.2
      coef  (centre; spread)
 intercept  ( 3.8178; 3.5438)
        x1  ( 1.9045; 0.2072)
 vagueness  460.7004
score = 1.3107

Fuzzy least squares (Diamond metric), spreads = 'dlr'
centre:  intercept  3.2932, x1  1.9305
left  = 0.0000 + 0.1500 * centre
right = -0.0000 + 0.1500 * centre
RSS     299.8138
score = 0.7967

Fuzzy quantile regression, tau = 0.5
support lower: intercept  2.7719, x1  1.6405
support upper: intercept  3.7502, x1  2.2195
core lower:    intercept  3.2611, x1  1.9300
core upper:    intercept  3.2611, x1  1.9300
score = 0.7954
```

The doubly linear model recovers the simulated spread mechanism (spread = 0.15 × centre) exactly. The possibilistic model is wider by design, because its predictions must contain every observation.

## Choosing an estimator

- **Possibilistic** when the aim is a band that covers all observations (vagueness, not error, is the target). Sensitive to outliers: one extreme number widens every prediction.
- **Least squares, `"linear"`** as the default point-prediction model; closed form and fast. Predicted spreads that become negative when extrapolating are set to 0 with a warning.
- **Least squares, `"dlr"`** when spreads grow with the level of the response (heteroscedastic imprecision), a common pattern in measured data.
- **Quantile** for robust fits (`tau=0.5`) or for prediction bands (`tau=0.1` and `0.9`). Each cut end is fitted separately and the result is made nested again, so predictions are always valid fuzzy numbers.

---

[Documentation home](index.md) · [User guide](user-guide.md) · [Distances](distances.md) · [Ranking](ranking.md) · [API reference](api.md) · [References](references.md)
