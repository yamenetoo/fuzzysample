# رگرسیون فازی

`fuzzysample` مدل‌های خطی با **ورودی‌های قطعی و پاسخ فازی** برازش می‌دهد. هر سه برآوردگر یک رابط مشترک دارند:

```python
est.fit(X, Y)        # X: (n, p) crisp array, Y: fuzzy sample of length n
est.predict(X_new)   # fuzzy sample of predictions
est.score(X, Y)      # mean distance between predictions and observations (lower is better)
est.summary()        # fitted coefficients as text
```

`score` هر نام متریکی از `fuzzysample.distances.METRICS` (به‌طور پیش‌فرض `"bertoluzza"`) یا یک تابع فراخوانی‌پذیر را می‌پذیرد.

| برآوردگر | مدل | روش برازش | خروجی |
|---|---|---|---|
| `PossibilisticRegression(h)` | ضرایب، اعداد فازی مثلثی متقارن‌اند [[TanakaUejimaAsai1982](references.md#tanakauejimaasai1982)] | برنامه‌ریزی خطی: کمترین پهنای کل به‌طوری که هر برش $h$ داده درون برش $h$ پیش‌بینی قرار گیرد | مثلثی متقارن |
| `FuzzyLeastSquares("linear")` | مرکز و هر دو پهنا خطی در $x$ | کمترین مربعات در متریک Diamond [[Diamond1988](references.md#diamond1988)]، با فرم بسته | مثلثی |
| `FuzzyLeastSquares("dlr")` | مرکز خطی در $x$ و هر پهنا خطی در مرکز [[DUrsoGastaldi2000](references.md#dursogastaldi2000)] | کمترین مربعات غیرخطی در متریک Diamond | مثلثی |
| `FuzzyQuantileRegression(tau)` | هر سرِ برش‌های آلفا خطی در $x$ | رگرسیون چندکی [[KoenkerBassett1978](references.md#koenkerbassett1978)] برای هر سر و هر سطح، سپس بازچینی یکنوا | نمونهٔ برش‌های آلفا |

دو برآوردگر نخست پاسخ‌های LR را به اعداد مثلثی تبدیل می‌کنند (مرکز = نقطهٔ میانی هسته، پهناها تا تکیه‌گاه)؛ برآوردگر چندکی مستقیماً روی برش‌های آلفا کار می‌کند.

## مثال

داده‌های شبیه‌سازی‌شده با حقیقت معلوم، $y = 3 + 2x + \varepsilon$ با $\varepsilon \sim N(0, 1)$، که با پهناهایی برابر ۱۵٪ پاسخ فازی شده‌اند.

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

مدل دوخطی سازوکار پهنای شبیه‌سازی‌شده ($\text{spread} = 0.15 \times \text{centre}$) را دقیقاً بازمی‌یابد. مدل امکانی ذاتاً پهن‌تر است، چون پیش‌بینی‌هایش باید همهٔ مشاهدات را دربر گیرد.

## انتخاب برآوردگر

- **امکانی** وقتی هدف نواری است که همهٔ مشاهدات را بپوشاند (هدف ابهام است نه خطا). به داده‌های پرت حساس است: یک عدد فرین همهٔ پیش‌بینی‌ها را پهن می‌کند.
- **کمترین مربعات `"linear"`** مدل پیش‌فرض پیش‌بینی نقطه‌ای؛ فرم بسته و سریع. پهناهای پیش‌بینی‌شده‌ای که هنگام برون‌یابی منفی شوند با یک هشدار صفر می‌شوند.
- **کمترین مربعات `"dlr"`** وقتی پهناها با سطح پاسخ بزرگ می‌شوند (نادقیقی ناهمسان)، الگویی رایج در داده‌های اندازه‌گیری‌شده.
- **چندکی** برای برازش‌های استوار (`tau=0.5`) یا نوارهای پیش‌بینی (`tau=0.1` و `0.9`). هر سرِ برش جداگانه برازش داده و نتیجه دوباره تودرتو می‌شود، پس پیش‌بینی‌ها همیشه اعداد فازی معتبرند.
