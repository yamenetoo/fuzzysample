# راهنمای کاربر

این راهنما نشان می‌دهد چگونه از یک توزیع احتمال نمونه‌های فازی تولید و آن‌ها را تحلیل کنید. هر بخش مستقل است و [مرجع توابع](api.md) همهٔ آرگومان‌ها را مستند می‌کند.

## مفاهیم

**عدد فازی** $\tilde A$ زیرمجموعه‌ای فازی از $\mathbb{R}$ است با تابع عضویتی نرمال، نیم‌پیوستهٔ بالایی، محدب فازی و با تکیه‌گاه کران‌دار [[Zadeh1965](references.md#zadeh1965); [DuboisPrade1978](references.md#duboisprade1978)]. این عدد به‌طور هم‌ارز با برش‌های آلفای خود، $\tilde A_\alpha = [\tilde A^L_\alpha, \tilde A^U_\alpha]$ با $\alpha \in [0, 1]$، توصیف می‌شود.

`fuzzysample` یک نمونهٔ کامل از $n$ عدد فازی را در یک شیء نگه می‌دارد:

| ظرف | نمایش | کاربرد معمول |
|---|---|---|
| `LRSample` | اعداد LR با شکل‌های توانی $L(t) = 1 - t^p$ و مشخصه‌های با فرم بسته | داده‌های مثلثی، ذوزنقه‌ای و LR هموار |
| `AlphaCutSample` | برش‌های آلفا روی یک شبکهٔ مشترک، خطی میان سطوح (PLFN) [[Coroianu2013](references.md#coroianu2013)] | نتایج اصل گسترش و شکل‌های دلخواه |
| `IVFNSample` | زوجی از توابع عضویت پایینی و بالایی | داده‌های فازی بازه‌ای ([راهنما](ivfn.md)) |
| `IFNSample` | توابع عضویت و عدم عضویت | داده‌های فازی شهودی ([راهنما](ifn.md)) |

داده‌های فازی دو تعبیر دارند [[CousoDubois2014](references.md#cousodubois2014)]. در تعبیر **معرفتی** (epistemic) عدد فازی ادراکی نادقیق از یک مقدار قطعی ناشناخته است [[Kwakernaak1978](references.md#kwakernaak1978)]؛ در تعبیر **هستی‌شناختی** (ontic) خود عدد فازی شیء مشاهده‌شده است [[PuriRalescu1986](references.md#puriralescu1986)]. مولدهای زیر هر دو تعبیر را پوشش می‌دهند.

## تولید نمونه‌های فازی

کتابخانه چهار سازوکار مکمل برای پیوند دادن داده‌های فازی به یک توزیع $F$ و سه سازندهٔ مبتنی بر آن‌ها را پیاده می‌کند.

| تابع | کمیتی که از $F$ پیروی می‌کند | خروجی |
|---|---|---|
| `epistemic` | مقدار قطعی پنهان در پسِ هر مشاهدهٔ نادقیق (`sample.origin`) | `LRSample` |
| `matched` | یک مشخصهٔ انتخابی: مرکز ثقل، مقدار مورد انتظار، نقطهٔ میانی هسته یا تکیه‌گاه، یا مشخصه‌ای تعریف‌شده توسط کاربر | `LRSample` |
| `fuzzy_parameter` | توزیع $F$ با پارامترهای فازی، از راه $\tilde X = Q(U; \tilde\Theta)$ و اصل گسترش | `AlphaCutSample` |
| `piecewise` | مبدأ یا مشخصه، با توابع عضویت تصادفی تکه‌ای‌خطی | `AlphaCutSample` |
| `from_crisp` | فازی‌سازی داده‌های قطعی کاربر | هر دو |
| `multivariate` | توزیع توأم یا مفصل (copula) مقادیر پنهان | فهرستی از نمونه‌ها |
| `regression` | پاسخ‌های فازی با $\mathbb{E}[f(\tilde Y) \mid x] = \beta_0 + x^\top\beta$ | `LRSample` |

پهناها می‌توانند ثابت، تصادفی یا وابسته به مقدار پنهان باشند، از راه `fs.proportional(c)` و `fs.conditional(fn)`.

```python
import numpy as np
from scipy import stats
import fuzzysample as fs

F = stats.gamma(3, scale=2)

# Epistemic model: crisp X ~ F observed with 5 % relative imprecision
s1 = fs.epistemic(F, 1000, spread=fs.proportional(0.05),
                  core_width=stats.uniform(0, 0.2), shift=stats.norm(0, 0.1), seed=1)

# Matched characteristic: centroids are exactly distributed as F
s2 = fs.matched(F, 1000, characteristic="centroid",
                left_spread=stats.expon(scale=0.4), right_spread=stats.gamma(2),
                shape=stats.uniform(0.5, 2), seed=2)

# Fuzzy parameters: triangular shape, trapezoidal scale
s3 = fs.fuzzy_parameter(stats.gamma, 1000,
                        {"a": (2.5, 3, 3.5), "scale": (1.8, 1.9, 2.1, 2.3)}, seed=3)

# Random piecewise-linear fuzzy numbers
s4 = fs.piecewise(F, 1000, knots=4, seed=4)

# Fuzzified observed data, dependent fuzzy data and fuzzy regression data
s5 = fs.from_crisp([2.1, 3.4, 5.0], spread=0.3)
x, y = fs.multivariate(stats.multivariate_normal([0, 0], [[1, .8], [.8, 1]]), 500,
                       method="matched", spread=0.2, seed=5)
X = np.random.default_rng(6).normal(size=(500, 2))
yf = fs.regression(X, [2.0, -1.0], intercept=3.0, spread=fs.proportional(0.1), seed=7)
```

## تعیین پهناها، شکل‌ها و عرض‌ها

هر آرگومان پهنا، عرض، شکل یا جابه‌جایی یکی از این‌ها را می‌پذیرد:

- عددی نامنفی (ثابت برای همهٔ اعداد)؛
- یک توزیع ثابت‌شده از `scipy.stats` که برای هر عدد یک مقدار از آن کشیده می‌شود؛
- یک تابع فراخوانی‌پذیر `f(size, rng) -> array`؛
- `fs.proportional(c)`: پهنایی برابر $c\,\lvert x\rvert$، یعنی خطای نسبی یک دستگاه اندازه‌گیری؛
- `fs.conditional(fn)`: پهنایی برابر $\mathrm{fn}(x)$ برای هر تابع نامنفی از مقدار پنهان.

`spread` هر دو طرف را تعیین می‌کند؛ `left_spread` و `right_spread` آن‌ها را جداگانه تعیین می‌کنند و اعداد نامتقارن می‌سازند. `shape` (یا `left_shape` و `right_shape`) نمای LR یعنی $p$ را تعیین می‌کند: $p = 1$ خطی، $p > 1$ پُرتر و $p < 1$ باریک‌تر است.

## کار با نمونه‌های فازی

```python
# Representation and validation
s3.alpha_cut(0.5)                                   # (lower, upper) arrays
fs.ks_check(s2, F, "centroid")                      # goodness of fit of the stated property
fs.is_nested(s3)                                    # structural validity of the alpha-cuts

# Arithmetic (element-wise, with broadcasting)
(s1 + fs.triangular(0, 1, 2)) * 2
s1.apply(np.log)                                    # monotone maps through alpha-cuts

# Metrics and descriptive statistics
fs.bertoluzza(s1, s2, theta=1/3)                    # pairwise Bertoluzza distance
fs.hesamian(s1, s2)                                 # Hesamian (2020) integral distance
fs.fuzzy_absolute_error(s1, s2)                     # fuzzy-valued distance |A (-)_G B|
fs.mean(s1), fs.variance(s1), fs.median(s1)

# Epistemic inference
fs.epistemic_estimate(s1, np.median, B=500)         # estimate and imprecision s.d.
fs.epistemic_test(s1, F, B=200)                     # one-sample goodness of fit
fs.epistemic_test(s1, other=s4, test="ks")          # two-sample comparison
fs.fit_epistemic(s1, stats.gamma, B=100, floc=0)    # maximum likelihood from fuzzy data

# Input / output
fs.save(s1, "s1.npz"); s1 = fs.load("s1.npz")
s2.to_dataframe()                                   # requires pandas
s4.plot(range(10))                                  # requires matplotlib
```

اسکریپت‌های کامل در [`examples/demo.py`](https://github.com/yamenetoo/fuzzysample/blob/main/examples/demo.py)، [`examples/statistics_demo.py`](https://github.com/yamenetoo/fuzzysample/blob/main/examples/statistics_demo.py) و [`examples/ivfn_demo.py`](https://github.com/yamenetoo/fuzzysample/blob/main/examples/ivfn_demo.py) آمده‌اند.

## استنباط آماری معرفتی

برای داده‌های معرفتی، **بوت‌استرپ معرفتی** [[GrzegorzewskiRomaniuk2022](references.md#grzegorzewskiromaniuk2022)] برای هر مشاهدهٔ فازی یک مقدار قطعی از برش‌های آلفای آن در سطحی تصادفی می‌کشد و این کار را $B$ بار تکرار می‌کند. سپس هر آماره یا آزمون کلاسیکی را می‌توان روی $B$ نمونهٔ قطعی به کار برد؛ پراکندگی $B$ نتیجه نشان می‌دهد نتیجه‌گیری تا چه حد به نادقیقی داده‌ها وابسته است [[GrzegorzewskiRomaniuk2024](references.md#grzegorzewskiromaniuk2024)].

```python
import numpy as np
from scipy import stats
import fuzzysample as fs

F = stats.gamma(a=3, scale=2)
Y = fs.epistemic(F, 200, spread=fs.proportional(0.1), seed=1)

est = fs.epistemic_estimate(Y, np.mean, B=500, seed=2)
est["estimate"], est["sd"]                 # (5.806, 0.016)

res = fs.epistemic_test(Y, F, B=200, seed=3)
res["pvalue_median"], res["pvalue_range"]  # (0.281, (0.104, 0.546))
```

| تابع | هدف |
|---|---|
| `epistemic_bootstrap(sample, B, method)` | نمونه‌های بوت‌استرپ قطعی (`"standard"` یا `"antithetic"`؛ با `resample=True` مشاهدات هم بازنمونه‌گیری می‌شوند) |
| `epistemic_estimate(sample, statistic, B)` | برآورد نقطه‌ای و انحراف معیار نادقیقی آن |
| `epistemic_test(sample, dist)` | آزمون یک‌نمونه‌ای کولموگوروف–اسمیرنوف یا کرامر–فون میزس |
| `epistemic_test(sample, other=...)` | آزمون دونمونه‌ای کولموگوروف–اسمیرنوف، من–ویتنی یا t |
| `fit_epistemic(sample, family, B)` | برازش درست‌نمایی بیشینهٔ یک خانواده از `scipy.stats`، میانگین‌گیری‌شده روی نمونه‌های بوت‌استرپ |

## تکرارپذیری و کارایی

همهٔ توابع تصادفی آرگومان `seed` (عدد صحیح یا `numpy.random.Generator`) را می‌پذیرند و بذر یکسان همیشه همان نمونه را بازتولید می‌کند. نمونه‌ها به‌صورت آرایه‌های NumPy ذخیره می‌شوند [[Harris2020](references.md#harris2020)]، پس هزینه به‌طور خطی با $n$ رشد می‌کند: روی یک پردازندهٔ معمولی، تولید $10^6$ عدد LR منطبق همراه با مرکز ثقلشان حدود ۰٫۳ ثانیه و تولید $10^5$ عدد با پارامتر فازی حدود ۰٫۳ ثانیه طول می‌کشد.
