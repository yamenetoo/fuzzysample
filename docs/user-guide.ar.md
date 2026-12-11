# دليل الاستخدام

يشرح هذا الدليل كيف تولّد عيّنات ضبابية من توزيع احتمالي وكيف تحلّلها. كل قسم مستقل بذاته، ويوثّق [مرجع الدوال](api.md) جميع الوسائط.

## المفاهيم

**العدد الضبابي** $\tilde A$ مجموعة ضبابية جزئية من $\mathbb{R}$ لها دالة انتماء طبيعية (normal)، نصف مستمرة من الأعلى، محدّبة ضبابيًا، وذات حامل محدود [[Zadeh1965](references.md#zadeh1965); [DuboisPrade1978](references.md#duboisprade1978)]. ويوصف بشكل مكافئ بمقاطع ألفا $\tilde A_\alpha = [\tilde A^L_\alpha, \tilde A^U_\alpha]$ حيث $\alpha \in [0, 1]$.

تخزّن `fuzzysample` عيّنة كاملة من $n$ عددًا ضبابيًا في كائن واحد:

| الحاوية | التمثيل | الاستخدام المعتاد |
|---|---|---|
| `LRSample` | أعداد LR بأشكال قوى $L(t) = 1 - t^p$، وخصائص بصيغ مغلقة | البيانات المثلثية وشبه المنحرفة وأعداد LR الملساء |
| `AlphaCutSample` | مقاطع ألفا على شبكة مشتركة، خطية بين المستويات (PLFN) [[Coroianu2013](references.md#coroianu2013)] | نتائج مبدأ التوسيع والأشكال الاعتباطية |
| `IVFNSample` | زوج من دالتي انتماء سفلى وعليا | البيانات الضبابية ذات القيم الفترية ([الدليل](ivfn.md)) |
| `IFNSample` | دالتا الانتماء وعدم الانتماء | البيانات الضبابية الحدسية ([الدليل](ifn.md)) |

للبيانات الضبابية تفسيران [[CousoDubois2014](references.md#cousodubois2014)]. في التفسير **المعرفي** (epistemic) يكون العدد الضبابي إدراكًا غير دقيق لقيمة حادّة مجهولة [[Kwakernaak1978](references.md#kwakernaak1978)]؛ وفي التفسير **الوجودي** (ontic) يكون العدد الضبابي نفسه هو الشيء المرصود [[PuriRalescu1986](references.md#puriralescu1986)]. تغطي المولّدات الآتية التفسيرين معًا.

## توليد العيّنات الضبابية

تنفّذ المكتبة أربع آليات متكاملة لربط البيانات الضبابية بتوزيع $F$، إضافة إلى ثلاث دوال بناء مبنية عليها.

| الدالة | الكمية التي تتبع $F$ | المُعاد |
|---|---|---|
| `epistemic` | القيمة الحادّة الكامنة وراء كل مشاهدة غير دقيقة (`sample.origin`) | `LRSample` |
| `matched` | خاصية مختارة: مركز الثقل، أو القيمة المتوقعة، أو منتصف النواة أو الحامل، أو خاصية يعرّفها المستخدم | `LRSample` |
| `fuzzy_parameter` | التوزيع $F$ بمعلمات ضبابية، عبر $\tilde X = Q(U; \tilde\Theta)$ ومبدأ التوسيع | `AlphaCutSample` |
| `piecewise` | الأصل أو الخاصية، مع دوال انتماء عشوائية خطية متقطعة | `AlphaCutSample` |
| `from_crisp` | تضبيب بيانات حادّة يقدّمها المستخدم | أيٌّ منهما |
| `multivariate` | توزيع مشترك أو كوبولا للقيم الكامنة | قائمة عيّنات |
| `regression` | استجابات ضبابية تحقق $\mathbb{E}[f(\tilde Y) \mid x] = \beta_0 + x^\top\beta$ | `LRSample` |

يمكن أن تكون الانتشارات ثابتة، أو عشوائية، أو معتمدة على القيمة الكامنة عبر `fs.proportional(c)` و`fs.conditional(fn)`.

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

## تحديد الانتشارات والأشكال والعروض

يقبل كل وسيط انتشار أو عرض أو شكل أو إزاحة أحدَ ما يلي:

- عددًا غير سالب (ثابتًا لكل الأعداد)؛
- توزيعًا مجمّدًا من `scipy.stats` تُسحب منه قيمة واحدة لكل عدد؛
- دالة قابلة للاستدعاء `f(size, rng) -> array`؛
- `fs.proportional(c)`: انتشارًا يساوي $c\,\lvert x\rvert$، أي عدم دقة نسبية لجهاز قياس؛
- `fs.conditional(fn)`: انتشارًا يساوي $\mathrm{fn}(x)$ لأي دالة غير سالبة في القيمة الكامنة.

يحدّد `spread` الجانبين معًا، بينما يحدّدهما `left_spread` و`right_spread` كلًّا على حدة فينتج أعدادًا غير متناظرة. ويحدّد `shape` (أو `left_shape` و`right_shape`) أسّ LR $p$: القيمة $p = 1$ خطية، و$p > 1$ أكثر امتلاءً، و$p < 1$ أنحف.

## التعامل مع العيّنات الضبابية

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

توجد سكربتات كاملة في [`examples/demo.py`](https://github.com/yamenetoo/fuzzysample/blob/main/examples/demo.py) و[`examples/statistics_demo.py`](https://github.com/yamenetoo/fuzzysample/blob/main/examples/statistics_demo.py) و[`examples/ivfn_demo.py`](https://github.com/yamenetoo/fuzzysample/blob/main/examples/ivfn_demo.py).

## الاستدلال الإحصائي المعرفي

في البيانات المعرفية يسحب **البوتستراب المعرفي** [[GrzegorzewskiRomaniuk2022](references.md#grzegorzewskiromaniuk2022)] لكل مشاهدة ضبابية قيمة حادّة من مقاطع ألفا عند مستوى عشوائي، ويكرر ذلك $B$ مرة. بعدها يمكن تطبيق أي إحصاءة أو اختبار تقليدي على العيّنات الحادّة الـ $B$، ويقيس تشتّت النتائج الـ $B$ مدى اعتماد الاستنتاج على عدم دقة البيانات [[GrzegorzewskiRomaniuk2024](references.md#grzegorzewskiromaniuk2024)].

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

| الدالة | الغرض |
|---|---|
| `epistemic_bootstrap(sample, B, method)` | عيّنات بوتستراب حادّة (`"standard"` أو `"antithetic"`؛ ومع `resample=True` يُعاد سحب المشاهدات أيضًا) |
| `epistemic_estimate(sample, statistic, B)` | تقدير نقطي والانحراف المعياري لعدم دقته |
| `epistemic_test(sample, dist)` | اختبار كولموغوروف–سميرنوف أو كرامر–فون ميزس لعيّنة واحدة |
| `epistemic_test(sample, other=...)` | اختبار كولموغوروف–سميرنوف أو مان–ويتني أو t لعيّنتين |
| `fit_epistemic(sample, family, B)` | مواءمة عائلة من `scipy.stats` بالإمكان الأعظم، بالمتوسط على عيّنات البوتستراب |

## قابلية الإعادة والأداء

تقبل جميع الدوال العشوائية الوسيط `seed` (عددًا صحيحًا أو `numpy.random.Generator`)، والبذرة نفسها تعيد العيّنة نفسها دائمًا. تُخزَّن العيّنات مصفوفاتِ NumPy [[Harris2020](references.md#harris2020)]، لذا تنمو الكلفة خطيًا مع $n$: على معالج عادي يستغرق توليد $10^6$ عدد LR مطابق مع مراكز ثقلها نحو 0.3 ثانية، وتوليد $10^5$ عدد بمعلمات ضبابية نحو 0.3 ثانية.
