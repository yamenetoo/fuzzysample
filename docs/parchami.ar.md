# الإحصاء الضبابي والجودة الضبابية

تشرح هذه الصفحة الطرق التي أُضيفت في الإصدار 0.7.0. وهي مأخوذة من أعمال عباس پرچمی (Abbas Parchami) وزملائه في اختبار الفرضيات الضبابية، ومؤشرات قابلية العملية، وتحليل التباين، وضبط الجودة الضبابية، وتقدير الكثافة، والاستدلال بدالة الإمكان من بيانات ضبابية. تذكر كل دالة مصدرها في توثيقها، وفي [مرجع الدوال](api.md) شرح كل وسيط.

| الوحدة | الدوال | المصادر |
|---|---|---|
| `extension` | `extend` | [[ParchamiCalculator2019](references.md#parchamicalculator2019)]، [[ParchamiPackages2017](references.md#parchamipackages2017)] |
| `testing` | `fuzzy_p_value`، `normal_mean_test`، `poisson_test`، `compare_fuzzy`، `weighted_p_value_test`، `weighted_normal_mean_test` | [[Parchami2010](references.md#parchami2010)]، [[Parchami2012](references.md#parchami2012)]، [[ParchamiTaheri2016](references.md#parchamitaheri2016)] |
| `capability` | `capability_indices`، `fuzzy_estimate`، `buckley_estimator`، `capability_test` | [[Parchami2005](references.md#parchami2005)]، [[Parchami2007](references.md#parchami2007)]، [[ParchamiTesting2009](references.md#parchamitesting2009)]، [[ParchamiNewGen2010](references.md#parchaminewgen2010)] |
| `anova` | `fuzzy_anova`، `fuzzy_anova_cuts` | [[ParchamiANOVA2017](references.md#parchamianova2017)] |
| `quality` | `quality_degree`، `quality_charts`، `fit_beta` | [[ParchamiCharts2024](references.md#parchamicharts2024)]، [[Ghaderi2025](references.md#ghaderi2025)] |
| `density` | `FuzzyKDE`، `FuzzyCopulaDensity` | [[Khalilpoor2025](references.md#khalilpoor2025)]، [[Khalilpoor2026](references.md#khalilpoor2026)] |
| `likelihood` | `fuzzy_mle`، `fuzzy_em_normal`، `fuzzy_loglik`، `fuzzy_event_probability` | [[ParchamiEM2019](references.md#parchamiem2019)]، [[Denoeux2011](references.md#denoeux2011)] |

```python
import numpy as np
from scipy import stats
import fuzzysample as fs
```

## آلة حاسبة بمبدأ التوسيع

تطبّق الدالة `fs.extend(f, A, B, ...)` أي دالة متصلة على وسائط ضبابية. المقطع $\alpha$ للنتيجة هو مدى $f$ على الصندوق $A_\alpha \times B_\alpha \times \cdots$ [[Zadeh1975](references.md#zadeh1975)]. إذا كانت $f$ رتيبة في كل وسيط فمرِّر `monotone=(+1, -1, ...)` لتحصل على مقاطع دقيقة بسرعة. وإلا فيُبحث عن المدى على شبكة تضم كل الرؤوس، ثم تُحسَّن القيم الطرفية بخوارزمية تحسين.

```python
A, B = fs.triangular(1, 2, 3), fs.triangular(-1, 0, 1)
C = fs.extend(lambda a, b: a**2 + b, A, B)
C.alpha_cut([0, 0.5, 1])     # lower [0, 1.75, 4], upper [10, 6.75, 4]
```

## اختبار الفرضيات بالقيمة الاحتمالية الضبابية

لتكن $p(t, \theta_0)$ قيمة احتمالية كلاسيكية. عندما تكون الإحصاءة المشاهدة $\tilde t$ ضبابية (بيانات ضبابية)، أو يكون حدّ $H_0$ المسمّى $\tilde\theta_0$ ضبابياً (فرضيات ضبابية)، أو كلاهما، تُوسَّع القيمة الاحتمالية إلى عدد ضبابي $\tilde p$ [[Parchami2010](references.md#parchami2010)؛ [Parchami2012](references.md#parchami2012)]. لتكن $[P_L, P_U]$ و$[S_L, S_U]$ مقاطع $\alpha$ لـ $\tilde p$ ولمستوى الدلالة $\tilde\delta$. يُقارن بينهما بالمقدارين

$$\Delta_{PS} = \int_0^1 \big[(P_U - S_L)^+ + (P_L - S_U)^+\big]\,d\alpha, \qquad \Delta_{SP} = \int_0^1 \big[(S_U - P_L)^+ + (S_L - P_U)^+\big]\,d\alpha .$$

تُقبل $H_0$ بدرجة $D(P > S) = \Delta_{PS}/(\Delta_{PS} + \Delta_{SP})$ إذا كانت هذه الدرجة لا تقل عن $1/2$، وإلا تُقبل $H_1$ بدرجة $1 - D(P > S)$. هذه قاعدة حزمتي R `FPV` و`Fuzzy.p.value` [[ParchamiPackages2017](references.md#parchamipackages2017)]. وعندما يكون كل شيء حادّاً نعود إلى الاختبار الكلاسيكي.

```python
t  = fs.triangular(1315, 1327, 1342)     # fuzzy observed mean (lamp lifetimes)
h0 = fs.triangular(1275, 1300, 1325)     # H0: mu is "about 1300"
res = fs.normal_mean_test(t, h0, sd=120, n=36, alternative="greater",
                          sig=fs.triangular(0, 0.05, 0.1))
res            # accept H0 with degree 0.8540; p-value core 0.0885, support (0.0004, 0.6915)
```

تقبل الدالة `fs.fuzzy_p_value(p_value, t, h0b, sig)` أي دالة للقيمة الاحتمالية، وتغطي `fs.poisson_test` متوسط توزيع بواسون.

## الفرضيات الضبابية بالقيم الاحتمالية الموزونة

لاختبار $H_0: \theta \text{ is } H_0(\theta)$ مقابل $H_1: \theta \text{ is } H_1(\theta)$ ببيانات حادّة، يُحوَّل حدّ كل فرضية إلى دالة وزن معيارية، وتُحسب القيمة الاحتمالية الكلاسيكية متوسطاً عليها [[ParchamiTaheri2016](references.md#parchamitaheri2016)]. نحصل بذلك على $p_{01}$ (اختبار $H_0$ مقابل $H_1$) و$p_{10}$ (اختبار $H_1$ مقابل $H_0$ مع عكس منطقة الرفض). تُقبل $H_1$ بمعامل ثقة $p_{10}/(p_{01}+p_{10})$ إذا كان $p_{01} < p_{10}$، وإلا تُقبل $H_0$ بمعامل ثقة $p_{01}/(p_{01}+p_{10})$.

```python
from fuzzysample.testing import smaller, bigger
fs.weighted_normal_mean_test(1.80, smaller(0.2, 3), bigger(0.2, 3), sd=0.479, n=25,
                             bounds=(-1, 4))
# p01=0.1849, p10=0.3278; accept H1 with confidence factor 0.6394
```

تعيد اختبارات الحزمة إنتاج الأمثلة العددية الأربعة في الورقة.

## مؤشرات قابلية العملية

**حدود مواصفات ضبابية.** كثيراً ما يعطي الخبراء الحدود بصيغة «حوالي 7» و«حوالي 13». عندها تصبح المؤشرات $C_p, C_{pu}, C_{pl}, C_{pk}, C_{pm}, C_{pmk}$ أعداداً ضبابية [[Parchami2005](references.md#parchami2005)؛ [ParchamiNewGen2010](references.md#parchaminewgen2010)]:

```python
rng = np.random.default_rng(1); x = rng.normal(10, 0.5, 50)
lsl, usl = fs.triangular(6.5, 7, 7.5), fs.triangular(12.5, 13, 13.5)
ci = fs.capability_indices(x.mean(), x.std(ddof=1), lsl, usl, target=10)
ci["cp"].support, ci["cp"].core      # (1.8725, 2.6215), 2.2470
```

**مقدّرات ضبابية.** تكدّس الدالة `fs.fuzzy_estimate(x, index, lsl, usl)` فترات الثقة $(1-\alpha)$ عندما $\alpha_0 \le \alpha \le 1$ لتكوّن مقدّراً ضبابياً [[Buckley2006](references.md#buckley2006)؛ [Parchami2007](references.md#parchami2007)]. المؤشرات المتاحة: `"cp"` (بتوزيع $\chi^2$ الدقيق)، و`"cpk"` (Bissell)، و`"cpm"` (Boyles، [[Ramezani2011](references.md#ramezani2011)])، و`"mean"`، و`"variance"`.

**اختبار القابلية.** تختبر الدالة `fs.capability_test(x, lsl, usl, c0)` الفرضية $H_0: C_p \le \tilde c_0$ مقابل $H_1: C_p > \tilde c_0$ بقيمة احتمالية ضبابية [[ParchamiTesting2009](references.md#parchamitesting2009)]. يجوز أن يكون أيٌّ من $\tilde c_0$ وLSL وUSL ضبابياً.

## تحليل التباين بمشاهدات ضبابية

المشاهدات أعداد مثلثية متناظرة $T(y, s)$ أو أعداد ضبابية طبيعية متناظرة $N(y, s)$. باستعمال المسافة $d^2(A,B) = \int_0^1 g(\alpha)\{[a_1-b_1]^2 + [a_2-b_2]^2\}\,d\alpha$ مع $g(\alpha) = \tfrac{m+1}{2}\alpha^m$، ينقسم كل مجموع مربعات إلى جزء للمراكز وجزء للانتشارات [[ParchamiANOVA2017](references.md#parchamianova2017)]:

$$SS = SS_y + c\,SS_s,\qquad c = \frac{2}{(m+2)(m+3)}\ \text{(triangular)},\quad c = \frac{1}{m+1}\ \text{(normal)} .$$

تُقارن $F = MSTR/MSE$ بتوزيع $F(r-1, n_t-r)$. وعندما تكون الانتشارات صفراً نحصل على تحليل التباين الأحادي الكلاسيكي نفسه.

```python
y = [rng.normal(m, 1, 6) for m in (0, 0.5, 2)]
r = fs.fuzzy_anova(y, spreads=[np.abs(v) / 10 for v in y])
r.f, r.p_value, r.decision()          # 9.338, 0.0023, 'H1'
```

والدالة `fs.fuzzy_anova_cuts(groups)` بديل يعمل مع عيّنات ضبابية بأي شكل. تجري تحليل التباين الكلاسيكي على طرفي كل مقطع $\alpha$، وتجمع القيم الاحتمالية في قيمة احتمالية ضبابية.

## لوحات المراقبة للجودة الضبابية

تحلّ **الجودة الضبابية** $\mathrm{Tr}(LSL, T, USL)$ محلّ فترة السماح الحادّة [[ParchamiQuality2016](references.md#parchamiquality2016)]. تتحوّل كل قياسة $x$ إلى درجة انتماء $Q(x) \in [0, 1]$. ثم يُرسم متوسط الدرجات ومداها في كل مجموعة جزئية بحدود مئينية: $\mathrm{LCL} = F^{-1}(p/2)$ و$\mathrm{CL} = F^{-1}(1/2)$ و$\mathrm{UCL} = F^{-1}(1-p/2)$ مع $p = 0.0027$ [[ParchamiCharts2024](references.md#parchamicharts2024)؛ [Ghaderi2025](references.md#ghaderi2025)]. خيارات $F$:

| `method` | $F$ |
|---|---|
| `"beta-mle"`، `"beta-mom"` | توزيع Beta مقدَّر بالإمكان الأعظم أو بالعزوم [[Ghaderi2025](references.md#ghaderi2025)] |
| `"empirical"` | التوزيع التجريبي (مئينات من البيانات) |
| `"kde"` | تقدير كثافة نووي بنواة مثلثية (مئينات من الكثافة) |

```python
x = rng.normal(1.5, 0.12, (25, 5))                 # 25 subgroups of 5 pistons
c = fs.quality_charts(x, lsl=1, target=1.5, usl=2, method="beta-mle")
c.xbar, c.r, c.signals()
c.plot()
```

تتحقق اختبارات الحزمة من حدود Beta مقارنةً بالجدول 4 في [[Ghaderi2025](references.md#ghaderi2025)].

## تقدير الكثافة من بيانات ضبابية

تُقسم دالة العضوية لكل مشاهدة ضبابية على مساحتها، وتُستعمل نواةً [[Khalilpoor2025](references.md#khalilpoor2025)]:

$$\hat f(t) = \frac1n\sum_{i=1}^n \frac{\mu_{\tilde x_i}(t)}{\int \mu_{\tilde x_i}}, \qquad \hat F(t) = \frac1n\sum_{i=1}^n \frac{\int_{-\infty}^t \mu_{\tilde x_i}}{\int \mu_{\tilde x_i}} .$$

```python
S = fs.epistemic(stats.norm(5, 2), 200, spread=1.0, seed=3)
k = fs.FuzzyKDE(S)
k.pdf([3, 5, 7]), k.cdf(5), k.ppf([0.05, 0.95]), k.sample_values(1000)
```

ويبني الصنف `fs.FuzzyCopulaDensity(x, y)` كثافة ثنائية من أزواج بيانات ضبابية [[Khalilpoor2026](references.md#khalilpoor2026)]. التوزيعات الهامشية تقديرات `FuzzyKDE`. مقدار الارتباط $\hat\theta$ هو متوسط معاملات الارتباط لمنتصفات النوى، وللأطراف الدنيا للدعامات، وللأطراف العليا. وتُختار عائلة الكوبولا بقاعدة الورقة: FGM تحت 0.15، وAli–Mikhail–Haq حتى 0.33، وGaussian فوق ذلك.

## دالة الإمكان وخوارزمية EM

احتمال المشاهدة الضبابية بمفهوم زاده هو $P(\tilde x) = \int \mu(x) f(x;\theta)\,dx = \int_0^1 P_\theta(\tilde x^L_\alpha \le X \le \tilde x^U_\alpha)\,d\alpha$ [[Zadeh1968](references.md#zadeh1968)]. تعظّم الدالة `fs.fuzzy_mle(family, sample)` دالة الإمكان الناتجة لأي عائلة من `scipy.stats` [[Denoeux2011](references.md#denoeux2011)]. وتنفّذ `fs.fuzzy_em_normal(sample)` خوارزمية EM للنموذج الطبيعي [[ParchamiEM2019](references.md#parchamiem2019)؛ [ParchamiEM2023](references.md#parchamiem2023)]. والطريقتان تعطيان التقدير نفسه:

```python
em = fs.fuzzy_em_normal(S)
em.mean, em.sd, em.iterations           # 5.0966, 2.0194, 8
fs.fuzzy_mle(stats.norm, S)             # ([5.0966, 2.0194], loglik -428.35)
```

---

[الصفحة الرئيسية](index.md) · [دليل الاستخدام](user-guide.md) · [مرجع الدوال](api.md) · [المراجع](references.md)
