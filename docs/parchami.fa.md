# آمار فازی و کیفیت فازی

این صفحه روش‌هایی را شرح می‌دهد که در نسخهٔ 0.7.0 افزوده شده‌اند. این روش‌ها از کارهای عباس پرچمی (Abbas Parchami) و همکارانش گرفته شده‌اند: آزمون فرضیه‌های فازی، شاخص‌های توانایی فرایند، تحلیل واریانس، کنترل کیفیت فازی، برآورد چگالی و استنباط درست‌نمایی با داده‌های فازی. هر تابع منبع خود را در مستندات خود ذکر می‌کند، و [مرجع توابع](api.md) همهٔ آرگومان‌ها را شرح می‌دهد.

| ماژول | توابع | منابع |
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

## ماشین‌حساب اصل گسترش

تابع `fs.extend(f, A, B, ...)` هر تابع پیوسته را روی آرگومان‌های فازی اعمال می‌کند. برش $\alpha$ نتیجه، بُرد $f$ روی جعبهٔ $A_\alpha \times B_\alpha \times \cdots$ است [[Zadeh1975](references.md#zadeh1975)]. اگر $f$ نسبت به هر آرگومان یکنوا باشد، با `monotone=(+1, -1, ...)` برش‌ها دقیق و سریع به دست می‌آیند. در غیر این صورت بُرد روی شبکه‌ای که همهٔ رأس‌ها را در بر دارد جست‌وجو می‌شود و مقادیر کرانی با یک بهینه‌ساز دقیق‌تر می‌شوند.

```python
A, B = fs.triangular(1, 2, 3), fs.triangular(-1, 0, 1)
C = fs.extend(lambda a, b: a**2 + b, A, B)
C.alpha_cut([0, 0.5, 1])     # lower [0, 1.75, 4], upper [10, 6.75, 4]
```

## آزمون فرضیه با p-مقدار فازی

فرض کنید $p(t, \theta_0)$ یک p-مقدار کلاسیک باشد. وقتی آمارهٔ مشاهده‌شدهٔ $\tilde t$ فازی باشد (دادهٔ فازی)، یا مرز $H_0$ یعنی $\tilde\theta_0$ فازی باشد (فرضیهٔ فازی)، یا هر دو، p-مقدار به یک عدد فازی $\tilde p$ گسترش می‌یابد [[Parchami2010](references.md#parchami2010)؛ [Parchami2012](references.md#parchami2012)]. اگر $[P_L, P_U]$ و $[S_L, S_U]$ برش‌های $\alpha$ از $\tilde p$ و از سطح معنی‌داری $\tilde\delta$ باشند، این دو با مقادیر زیر مقایسه می‌شوند:

$$\Delta_{PS} = \int_0^1 \big[(P_U - S_L)^+ + (P_L - S_U)^+\big]\,d\alpha, \qquad \Delta_{SP} = \int_0^1 \big[(S_U - P_L)^+ + (S_L - P_U)^+\big]\,d\alpha .$$

اگر درجهٔ $D(P > S) = \Delta_{PS}/(\Delta_{PS} + \Delta_{SP})$ دست‌کم $1/2$ باشد، $H_0$ با همین درجه پذیرفته می‌شود؛ وگرنه $H_1$ با درجهٔ $1 - D(P > S)$ پذیرفته می‌شود. این قاعدهٔ بسته‌های R به نام `FPV` و `Fuzzy.p.value` است [[ParchamiPackages2017](references.md#parchamipackages2017)]. وقتی همه‌چیز قطعی باشد، آزمون کلاسیک به دست می‌آید.

```python
t  = fs.triangular(1315, 1327, 1342)     # fuzzy observed mean (lamp lifetimes)
h0 = fs.triangular(1275, 1300, 1325)     # H0: mu is "about 1300"
res = fs.normal_mean_test(t, h0, sd=120, n=36, alternative="greater",
                          sig=fs.triangular(0, 0.05, 0.1))
res            # accept H0 with degree 0.8540; p-value core 0.0885, support (0.0004, 0.6915)
```

تابع `fs.fuzzy_p_value(p_value, t, h0b, sig)` هر تابع p-مقداری را می‌پذیرد، و `fs.poisson_test` میانگین توزیع پواسون را پوشش می‌دهد.

## فرضیه‌های فازی با p-مقدارهای وزنی

برای آزمون $H_0: \theta \text{ is } H_0(\theta)$ در برابر $H_1: \theta \text{ is } H_1(\theta)$ با دادهٔ قطعی، مرز هر فرضیه به یک تابع وزن نرمال‌شده تبدیل می‌شود و p-مقدار کلاسیک روی آن میانگین‌گیری می‌شود [[ParchamiTaheri2016](references.md#parchamitaheri2016)]. نتیجه $p_{01}$ (آزمون $H_0$ در برابر $H_1$) و $p_{10}$ (آزمون $H_1$ در برابر $H_0$ با ناحیهٔ ردِ معکوس) است. اگر $p_{01} < p_{10}$ باشد، $H_1$ با عامل اطمینان $p_{10}/(p_{01}+p_{10})$ پذیرفته می‌شود؛ وگرنه $H_0$ با عامل اطمینان $p_{01}/(p_{01}+p_{10})$ پذیرفته می‌شود.

```python
from fuzzysample.testing import smaller, bigger
fs.weighted_normal_mean_test(1.80, smaller(0.2, 3), bigger(0.2, 3), sd=0.479, n=25,
                             bounds=(-1, 4))
# p01=0.1849, p10=0.3278; accept H1 with confidence factor 0.6394
```

آزمون‌های بسته هر چهار مثال عددی مقاله را بازتولید می‌کنند.

## شاخص‌های توانایی فرایند

**حدود مشخصهٔ فازی.** کارشناسان اغلب حدود را به صورت «حدود 7» و «حدود 13» بیان می‌کنند. در این حالت شاخص‌های $C_p, C_{pu}, C_{pl}, C_{pk}, C_{pm}, C_{pmk}$ اعدادی فازی می‌شوند [[Parchami2005](references.md#parchami2005)؛ [ParchamiNewGen2010](references.md#parchaminewgen2010)]:

```python
rng = np.random.default_rng(1); x = rng.normal(10, 0.5, 50)
lsl, usl = fs.triangular(6.5, 7, 7.5), fs.triangular(12.5, 13, 13.5)
ci = fs.capability_indices(x.mean(), x.std(ddof=1), lsl, usl, target=10)
ci["cp"].support, ci["cp"].core      # (1.8725, 2.6215), 2.2470
```

**برآوردگرهای فازی.** تابع `fs.fuzzy_estimate(x, index, lsl, usl)` بازه‌های اطمینان $(1-\alpha)$ را برای $\alpha_0 \le \alpha \le 1$ روی هم می‌چیند و یک برآوردگر فازی می‌سازد [[Buckley2006](references.md#buckley2006)؛ [Parchami2007](references.md#parchami2007)]. شاخص‌های موجود: `"cp"` (با $\chi^2$ دقیق)، `"cpk"` (Bissell)، `"cpm"` (Boyles، [[Ramezani2011](references.md#ramezani2011)])، `"mean"` و `"variance"`.

**آزمون توانایی.** تابع `fs.capability_test(x, lsl, usl, c0)` فرضیهٔ $H_0: C_p \le \tilde c_0$ را در برابر $H_1: C_p > \tilde c_0$ با یک p-مقدار فازی می‌آزماید [[ParchamiTesting2009](references.md#parchamitesting2009)]. هر یک از $\tilde c_0$، LSL و USL می‌تواند فازی باشد.

## تحلیل واریانس با مشاهدات فازی

مشاهدات اعداد مثلثی متقارن $T(y, s)$ یا اعداد فازی نرمال متقارن $N(y, s)$ هستند. با فاصلهٔ $d^2(A,B) = \int_0^1 g(\alpha)\{[a_1-b_1]^2 + [a_2-b_2]^2\}\,d\alpha$ و $g(\alpha) = \tfrac{m+1}{2}\alpha^m$، هر مجموع مربعات به یک بخش برای مراکز و یک بخش برای پهناها تجزیه می‌شود [[ParchamiANOVA2017](references.md#parchamianova2017)]:

$$SS = SS_y + c\,SS_s,\qquad c = \frac{2}{(m+2)(m+3)}\ \text{(triangular)},\quad c = \frac{1}{m+1}\ \text{(normal)} .$$

آمارهٔ $F = MSTR/MSE$ با توزیع $F(r-1, n_t-r)$ مقایسه می‌شود. اگر پهناها صفر باشند، دقیقاً تحلیل واریانس یک‌طرفهٔ کلاسیک به دست می‌آید.

```python
y = [rng.normal(m, 1, 6) for m in (0, 0.5, 2)]
r = fs.fuzzy_anova(y, spreads=[np.abs(v) / 10 for v in y])
r.f, r.p_value, r.decision()          # 9.338, 0.0023, 'H1'
```

تابع `fs.fuzzy_anova_cuts(groups)` جایگزینی است که با نمونه‌های فازی با هر شکلی کار می‌کند. این تابع تحلیل واریانس کلاسیک را روی دو سر هر برش $\alpha$ اجرا می‌کند و p-مقدارها را در یک p-مقدار فازی گرد می‌آورد.

## نمودارهای کنترل برای کیفیت فازی

**کیفیت فازی** $\mathrm{Tr}(LSL, T, USL)$ جایگزین بازهٔ تحمل قطعی می‌شود [[ParchamiQuality2016](references.md#parchamiquality2016)]. هر اندازهٔ $x$ به درجهٔ تعلق $Q(x) \in [0, 1]$ تبدیل می‌شود. سپس میانگین و دامنهٔ درجه‌ها در هر زیرگروه با حدود صدکی رسم می‌شود: $\mathrm{LCL} = F^{-1}(p/2)$، $\mathrm{CL} = F^{-1}(1/2)$ و $\mathrm{UCL} = F^{-1}(1-p/2)$ با $p = 0.0027$ [[ParchamiCharts2024](references.md#parchamicharts2024)؛ [Ghaderi2025](references.md#ghaderi2025)]. گزینه‌های $F$:

| `method` | $F$ |
|---|---|
| `"beta-mle"`، `"beta-mom"` | توزیع بتا برازش‌شده با درست‌نمایی بیشینه یا گشتاورها [[Ghaderi2025](references.md#ghaderi2025)] |
| `"empirical"` | توزیع تجربی (صدک‌های داده) |
| `"kde"` | برآورد چگالی هسته‌ای با هستهٔ مثلثی (صدک‌های چگالی) |

```python
x = rng.normal(1.5, 0.12, (25, 5))                 # 25 subgroups of 5 pistons
c = fs.quality_charts(x, lsl=1, target=1.5, usl=2, method="beta-mle")
c.xbar, c.r, c.signals()
c.plot()
```

آزمون‌های بسته حدود بتا را با جدول 4 مقالهٔ [[Ghaderi2025](references.md#ghaderi2025)] مقایسه می‌کنند.

## برآورد چگالی از دادهٔ فازی

تابع عضویت هر مشاهدهٔ فازی بر مساحتش تقسیم می‌شود و نقش هسته را بازی می‌کند [[Khalilpoor2025](references.md#khalilpoor2025)]:

$$\hat f(t) = \frac1n\sum_{i=1}^n \frac{\mu_{\tilde x_i}(t)}{\int \mu_{\tilde x_i}}, \qquad \hat F(t) = \frac1n\sum_{i=1}^n \frac{\int_{-\infty}^t \mu_{\tilde x_i}}{\int \mu_{\tilde x_i}} .$$

```python
S = fs.epistemic(stats.norm(5, 2), 200, spread=1.0, seed=3)
k = fs.FuzzyKDE(S)
k.pdf([3, 5, 7]), k.cdf(5), k.ppf([0.05, 0.95]), k.sample_values(1000)
```

کلاس `fs.FuzzyCopulaDensity(x, y)` یک چگالی دومتغیره از جفت‌های دادهٔ فازی می‌سازد [[Khalilpoor2026](references.md#khalilpoor2026)]. حاشیه‌ها برآوردهای `FuzzyKDE` هستند. وابستگی $\hat\theta$ میانگین همبستگی‌های نقاط میانی هسته‌ها، کران‌های پایین تکیه‌گاه‌ها و کران‌های بالای آن‌هاست. خانوادهٔ مفصل طبق قاعدهٔ مقاله انتخاب می‌شود: FGM زیر 0.15، Ali–Mikhail–Haq تا 0.33، و Gaussian بالاتر از آن.

## درست‌نمایی و الگوریتم EM

احتمال زاده‌ای یک مشاهدهٔ فازی $P(\tilde x) = \int \mu(x) f(x;\theta)\,dx = \int_0^1 P_\theta(\tilde x^L_\alpha \le X \le \tilde x^U_\alpha)\,d\alpha$ است [[Zadeh1968](references.md#zadeh1968)]. تابع `fs.fuzzy_mle(family, sample)` درست‌نمایی حاصل را برای هر خانواده از `scipy.stats` بیشینه می‌کند [[Denoeux2011](references.md#denoeux2011)]. تابع `fs.fuzzy_em_normal(sample)` الگوریتم EM را برای مدل نرمال اجرا می‌کند [[ParchamiEM2019](references.md#parchamiem2019)؛ [ParchamiEM2023](references.md#parchamiem2023)]. هر دو روش یک برآورد را می‌دهند:

```python
em = fs.fuzzy_em_normal(S)
em.mean, em.sd, em.iterations           # 5.0966, 2.0194, 8
fs.fuzzy_mle(stats.norm, S)             # ([5.0966, 2.0194], loglik -428.35)
```

---

[خانه](index.md) · [راهنمای کاربر](user-guide.md) · [مرجع توابع](api.md) · [منابع](references.md)
