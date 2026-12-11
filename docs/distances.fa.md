# فاصله میان اعداد فازی

`fuzzysample` متریک‌های قطعی، یک فاصلهٔ علامت‌دار برای رتبه‌بندی، و فاصله‌های فازی‌مقدار را که خروجی‌شان خود یک عدد فازی است پیاده می‌کند. همهٔ توابع $A_i$ را با $B_i$ عنصربه‌عنصر مقایسه می‌کنند، روی کل نمونه برداری‌اند و نمونه‌های به طول یک را برای پخش (broadcasting) می‌پذیرند. فاصله‌های قطعی یک آرایه و فاصله‌های فازی یک `AlphaCutSample` برمی‌گردانند.

| تابع | نوع | تعریف | منبع |
|----------|------|------------|-----------|
| `bertoluzza(a, b, theta)` | متریک قطعی | $\left[\int_0^1 (\Delta\mathrm{mid}_\alpha^2 + \theta\,\Delta\mathrm{spr}_\alpha^2)\,d\alpha\right]^{1/2}$ | [[Bertoluzza1995](references.md#bertoluzza1995)], [[Trutschnig2009](references.md#trutschnig2009)] |
| `rho2(a, b)` | متریک قطعی | `bertoluzza` با $\theta = 1$ | [[DiamondKloeden1990](references.md#diamondkloeden1990)] |
| `hausdorff_sup(a, b)` | متریک قطعی | $\sup_\alpha \max(\lvert\Delta A^L_\alpha\rvert, \lvert\Delta A^U_\alpha\rvert)$ | [[PuriRalescu1986](references.md#puriralescu1986)] |
| `grzegorzewski(a, b, p, q)` | متریک قطعی | $\left[(1-q)\int\lvert\Delta A^L_\alpha\rvert^p d\alpha + q\int\lvert\Delta A^U_\alpha\rvert^p d\alpha\right]^{1/p}$، $p \in [1, \infty]$ | [[Grzegorzewski1998](references.md#grzegorzewski1998)] |
| `signed_distance(a, b)` | علامت‌دار، برای رتبه‌بندی | $\frac12\int_0^1 (A^L_\alpha + A^U_\alpha - B^L_\alpha - B^U_\alpha)\,d\alpha$ | [[YaoWu2000](references.md#yaowu2000)] |
| `hesamian(a, b)` | متریک قطعی | $\int_0^1\!\int_0^1 \lvert A_\beta - B_\beta\rvert\, f_\alpha(\beta)\,d\beta\,d\alpha$ روی مقادیر آلفا | [[Hesamian2020](references.md#hesamian2020)] |
| `hesamian_fuzzy(a, b)` | فاصلهٔ فازی | نسخهٔ فازی فاصلهٔ بالا؛ هسته = `hesamian` | [[Hesamian2020](references.md#hesamian2020)] |
| `fuzzy_absolute_error(a, b)` | فاصلهٔ فازی | $\lvert A \ominus_G B\rvert$ | [[HesamianAkbari2018](references.md#hesamianakbari2018)] |

در اینجا $A_\beta$ *مقادیر آلفای* عدد $A$ است (`alpha_values`):

$$
A_\beta = \begin{cases} A^L_{2\beta}, & \beta \le \tfrac12,\\[2pt] A^U_{2(1-\beta)}, & \beta \ge \tfrac12. \end{cases}
$$

تفاضل تعمیم‌یافتهٔ `generalized_difference(a, b)` برش‌های آلفای $[\min f,\ \max f]$ روی $\beta \in [\alpha/2,\ 1 - \alpha/2]$ دارد که در آن $f(\beta) = A_\beta - B_\beta$. برخلاف تفاضل هوکوهارا و تفاضل هوکوهارای تعمیم‌یافته، این تفاضل برای هر جفت عدد فازی وجود دارد.

## انتخاب فاصله

- برای **آماره‌های نوع فرشه** (میانگین، واریانس و رگرسیون کمترین مربعات) از `bertoluzza` استفاده کنید: یک متریک فضای هیلبرت است و پارامتر $\theta$ آن میان نادقیقی (پهنا) و مکان (نقطهٔ میانی) وزن می‌دهد [[Trutschnig2009](references.md#trutschnig2009)].
- برای روش‌های **استوار** از عضو $L_1$ خانوادهٔ `grzegorzewski` ($p = 1$) یا `hesamian` استفاده کنید؛ هر دو نسبت به متریک هاسدورف استوارند [[Hesamian2020](references.md#hesamian2020)].
- برای **رتبه‌بندی** از `signed_distance(a, 0)` استفاده کنید [[YaoWu2000](references.md#yaowu2000)].
- برای گزارش فاصله‌ای که **نادقیقی داده‌ها** را حفظ کند از `hesamian_fuzzy` یا `fuzzy_absolute_error` استفاده کنید [[HesamianAkbari2018](references.md#hesamianakbari2018)].

## مثال

```python
from scipy import stats
import fuzzysample as fs

A = fs.triangular(5.7, 7.0, 7.7)        # (7; 1.3, 0.7)_T
B = fs.triangular(2.6, 3.0, 3.2)        # (3; 0.4, 0.2)_T

fs.hesamian(A, B)                       # array([3.9667])
fs.signed_distance(A, B)                # array([3.9])
D = fs.hesamian_fuzzy(A, B)             # fuzzy distance; D.core == (3.9667, 3.9667)
E = fs.fuzzy_absolute_error(A, B)       # |A (-)_G B|;    E.support == (3.1, 4.5)

X = fs.matched(stats.norm(), 100, spread=0.3, seed=1)
M = fs.distance_matrix(X, metric="hesamian")   # 100 x 100
```
