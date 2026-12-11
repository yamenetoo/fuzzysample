# المسافات بين الأعداد الضبابية

تنفّذ `fuzzysample` مقاييس حادّة، ومسافة مؤشَّرة تُستخدم في الترتيب، ومسافات ضبابية القيمة تكون نتيجتها نفسها عددًا ضبابيًا. تقارن جميع الدوال $A_i$ مع $B_i$ عنصرًا بعنصر، وهي متّجهة على العيّنة كلها، وتقبل عيّنات بطول واحد للبثّ (broadcasting). تعيد المسافات الحادّة مصفوفة، وتعيد المسافات الضبابية `AlphaCutSample`.

| الدالة | النوع | التعريف | المرجع |
|----------|------|------------|-----------|
| `bertoluzza(a, b, theta)` | مقياس حادّ | $\left[\int_0^1 (\Delta\mathrm{mid}_\alpha^2 + \theta\,\Delta\mathrm{spr}_\alpha^2)\,d\alpha\right]^{1/2}$ | [[Bertoluzza1995](references.md#bertoluzza1995)], [[Trutschnig2009](references.md#trutschnig2009)] |
| `rho2(a, b)` | مقياس حادّ | `bertoluzza` مع $\theta = 1$ | [[DiamondKloeden1990](references.md#diamondkloeden1990)] |
| `hausdorff_sup(a, b)` | مقياس حادّ | $\sup_\alpha \max(\lvert\Delta A^L_\alpha\rvert, \lvert\Delta A^U_\alpha\rvert)$ | [[PuriRalescu1986](references.md#puriralescu1986)] |
| `grzegorzewski(a, b, p, q)` | مقياس حادّ | $\left[(1-q)\int\lvert\Delta A^L_\alpha\rvert^p d\alpha + q\int\lvert\Delta A^U_\alpha\rvert^p d\alpha\right]^{1/p}$، $p \in [1, \infty]$ | [[Grzegorzewski1998](references.md#grzegorzewski1998)] |
| `signed_distance(a, b)` | مؤشَّرة، للترتيب | $\frac12\int_0^1 (A^L_\alpha + A^U_\alpha - B^L_\alpha - B^U_\alpha)\,d\alpha$ | [[YaoWu2000](references.md#yaowu2000)] |
| `hesamian(a, b)` | مقياس حادّ | $\int_0^1\!\int_0^1 \lvert A_\beta - B_\beta\rvert\, f_\alpha(\beta)\,d\beta\,d\alpha$ على قيم ألفا | [[Hesamian2020](references.md#hesamian2020)] |
| `hesamian_fuzzy(a, b)` | مسافة ضبابية | النسخة الضبابية مما سبق؛ نواتها = `hesamian` | [[Hesamian2020](references.md#hesamian2020)] |
| `fuzzy_absolute_error(a, b)` | مسافة ضبابية | $\lvert A \ominus_G B\rvert$ | [[HesamianAkbari2018](references.md#hesamianakbari2018)] |

هنا يرمز $A_\beta$ إلى *قيم ألفا* للعدد $A$ (`alpha_values`):

$$
A_\beta = \begin{cases} A^L_{2\beta}, & \beta \le \tfrac12,\\[2pt] A^U_{2(1-\beta)}, & \beta \ge \tfrac12. \end{cases}
$$

للفرق المعمّم `generalized_difference(a, b)` مقاطع ألفا $[\min f,\ \max f]$ على $\beta \in [\alpha/2,\ 1 - \alpha/2]$، حيث $f(\beta) = A_\beta - B_\beta$. وخلافًا لفرق Hukuhara وفرق Hukuhara المعمّم، فهو موجود لكل زوج من الأعداد الضبابية.

## اختيار المسافة

- لإحصاءات **من نوع Fréchet** (المتوسطات، والتباينات، والانحدار بالمربعات الصغرى) استخدم `bertoluzza`: فهو مقياس في فضاء هلبرت، ومعلمته $\theta$ توازن بين عدم الدقة (الانتشار) والموقع (المنتصف) [[Trutschnig2009](references.md#trutschnig2009)].
- للإجراءات **الحصينة** استخدم عضو $L_1$ من `grzegorzewski` ($p = 1$) أو `hesamian`؛ وكلاهما حصين بالنسبة لمقياس هاوسدورف [[Hesamian2020](references.md#hesamian2020)].
- **للترتيب** استخدم `signed_distance(a, 0)` [[YaoWu2000](references.md#yaowu2000)].
- لعرض مسافة تحتفظ **بعدم دقة البيانات** استخدم `hesamian_fuzzy` أو `fuzzy_absolute_error` [[HesamianAkbari2018](references.md#hesamianakbari2018)].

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
