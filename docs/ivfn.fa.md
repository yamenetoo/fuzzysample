# اعداد فازی بازه‌ای

پشتیبانی از اعداد فازی بازه‌ای (IVFN) [[Gorzalczany1987](references.md#gorzalczany1987); [WangLi1998](references.md#wangli1998)]: ظرف‌ها، تولید تصادفی، حساب، فاصله‌ها و آماره‌ها.

عدد فازی بازه‌ای $\tilde A = [\tilde A^-, \tilde A^+]$ به هر $x$ بازه‌ای از درجه‌های عضویت $[\mu^-(x), \mu^+(x)]$ نسبت می‌دهد. در `fuzzysample` تابع بالایی $\mu^+$ یک عدد فازی نرمال است و تابع پایینی $\mu^- = h\,\mu_0$ است که در آن $\mu_0$ نرمال و ارتفاع $0 < h \le 1$ است، به شرط $\mu^- \le \mu^+$. ناحیهٔ میان دو تابع *ردپای عدم قطعیت* (FOU) نام دارد. `IVFNSample` نمونه‌ای از این اعداد را نگه می‌دارد و هر `LRSample` یا `AlphaCutSample` می‌تواند نقش هر یک از دو تابع را داشته باشد.

```python
from scipy import stats
import fuzzysample as fs

F = stats.gamma(3, scale=2)

# Random IVFNs: upper functions with centroids ~ F, lower functions shrunk towards the core
s = fs.interval_valued(F, 1000, method="matched", spread=stats.expon(scale=0.6),
                       shrink=stats.uniform(0.3, 0.5), height=0.8, seed=1)

x = fs.ivfn(upper=(1, 3, 6), lower=(2, 3, 4), height=0.7)   # a single IVFN
y = fs.from_fuzzy(fs.piecewise(F, 100, seed=2), shrink=0.5)  # IVFNs from ordinary fuzzy numbers

s.centroid, s.fou_area, s.membership([2.5, 3.0])             # characteristics
r = (s + x) * 2                                              # arithmetic (heights: min rule)
fs.ivfn_distance(s, x, metric="bertoluzza", weight=0.5)      # IVFN metric from any fuzzy metric
fs.ivfn_hausdorff(s, x), fs.ivfn_signed_distance(s, x)
fs.ivfn_mean(s), fs.ivfn_variance(s)                         # Aumann mean, Fréchet variance
s.plot(range(5))                                             # FOU plot
```

| تابع | توضیح |
|----------|-------------|
| `IVFNSample(upper, lower, height)` | نمونه‌ای از IVFNها؛ شرط $\mu^- \le \mu^+$ را بررسی می‌کند |
| `ivfn(upper, lower, height)` | یک IVFN مثلثی یا ذوزنقه‌ای |
| `from_fuzzy(sample, shrink, height)` | IVFNهایی که توابع پایینی‌شان همان اعداد داده‌شده‌اند که به سمت هسته جمع شده‌اند |
| `interval_valued(dist, n, method, ...)` | IVFNهای تصادفی؛ تضمین `method` (`epistemic`، `matched`، `piecewise`) برای توابع بالایی برقرار است |
| `centroid`, `centroid_lower`, `centroid_upper`, `fou_area`, `expected_interval`, `signed_value`, `membership`, `alpha_cut_lower`, `alpha_cut_upper` | مشخصه‌ها |
| `+`, `-`, `*`, `/`, `apply` | حساب با اصل گسترش روی توابع پایینی و بالایی |
| `ivfn_distance(a, b, metric, weight, p)` | $\left[w\,d(\tilde A^+, \tilde B^+)^p + (1 - w)\,d(\tilde A^-, \tilde B^-)^p\right]^{1/p} + (1 - w)\lvert h_A - h_B\rvert$ برای هر متریک فازی $d$ |
| `ivfn_hausdorff`, `ivfn_signed_distance` | فاصلهٔ هاسدورف از نوع بیشینه؛ میانگین فاصله‌های علامت‌دار Yao–Wu دو تابع |
| `ivfn_mean`, `ivfn_variance` | میانگین برش‌به‌برش و واریانس فرشه |

<p align="center">
  <img src="https://raw.githubusercontent.com/yamenetoo/fuzzysample/main/examples/ivfn_demo.png" alt="Simulated interval-valued fuzzy numbers" width="85%">
</p>

تعریف‌ها و برهان‌های پشتوانهٔ این توابع در صفحهٔ [نظریه](theory.md) (بخش ۷) آمده است.
