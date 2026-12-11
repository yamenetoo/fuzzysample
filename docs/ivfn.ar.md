# الأعداد الضبابية ذات القيم الفترية

دعم الأعداد الضبابية ذات القيم الفترية (IVFN) [[Gorzalczany1987](references.md#gorzalczany1987); [WangLi1998](references.md#wangli1998)]: الحاويات، والتوليد العشوائي، والحساب، والمسافات، والإحصاءات.

يُسند العدد الضبابي ذو القيم الفترية $\tilde A = [\tilde A^-, \tilde A^+]$ إلى كل $x$ فترةً من درجات الانتماء $[\mu^-(x), \mu^+(x)]$. في `fuzzysample` تكون الدالة العليا $\mu^+$ عددًا ضبابيًا طبيعيًا، والدالة الدنيا $\mu^- = h\,\mu_0$ حيث $\mu_0$ طبيعية والارتفاع $0 < h \le 1$، بشرط $\mu^- \le \mu^+$. تُسمّى المنطقة بين الدالتين *بصمة عدم اليقين* (FOU). تخزّن `IVFNSample` عيّنة من هذه الأعداد، ويمكن لأي `LRSample` أو `AlphaCutSample` أن تؤدي دور أيٍّ من الدالتين.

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

| الدالة | الوصف |
|----------|-------------|
| `IVFNSample(upper, lower, height)` | عيّنة من IVFN؛ تتحقق من $\mu^- \le \mu^+$ |
| `ivfn(upper, lower, height)` | عدد IVFN واحد مثلثي أو شبه منحرف |
| `from_fuzzy(sample, shrink, height)` | أعداد IVFN دوالها الدنيا هي الأعداد المعطاة مقلَّصة نحو أنويتها |
| `interval_valued(dist, n, method, ...)` | أعداد IVFN عشوائية؛ ضمان `method` (`epistemic`، `matched`، `piecewise`) ينطبق على الدوال العليا |
| `centroid`, `centroid_lower`, `centroid_upper`, `fou_area`, `expected_interval`, `signed_value`, `membership`, `alpha_cut_lower`, `alpha_cut_upper` | الخصائص |
| `+`, `-`, `*`, `/`, `apply` | حساب بمبدأ التوسيع على الدالتين الدنيا والعليا |
| `ivfn_distance(a, b, metric, weight, p)` | $\left[w\,d(\tilde A^+, \tilde B^+)^p + (1 - w)\,d(\tilde A^-, \tilde B^-)^p\right]^{1/p} + (1 - w)\lvert h_A - h_B\rvert$ لأي مقياس ضبابي $d$ |
| `ivfn_hausdorff`, `ivfn_signed_distance` | مسافة هاوسدورف من نوع الأعظم؛ متوسط مسافتي Yao–Wu المؤشَّرتين للدالتين |
| `ivfn_mean`, `ivfn_variance` | المتوسط مقطعًا بمقطع وتباين Fréchet |

<p align="center">
  <img src="https://raw.githubusercontent.com/yamenetoo/fuzzysample/main/examples/ivfn_demo.png" alt="Simulated interval-valued fuzzy numbers" width="85%">
</p>

تجد التعاريف والبراهين التي تستند إليها هذه الدوال في صفحة [النظرية](theory.md) (القسم 7).
