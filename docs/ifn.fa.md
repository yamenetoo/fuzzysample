# اعداد فازی شهودی

عدد فازی شهودی (IFN) $A$ در هر نقطه دو درجه دارد: درجهٔ عضویت $\mu_A(x)$ و درجهٔ عدم عضویت $\nu_A(x)$، با $\mu_A(x) + \nu_A(x) \le 1$ [[Atanassov1986](references.md#atanassov1986)]. باقی‌مانده

$$
\pi_A(x) = 1 - \mu_A(x) - \nu_A(x)
$$

**درجهٔ تردید** است: میزان دودلی شواهد دربارهٔ $x$.

![یک IFN مثلثی و یک نمونهٔ تصادفی از IFNها](https://raw.githubusercontent.com/yamenetoo/fuzzysample/main/examples/ifn_demo.png)

خط پیوسته $\mu_A$، خط‌چین $1 - \nu_A$ و نوار سایه‌دار میان آن‌ها تردید است.

## نمایش

`IFNSample(mu, outer, w, u)` تعداد $n$ عدد شهودی را با دو نمونهٔ فازی نرمال و دو ارتفاع نگه می‌دارد:

| بخش | معنا |
|---|---|
| `mu` ($\mu_0$) | توابع عضویت نرمال‌شده؛ $\mu_A = w\,\mu_0$ |
| `outer` ($\mu_1$) | اعداد فازی نرمال با $\nu_A = 1 - (1 - u)\,\mu_1$؛ هر برش $\mu_0$ باید درون برش $\mu_1$ باشد |
| `w` | بزرگ‌ترین درجهٔ عضویت، $0 < w \le 1$ |
| `u` | کوچک‌ترین درجهٔ عدم عضویت، $0 \le u < 1$، با $w + u \le 1$ |

عدد شهودی مثلثی $\langle (a_1, a_2, a_3);\ (a_1', a_2, a_3') \rangle$ با $a_1' \le a_1 \le a_2 \le a_3 \le a_3'$ [[Li2010](references.md#li2010)] با `tifn` ساخته می‌شود:

```python
import fuzzysample as fz

A = fz.tifn((1, 2, 3), (0, 2, 4), w=0.8, u=0.1)
A.membership([1.5, 2.0])      # [0.4, 0.8]
A.nonmembership([1.5, 2.0])   # [0.325, 0.1]
A.hesitation([1.5, 2.0])      # [0.275, 0.1]
A.alpha_cut(0.4)              # {x : mu >= 0.4}  -> [1.5, 2.5]
A.beta_cut(0.55)              # {x : nu <= 0.55} -> [1.0, 3.0]
```

## IFNهای تصادفی

`intuitionistic(dist, n, method, hesitation, w, u, seed, **kwargs)` توابع عضویت را با هر یک از مولدهای بسته (`"matched"`، `"epistemic"`، `"piecewise"` یا یک تابع فراخوانی‌پذیر) می‌کشد، پس تضمین مولد برای $\mu_0$ برقرار می‌ماند. سمت عدم عضویت هر پهنا را با ضریب $1 + h$ گسترش می‌دهد که $h$ از `hesitation` کشیده می‌شود (پیش‌فرض $\mathcal U(0.2, 1.0)$).

```python
from scipy import stats

S = fz.intuitionistic(stats.gamma(3), 1000, method="matched", spread=0.5,
                      w=0.9, u=0.05, seed=1)
fz.ks_check(S.mu, stats.gamma(3)).pvalue    # 0.874: centroids of mu ~ Gamma(3)
```

`ifn_from_fuzzy(sample, hesitation, w, u)` اعداد شهودی را پیرامون یک نمونهٔ فازی موجود می‌سازد.

## حساب

`+ - * /` و `apply` با اصل گسترش جداگانه روی $\mu_0$ و $\mu_1$ عمل می‌کنند. نتیجه $w$ کوچک‌تر و $u$ بزرگ‌تر را نگه می‌دارد [[Li2010](references.md#li2010)]. اعداد قطعی و نمونه‌های فازی معمولی را هم می‌توان در عملیات به کار برد.

```python
B = fz.tifn((2, 3, 4), (1, 3, 6))
C = A + B      # IFNSample(n=1, w=0.8, u=0.1); mu support [3, 7], 1 - nu support [1, 10]
```

## مقدار، ابهام و رتبه‌بندی

به پیروی از [[Li2010](references.md#li2010)]، و با محاسبه از برش‌های آلفا تا هر شکل LR یا تکه‌ای‌خطی مجاز باشد ($[L_0, U_0]$ و $[L_1, U_1]$ برش‌های $\mu_0$ و $\mu_1$ هستند):

| شاخص | تعریف | حالت مثلثی |
|---|---|---|
| `value_mu` | $w\int_0^1 \alpha\,(L_0 + U_0)\,d\alpha$ | $w\,(a_1 + 4a_2 + a_3)/6$ |
| `value_nu` | $(1-u)\int_0^1 \alpha\,(L_1 + U_1)\,d\alpha$ | $(1-u)(a_1' + 4a_2 + a_3')/6$ |
| `ambiguity_mu` | $w\int_0^1 \alpha\,(U_0 - L_0)\,d\alpha$ | $w\,(a_3 - a_1)/6$ |
| `ambiguity_nu` | $(1-u)\int_0^1 \alpha\,(U_1 - L_1)\,d\alpha$ | $(1-u)(a_3' - a_1')/6$ |

با $V(\lambda) = \lambda V_\mu + (1-\lambda) V_\nu$ و $A(\lambda) = \lambda A_\mu + (1-\lambda) A_\nu$، شاخص رتبه‌بندی نسبتی برابر است با

$$
R(\lambda) = \frac{V(\lambda)}{1 + A(\lambda)}, \qquad \lambda \in [0, 1].
$$

```python
A.value_mu, A.value_nu          # 1.6, 1.8
A.ratio_index(0.5)              # 1.186
fz.ifn_rank(S[:5])              # ranks by the ratio index
```

## فاصله‌ها و آماره‌ها

`ifn_distance(A, B, metric="bertoluzza", p=2)` یک متریک $d$ اعداد فازی روی هر دو مؤلفه را با تفاضل ارتفاع‌ها ترکیب می‌کند [[SzmidtKacprzyk2000](references.md#szmidtkacprzyk2000)]، [[Grzegorzewski2004](references.md#grzegorzewski2004)]:

$$
D(A, B) = \left( \frac{d(\mu_0^A, \mu_0^B)^p + d(\mu_1^A, \mu_1^B)^p}{2} \right)^{1/p} + \lvert w_A - w_B\rvert + \lvert u_A - u_B\rvert .
$$

این یک متریک است و وقتی هر دو ورودی اعداد فازی معمولی باشند به $d$ تبدیل می‌شود. `ifn_mean` میانگین مؤلفه‌به‌مؤلفه و `ifn_variance` واریانس فرشه در این فاصله را می‌دهد.

## ارتباط با اعداد فازی بازه‌ای

بازهٔ $[\mu_A(x),\ 1 - \nu_A(x)]$ هر عدد شهودی را به یک عدد فازی بازه‌ای تبدیل می‌کند [[DeschrijverKerre2003](references.md#deschrijverkerre2003)]. `A.to_ivfn()` (برای $u = 0$) و `ifn_from_ivfn(iv)` میان این دو تبدیل می‌کنند، پس همهٔ [ابزارهای IVFN](ivfn.md) روی داده‌های شهودی هم قابل استفاده‌اند. `save` و `load` از `IFNSample` پشتیبانی می‌کنند. برهان معتبر بودن هر نمونهٔ تولیدشده در صفحهٔ [نظریه](theory.md) (بخش ۸) آمده است.
