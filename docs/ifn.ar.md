# الأعداد الضبابية الحدسية

يحمل العدد الضبابي الحدسي (IFN) $A$ درجتين عند كل نقطة: درجة انتماء $\mu_A(x)$ ودرجة عدم انتماء $\nu_A(x)$، مع $\mu_A(x) + \nu_A(x) \le 1$ [[Atanassov1986](references.md#atanassov1986)]. والباقي

$$
\pi_A(x) = 1 - \mu_A(x) - \nu_A(x)
$$

هو **درجة التردد**: مقدار تردد الأدلة بشأن $x$.

![عدد حدسي مثلثي وعيّنة عشوائية من الأعداد الحدسية](https://raw.githubusercontent.com/yamenetoo/fuzzysample/main/examples/ifn_demo.png)

الخط المتصل هو $\mu_A$، والخط المتقطع هو $1 - \nu_A$، والشريط المظلل بينهما هو التردد.

## التمثيل

تخزّن `IFNSample(mu, outer, w, u)` عدد $n$ من الأعداد الحدسية عبر عيّنتين ضبابيتين طبيعيتين وارتفاعين:

| الجزء | المعنى |
|---|---|
| `mu` ($\mu_0$) | دوال انتماء مُطبَّعة؛ $\mu_A = w\,\mu_0$ |
| `outer` ($\mu_1$) | أعداد ضبابية طبيعية مع $\nu_A = 1 - (1 - u)\,\mu_1$؛ يجب أن يقع كل مقطع من $\mu_0$ داخل مقطع $\mu_1$ |
| `w` | أكبر درجة انتماء، $0 < w \le 1$ |
| `u` | أصغر درجة عدم انتماء، $0 \le u < 1$، مع $w + u \le 1$ |

يُبنى العدد الحدسي المثلثي $\langle (a_1, a_2, a_3);\ (a_1', a_2, a_3') \rangle$ مع $a_1' \le a_1 \le a_2 \le a_3 \le a_3'$ [[Li2010](references.md#li2010)] بالدالة `tifn`:

```python
import fuzzysample as fz

A = fz.tifn((1, 2, 3), (0, 2, 4), w=0.8, u=0.1)
A.membership([1.5, 2.0])      # [0.4, 0.8]
A.nonmembership([1.5, 2.0])   # [0.325, 0.1]
A.hesitation([1.5, 2.0])      # [0.275, 0.1]
A.alpha_cut(0.4)              # {x : mu >= 0.4}  -> [1.5, 2.5]
A.beta_cut(0.55)              # {x : nu <= 0.55} -> [1.0, 3.0]
```

## الأعداد الحدسية العشوائية

تسحب `intuitionistic(dist, n, method, hesitation, w, u, seed, **kwargs)` دوال الانتماء بأي مولّد من مولّدات الحزمة (`"matched"` أو `"epistemic"` أو `"piecewise"` أو دالة قابلة للاستدعاء)، فيبقى ضمان المولّد صحيحًا للدالة $\mu_0$. أما جانب عدم الانتماء فيوسّع كل انتشار بعامل $1 + h$، حيث تُسحب $h$ من `hesitation` (افتراضيًا $\mathcal U(0.2, 1.0)$).

```python
from scipy import stats

S = fz.intuitionistic(stats.gamma(3), 1000, method="matched", spread=0.5,
                      w=0.9, u=0.05, seed=1)
fz.ks_check(S.mu, stats.gamma(3)).pvalue    # 0.874: centroids of mu ~ Gamma(3)
```

تبني `ifn_from_fuzzy(sample, hesitation, w, u)` أعدادًا حدسية حول عيّنة ضبابية موجودة.

## الحساب

تعمل `+ - * /` و`apply` على $\mu_0$ و$\mu_1$ كلٌّ على حدة بمبدأ التوسيع. وتحتفظ النتيجة بالقيمة الأصغر لـ $w$ والقيمة الأكبر لـ $u$ [[Li2010](references.md#li2010)]. ويمكن مزج الأعداد الحادّة والعيّنات الضبابية العادية في العمليات.

```python
B = fz.tifn((2, 3, 4), (1, 3, 6))
C = A + B      # IFNSample(n=1, w=0.8, u=0.1); mu support [3, 7], 1 - nu support [1, 10]
```

## القيمة والغموض والترتيب

اتباعًا لـ [[Li2010](references.md#li2010)]، وبالحساب من مقاطع ألفا كي يُسمح بأي شكل LR أو خطي متعدد القطع ($[L_0, U_0]$ و$[L_1, U_1]$ هما مقطعا $\mu_0$ و$\mu_1$):

| المؤشر | التعريف | الحالة المثلثية |
|---|---|---|
| `value_mu` | $w\int_0^1 \alpha\,(L_0 + U_0)\,d\alpha$ | $w\,(a_1 + 4a_2 + a_3)/6$ |
| `value_nu` | $(1-u)\int_0^1 \alpha\,(L_1 + U_1)\,d\alpha$ | $(1-u)(a_1' + 4a_2 + a_3')/6$ |
| `ambiguity_mu` | $w\int_0^1 \alpha\,(U_0 - L_0)\,d\alpha$ | $w\,(a_3 - a_1)/6$ |
| `ambiguity_nu` | $(1-u)\int_0^1 \alpha\,(U_1 - L_1)\,d\alpha$ | $(1-u)(a_3' - a_1')/6$ |

مع $V(\lambda) = \lambda V_\mu + (1-\lambda) V_\nu$ و$A(\lambda) = \lambda A_\mu + (1-\lambda) A_\nu$، يكون مؤشر الترتيب النسبي

$$
R(\lambda) = \frac{V(\lambda)}{1 + A(\lambda)}, \qquad \lambda \in [0, 1].
$$

```python
A.value_mu, A.value_nu          # 1.6, 1.8
A.ratio_index(0.5)              # 1.186
fz.ifn_rank(S[:5])              # ranks by the ratio index
```

## المسافات والإحصاءات

تجمع `ifn_distance(A, B, metric="bertoluzza", p=2)` مقياسًا $d$ للأعداد الضبابية على المكوّنين مع فروق الارتفاعات [[SzmidtKacprzyk2000](references.md#szmidtkacprzyk2000)]، [[Grzegorzewski2004](references.md#grzegorzewski2004)]:

$$
D(A, B) = \left( \frac{d(\mu_0^A, \mu_0^B)^p + d(\mu_1^A, \mu_1^B)^p}{2} \right)^{1/p} + \lvert w_A - w_B\rvert + \lvert u_A - u_B\rvert .
$$

وهي مقياس، وتؤول إلى $d$ حين يكون الطرفان عددين ضبابيين عاديين. تعطي `ifn_mean` المتوسط مكوّنًا بمكوّن، وتعطي `ifn_variance` تباين Fréchet بهذه المسافة.

## العلاقة بالأعداد الضبابية ذات القيم الفترية

الفترة $[\mu_A(x),\ 1 - \nu_A(x)]$ تجعل كل عدد حدسي عددًا ضبابيًا ذا قيم فترية [[DeschrijverKerre2003](references.md#deschrijverkerre2003)]. تحوّل `A.to_ivfn()` (حين $u = 0$) و`ifn_from_ivfn(iv)` بين النوعين، فيمكن استخدام كل [أدوات IVFN](ivfn.md) على البيانات الحدسية. وتدعم `save` و`load` النوع `IFNSample`. برهان أن كل عيّنة مولَّدة صحيحة موجود في صفحة [النظرية](theory.md) (القسم 8).
