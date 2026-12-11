# الانحدار الضبابي

تُوائم `fuzzysample` نماذج خطية **بمدخلات حادّة واستجابة ضبابية**. تشترك المقدِّرات الثلاثة في واجهة واحدة:

```python
est.fit(X, Y)        # X: (n, p) crisp array, Y: fuzzy sample of length n
est.predict(X_new)   # fuzzy sample of predictions
est.score(X, Y)      # mean distance between predictions and observations (lower is better)
est.summary()        # fitted coefficients as text
```

تقبل `score` أي اسم مقياس من `fuzzysample.distances.METRICS` (`"bertoluzza"` افتراضيًا) أو دالة قابلة للاستدعاء.

| المقدِّر | النموذج | طريقة المواءمة | المُخرَج |
|---|---|---|---|
| `PossibilisticRegression(h)` | المعاملات أعداد ضبابية مثلثية متناظرة [[TanakaUejimaAsai1982](references.md#tanakauejimaasai1982)] | برمجة خطية: أصغر انتشار كلي بحيث يقع كل مقطع $h$ من البيانات داخل مقطع $h$ من التنبؤ | مثلثي متناظر |
| `FuzzyLeastSquares("linear")` | المركز والانتشاران خطية في $x$ | المربعات الصغرى في مقياس Diamond [[Diamond1988](references.md#diamond1988)]، بصيغة مغلقة | مثلثي |
| `FuzzyLeastSquares("dlr")` | المركز خطي في $x$، وكل انتشار خطي في المركز [[DUrsoGastaldi2000](references.md#dursogastaldi2000)] | مربعات صغرى غير خطية في مقياس Diamond | مثلثي |
| `FuzzyQuantileRegression(tau)` | كل طرف من أطراف مقاطع ألفا خطي في $x$ | انحدار كمّي [[KoenkerBassett1978](references.md#koenkerbassett1978)] لكل طرف ومستوى، ثم إعادة ترتيب رتيبة | عيّنة مقاطع ألفا |

يختزل المقدِّران الأولان استجابات LR إلى أعداد مثلثية (المركز = منتصف النواة، والانتشارات حتى الحامل)، بينما يعمل المقدِّر الكمّي على مقاطع ألفا مباشرة.

## مثال

بيانات محاكاة معروفة الحقيقة، $y = 3 + 2x + \varepsilon$ مع $\varepsilon \sim N(0, 1)$، ضُبّبت بانتشارات تساوي 15% من الاستجابة.

```python
import numpy as np
import fuzzysample as fz

rng = np.random.default_rng(1)
X = rng.uniform(0, 10, (100, 1))
Y = fz.regression(X, [2.0], intercept=3.0, method="matched",
                  spread=fz.proportional(0.15), seed=4)

for est in [fz.PossibilisticRegression(h=0.2),
            fz.FuzzyLeastSquares("dlr"),
            fz.FuzzyQuantileRegression(0.5)]:
    est.fit(X, Y)
    print(est.summary(), "\nscore =", round(est.score(X, Y), 4))
```

```text
Possibilistic regression (Tanaka), h = 0.2
      coef  (centre; spread)
 intercept  ( 3.8178; 3.5438)
        x1  ( 1.9045; 0.2072)
 vagueness  460.7004
score = 1.3107

Fuzzy least squares (Diamond metric), spreads = 'dlr'
centre:  intercept  3.2932, x1  1.9305
left  = 0.0000 + 0.1500 * centre
right = -0.0000 + 0.1500 * centre
RSS     299.8138
score = 0.7967

Fuzzy quantile regression, tau = 0.5
support lower: intercept  2.7719, x1  1.6405
support upper: intercept  3.7502, x1  2.2195
core lower:    intercept  3.2611, x1  1.9300
core upper:    intercept  3.2611, x1  1.9300
score = 0.7954
```

يستعيد النموذج الخطي المضاعف آلية الانتشار المحاكاة ($\text{spread} = 0.15 \times \text{centre}$) بدقة تامة. أما النموذج الإمكاني فهو أعرض بطبيعته، لأن تنبؤاته يجب أن تحتوي كل مشاهدة.

## اختيار المقدِّر

- **الإمكاني** حين يكون الهدف نطاقًا يغطي جميع المشاهدات (الهدف هو الغموض لا الخطأ). وهو حساس للقيم الشاذة: عدد واحد متطرف يوسّع كل التنبؤات.
- **المربعات الصغرى `"linear"`** نموذج التنبؤ النقطي الافتراضي؛ صيغته مغلقة وسريع. الانتشارات المتنبأ بها التي تصبح سالبة عند الاستقراء خارج المدى تُجعل صفرًا مع تحذير.
- **المربعات الصغرى `"dlr"`** حين تكبر الانتشارات مع مستوى الاستجابة (عدم دقة متغيرة التباين)، وهو نمط شائع في البيانات المقيسة.
- **الكمّي** للمواءمات الحصينة (`tau=0.5`) أو لنطاقات التنبؤ (`tau=0.1` و`0.9`). يُوائَم كل طرف من أطراف المقاطع على حدة ثم تُعاد النتيجة متداخلة، فتكون التنبؤات دائمًا أعدادًا ضبابية صحيحة.
