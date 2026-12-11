# النظرية التي تقوم عليها fuzzysample

تعرض هذه الملاحظة النتائج التي تعتمد عليها المولّدات وتبرهنها. الترميز: للعدد الضبابي $A$ مقاطع ألفا متداخلة ومتراصّة $A_\alpha = [A_\alpha^L, A_\alpha^U]$، $\alpha \in [0, 1]$، ودالة انتمائه

$$
\mu_A(x) = \int_0^1 \mathbf{1}\{x \in A_\alpha\}\, d\alpha .
$$

## 1. أعداد LR ذات الأشكال الأُسّية

لعدد `LRSample` نواة $[m_1, m_2]$، وانتشاران $l, r \ge 0$، وأسّا شكل $p, q > 0$، ومقاطع

$$
A_\alpha^L = m_1 - l\,(1-\alpha)^{1/p}, \qquad A_\alpha^U = m_2 + r\,(1-\alpha)^{1/q}.
$$

**القضية 1 (الصيغ المغلقة).** مع $e_1(p) = \dfrac{p}{p+1}$ و$e_2(p) = \dfrac{p}{p+2}$:

- المساحة: $\displaystyle\int \mu_A = (m_2 - m_1) + l\,e_1(p) + r\,e_1(q)$؛
- القيمة المتوقعة: $\displaystyle \mathrm{EV}(A) = \int_0^1 \frac{A_\alpha^L + A_\alpha^U}{2}\, d\alpha = \frac{m_1 + m_2}{2} + \frac{r\,e_1(q) - l\,e_1(p)}{2}$؛
- العزم الأول: $\displaystyle\int x\,\mu_A(x)\,dx = \tfrac12\left[m_2^2 + 2 m_2 r\, e_1(q) + r^2 e_2(q) - m_1^2 + 2 m_1 l\, e_1(p) - l^2 e_2(p)\right]$،

ومركز الثقل هو نسبة الأخيرين.

*البرهان.* $\int_0^1 (1-\alpha)^{k/p}\, d\alpha = p/(p+k)$. المساحة هي $\int_0^1 (A_\alpha^U - A_\alpha^L)\, d\alpha$، وبمبرهنة Fubini

$$
\int x\,\mu_A(x)\,dx = \int_0^1 \int_{A_\alpha^L}^{A_\alpha^U} x\,dx\,d\alpha = \frac12 \int_0^1 \left[(A_\alpha^U)^2 - (A_\alpha^L)^2\right] d\alpha .
$$

وبفك المربعات نحصل على الصيغة. $\blacksquare$

في `AlphaCutSample` تكون المقاطع خطية بين المستويات، فتُحسب التكاملات نفسها بدقة قطعةً قطعة (قاعدة Simpson دقيقة للمُكامَل التربيعي).

## 2. المولّد المعرفي

يُرصد $X \sim F$ عددًا من نوع LR مركز نواته $c = X + \varepsilon$ وعرض نواته $w$.

**القضية 2 (الأصل ممكن دائمًا).** باختيار

$$
l = l_0 + \max(0,\ \varepsilon - w/2), \qquad r = r_0 + \max(0,\ -\varepsilon - w/2), \qquad l_0, r_0 \ge 0,
$$

يكون $X \in \operatorname{supp}(\tilde X)$ لكل تحقق.

*البرهان.* إذا كان $\varepsilon \ge w/2$ فإن $X$ يقع يسار النواة و$c - w/2 - l = X + \varepsilon - w/2 - l_0 - (\varepsilon - w/2) = X - l_0 \le X$. الحالة $\varepsilon \le -w/2$ متناظرة، وحين $\lvert\varepsilon\rvert < w/2$ يقع $X$ في النواة. $\blacksquare$

## 3. مطابقة خاصية

نسمّي $f$ *متكافئة الانسحاب* إذا كان $f(A + t) = f(A) + t$ لكل $t$ حقيقي. مركز الثقل والقيمة المتوقعة ومنتصف النواة ومنتصف الحامل كلها كذلك؛ أما المساحة والعرض والغموض فليست كذلك.

**القضية 3.** ليكن $A_0$ عددًا ضبابيًا عشوائيًا ("الشكل") و$C \sim F$ مستقلًا عن $A_0$. لـ $f$ متكافئة نضع $\tilde X = A_0 + \big(C - f(A_0)\big)$. عندئذ $f(\tilde X) = C$ تقريبًا بالتأكيد؛ ومن ثمّ $f(\tilde X) \sim F$ بالضبط، و$f(\tilde X)$ مستقلة عن الشكل $\tilde X - f(\tilde X) = A_0 - f(A_0)$.

*البرهان.* $f(\tilde X) = f(A_0) + C - f(A_0) = C$. $\blacksquare$

إذن يمكن جمع أي قانون للانتشارات والأشكال مع أي قانون هدف $F$ دون تقريب. والحجة نفسها تضبّب البيانات المرتبطة: إذا كان لـ $(C_1, \dots, C_d)$ أي قانون مشترك (copula)، فإن الخصائص المطابَقة تحافظ عليه (`multivariate`)، وتحافظ استجابات الانحدار على $\mathbb{E}[f(\tilde Y) \mid x] = \beta_0 + x^\top \beta$ (`regression`).

## 4. تحويل الكمّيات ذو المعلمات الضبابية

لتكن $F(\cdot\,; \theta)$ عائلة معلمية دالتها الكمّية $Q(u; \theta)$، $\theta = (\theta_1, \dots, \theta_k)$، ولتكن $\tilde\Theta = (\tilde\Theta_1, \dots, \tilde\Theta_k)$ أعدادًا ضبابية (معلمات ضبابية) و$U \sim \mathcal U(0, 1)$. نعرّف $\tilde X = Q(U; \tilde\Theta)$ بمبدأ التوسيع لزاده،

$$
\mu_{\tilde X}(x) = \sup\Big\{ \min_j \mu_{\tilde\Theta_j}(\theta_j) \;:\; Q(U; \theta) = x \Big\}.
$$

نكتب $B_\alpha = \tilde\Theta_{1,\alpha} \times \dots \times \tilde\Theta_{k,\alpha}$ لصندوق مقاطع المعلمات.

**المبرهنة 4.** لنفترض أن $\theta \mapsto Q(u; \theta)$ متصلة لكل $u$.

1. *(عدد ضبابي.)* $\tilde X_\alpha = Q(U; B_\alpha) = \big[\min_{B_\alpha} Q(U; \cdot),\ \max_{B_\alpha} Q(U; \cdot)\big]$، فيكون $\tilde X$ عددًا ضبابيًا بمقاطع متداخلة.
2. *(الرؤوس.)* إذا كانت $Q(u; \cdot)$ رتيبة في كل إحداثي لكل $u$، فإن القيمتين الصغرى والعظمى تُبلغان عند رؤوس $B_\alpha$.
3. *(قوانين الأطراف الدقيقة.)* وإذا كان اتجاه الرتابة في كل إحداثي لا يعتمد على $u$، فثمة رأسان محددان $\theta_\alpha^L, \theta_\alpha^U$ بحيث $\tilde X_\alpha^L = Q(U; \theta_\alpha^L)$ و$\tilde X_\alpha^U = Q(U; \theta_\alpha^U)$. ومن ثمّ $\tilde X_\alpha^L \sim F(\cdot\,; \theta_\alpha^L)$ و$\tilde X_\alpha^U \sim F(\cdot\,; \theta_\alpha^U)$.
4. *(النواة.)* إذا كان لكل $\tilde\Theta_j$ نواة من نقطة واحدة $\theta_j^0$، فإن نواة $\tilde X$ هي $\{Q(U; \theta^0)\}$ و$Q(U; \theta^0) \sim F(\cdot\,; \theta^0)$.
5. *(التغطية.)* تحت 3، لكل $x$ و$\alpha$: $\ P(x \in \tilde X_\alpha) = F(x; \theta_\alpha^L) - F(x; \theta_\alpha^U)$.
6. *(متوسط الانتماء.)* تحت 3: $\ \mathbb{E}\,\mu_{\tilde X}(x) = \displaystyle\int_0^1 \big[F(x; \theta_\alpha^L) - F(x; \theta_\alpha^U)\big]\, d\alpha$.

*البرهان.*
(1) كل $B_\alpha$ متراصّ ومتصل و$Q(U; \cdot)$ متصلة، فالصورة فترة متراصّة. وبمبرهنة Nguyen [[Nguyen1978](references.md#nguyen1978)] تكون مقاطع صورة مبدأ التوسيع هي صور المقاطع، $[f(A)]_\alpha = f(A_\alpha)$، وهذا يتطلب بالضبط الاتصال وتراصّ المقاطع. والتداخل ينتج من $B_\beta \subset B_\alpha$ عندما $\beta > \alpha$.
(2) الدالة الرتيبة في كل إحداثي تبلغ قيمها القصوى على صندوق عند الرؤوس: ثبّت كل الإحداثيات عدا واحدًا وحرّكه إلى الطرف الذي يخفض (يرفع) القيمة، وكرّر لكل إحداثي.
(3) إذا كان الاتجاه في كل إحداثي هو نفسه لكل $u$، فإن رأس التصغير المختار في (2) لا يعتمد على $u$؛ نسمّيه $\theta_\alpha^L$. عندئذ $\tilde X_\alpha^L = Q(U; \theta_\alpha^L)$، وبتحويل الكمّيات $Q(U; \theta) \sim F(\cdot\,; \theta)$ لـ $\theta$ ثابتة. والأمر نفسه للعظمى.
(4) $B_1 = \{\theta^0\}$، إذن $\tilde X_1 = \{Q(U; \theta^0)\}$.
(5) بحسب (3)، $x \in \tilde X_\alpha$ إذا وفقط إذا $Q(U; \theta_\alpha^L) \le x \le Q(U; \theta_\alpha^U)$. ولـ $F$ متصلة، $Q(U; \theta) \le x$ إذا وفقط إذا $U \le F(x; \theta)$، فيكون الحدث $F(x; \theta_\alpha^U) \le U \le F(x; \theta_\alpha^L)$ واحتماله $F(x; \theta_\alpha^L) - F(x; \theta_\alpha^U)$.
(6) خذ التوقع في $\mu_{\tilde X}(x) = \int_0^1 \mathbf 1\{x \in \tilde X_\alpha\}\, d\alpha$ واستخدم Fubini مع (5). $\blacksquare$

**ملاحظات.**

- يتحقق الشرط 3 لمعلمات الموقع والقياس ولمعلمات الشكل التي ترتّب العائلة عشوائيًا (مثل معلمة الشكل `a` في غاما، أو `a` في بيتا مع تثبيت `b`). ويفشل لمعلمة شكل Weibull $c$: الدالة $Q(u; c) = (-\log(1-u))^{1/c}$ تتزايد في $c$ حين $u < 1 - 1/e$ وتتناقص فوق ذلك. عندئذ يبقى (1) و(2) صحيحين، فيبقى `search="vertices"` دقيقًا، لكن (3) و(5) و(6) لا تصح؛ وتكتشف `theory.extreme_parameters` ذلك وترفض.
- تقول العبارة (5) إن المجموعة العشوائية $\tilde X_\alpha$ "صندوق احتمال" (p-box): دالة تغطيتها هي الفجوة بين دالتي التوزيع القصويين. وتعطي العبارة (3) الاقتران $Q(U; \theta_\alpha^L) \le Q(U; \theta^0) \le Q(U; \theta_\alpha^U)$، أي $F(\theta_\alpha^L) \le_{st} F(\theta^0) \le_{st} F(\theta_\alpha^U)$.
- العبارات الست كلها مُختبرة عدديًا في `tests/test_extensions.py`؛ و(5) و(6) وقوانين الأطراف متاحة بوصفها `theory.coverage_probability` و`theory.expected_membership` و`theory.endpoint_distribution`.

## 5. الحساب

للعمليات المتصلة تكون مقاطع نتيجة مبدأ التوسيع هي صور المقاطع [[Nguyen1978](references.md#nguyen1978)]، لذا تُحسب $A + B$ و$A \cdot B$ و$A / B$ (مع $0 \notin \operatorname{supp} B$) و$f(A)$ لـ $f$ رتيبة متصلة مقطعًا بمقطع.

**القضية 5.** إذا كان $A$ و$B$ عددين من نوع LR لهما الأس الأيسر نفسه $p$ والأس الأيمن نفسه $q$، فإن $A + B$ عدد LR نواته $[m_1 + m_1',\ m_2 + m_2']$ وانتشاراه $l + l'$ و$r + r'$ وأسّاه $p, q$؛ و$cA$ لـ $c \ge 0$ عدد LR ضُربت كل معلمات موقعه وانتشاره في $c$.

*البرهان.* $(A + B)_\alpha^L = m_1 + m_1' - (l + l')(1-\alpha)^{1/p}$؛ وبالمثل للطرف الأعلى ولـ $cA$. $\blacksquare$

## 6. البوتستراب المعرفي

تنفّذ `epistemic_bootstrap` البوتستراب المعرفي القياسي والمعاكس (antithetic) لـ [[GrzegorzewskiRomaniuk2022](references.md#grzegorzewskiromaniuk2022)]: لكل مشاهدة ضبابية تُسحب $\alpha \sim \mathcal U(0,1)$، ثم نقطة بانتظام من مقطع $\alpha$؛ وتقرن النسخة المعاكسة كل سحبة $x$ بانعكاسها $A_\alpha^L + A_\alpha^U - x$ في المقطع نفسه. تُغذّي العيّنات الحادّة الناتجة أي مقدِّر أو اختبار كلاسيكي (`epistemic_estimate`، و`epistemic_test` [[GrzegorzewskiRomaniuk2024](references.md#grzegorzewskiromaniuk2024)]، و`fit_epistemic`)؛ ويقيس تشتت النتائج عبر تكرارات البوتستراب مدى اعتماد الاستنتاج على عدم الدقة.

## 7. الأعداد الضبابية ذات القيم الفترية

عدد IVFN هو زوج $(\tilde A^-, \tilde A^+)$ مع $\mu^- = h\,\mu_0 \le \mu^+$، حيث $\mu_0$ و$\mu^+$ عددان ضبابيان طبيعيان و$0 < h \le 1$. وبشكل مكافئ، لكل $\alpha \le h$ يكون مقطع $\alpha$ من $\tilde A^-$ (مقطع $\alpha/h$ من $\mu_0$) محتوًى في مقطع $\alpha$ من $\tilde A^+$.

**القضية 6 (التقليص).** ليكن لـ $\tilde A^+$ مقاطع ألفا $[L_\alpha, U_\alpha]$ ونواة $[c_L, c_U]$، ولتكن $\lambda \in (0, 1]$. نعرّف $\mu_0$ بالمقاطع

$$
\big[\,c_L - \lambda (c_L - L_s),\ c_U + \lambda (U_s - c_U)\,\big], \qquad s \in [0, 1].
$$

عندئذ $(h\,\mu_0, \mu^+)$ عدد IVFN لكل $h \in (0, 1]$.

*البرهان.* عند المستوى $\alpha \le h$ يكون المقطع الأدنى هو مقطع $s = \alpha/h \ge \alpha$ من $\mu_0$. وبما أن $L$ غير متناقصة، فإن $c_L - \lambda(c_L - L_{\alpha/h}) \ge L_{\alpha/h} \ge L_\alpha$، وبالتناظر على اليمين. $\blacksquare$

ومن ثمّ ترث `interval_valued` الضمان التوزيعي الدقيق للمولّد الذي ينتج الدوال العليا (القضايا 1–3)، وكل عيّنة تعيدها عدد IVFN صحيح.

**الحساب.** لعملية ثنائية رتيبة $\ast$ تُطبَّق بمبدأ التوسيع على كل دالة، يكون ارتفاع الدالة الدنيا لـ $\tilde A \ast \tilde B$ هو $\min(h_A, h_B)$، ومقاطع ألفا لها ($\alpha \le \min(h_A, h_B)$) هي صور مقاطع ألفا لـ $\tilde A^-$ و$\tilde B^-$. وبما أن حساب الفترات يحافظ على احتواء المقاطع، فالنتيجة عدد IVFN مجددًا.

**المقياس.** إذا كان $d$ مقياسًا على الأعداد الضبابية، فإن

$$
D(\tilde A, \tilde B) = \Big[w\, d(\tilde A^+, \tilde B^+)^p + (1 - w)\, d(\tilde A^-, \tilde B^-)^p\Big]^{1/p} + (1 - w)\,\lvert h_A - h_B\rvert
$$

شبه مقياس على أعداد IVFN (متباينة Minkowski)، ومقياس حين $0 < w < 1$. في هذه الصيغة تُقارن الدوال الدنيا عند الارتفاع المشترك.

## 8. الأعداد الضبابية الحدسية

للعدد الحدسي انتماء $\mu_A = w\,\mu_0$ وعدم انتماء $\nu_A = 1 - (1-u)\,\mu_1$ مع $\mu_0, \mu_1$ طبيعيتين، $0 < w \le 1$، $0 \le u < 1$ و$w + u \le 1$.

**القضية 7.** إذا وقع كل مقطع من $\mu_0$ داخل مقطع $\mu_1$ عند المستوى نفسه، فإن $\mu_A + \nu_A \le 1$.

*البرهان.* احتواء المقاطع يعطي $\mu_0 \le \mu_1$ نقطيًا. ومن ثمّ $\mu_A + \nu_A = 1 + w\,\mu_0 - (1-u)\,\mu_1 \le 1 + (w - 1 + u)\,\mu_1 \le 1$، لأن $w + u \le 1$. $\blacksquare$

يوسّع المولّد `intuitionistic` كل انتشار لـ $\mu_0$ بعامل $1 + h \ge 1$ حول النواة نفسها، وهذا يحافظ على احتواء المقاطع، فكل عيّنة يعيدها عدد حدسي صحيح، ويبقى ضمان المولّد الأساسي صحيحًا لـ $\mu_0$. ومع $u = 0$ يكون $[\mu_A, 1 - \nu_A]$ عدد IVFN بمعنى القسم 7 [[DeschrijverKerre2003](references.md#deschrijverkerre2003)].

## 9. المراجع

انظر [المراجع](references.md).
