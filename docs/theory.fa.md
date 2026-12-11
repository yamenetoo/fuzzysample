# نظریهٔ پشتوانهٔ fuzzysample

این یادداشت نتایجی را که مولدها بر آن‌ها تکیه دارند بیان و اثبات می‌کند. نمادگذاری: عدد فازی $A$ برش‌های آلفای تودرتو و فشردهٔ $A_\alpha = [A_\alpha^L, A_\alpha^U]$، $\alpha \in [0, 1]$، دارد و تابع عضویت آن

$$
\mu_A(x) = \int_0^1 \mathbf{1}\{x \in A_\alpha\}\, d\alpha .
$$

است.

## ۱. اعداد LR با شکل‌های توانی

یک عدد `LRSample` هستهٔ $[m_1, m_2]$، پهناهای $l, r \ge 0$، نماهای شکل $p, q > 0$ و برش‌های

$$
A_\alpha^L = m_1 - l\,(1-\alpha)^{1/p}, \qquad A_\alpha^U = m_2 + r\,(1-\alpha)^{1/q}
$$

دارد.

**گزارهٔ ۱ (فرم‌های بسته).** با $e_1(p) = \dfrac{p}{p+1}$ و $e_2(p) = \dfrac{p}{p+2}$:

- مساحت: $\displaystyle\int \mu_A = (m_2 - m_1) + l\,e_1(p) + r\,e_1(q)$؛
- مقدار مورد انتظار: $\displaystyle \mathrm{EV}(A) = \int_0^1 \frac{A_\alpha^L + A_\alpha^U}{2}\, d\alpha = \frac{m_1 + m_2}{2} + \frac{r\,e_1(q) - l\,e_1(p)}{2}$؛
- گشتاور اول: $\displaystyle\int x\,\mu_A(x)\,dx = \tfrac12\left[m_2^2 + 2 m_2 r\, e_1(q) + r^2 e_2(q) - m_1^2 + 2 m_1 l\, e_1(p) - l^2 e_2(p)\right]$،

و مرکز ثقل نسبت دو کمیت آخر است.

*برهان.* $\int_0^1 (1-\alpha)^{k/p}\, d\alpha = p/(p+k)$. مساحت برابر $\int_0^1 (A_\alpha^U - A_\alpha^L)\, d\alpha$ است و طبق قضیهٔ Fubini

$$
\int x\,\mu_A(x)\,dx = \int_0^1 \int_{A_\alpha^L}^{A_\alpha^U} x\,dx\,d\alpha = \frac12 \int_0^1 \left[(A_\alpha^U)^2 - (A_\alpha^L)^2\right] d\alpha .
$$

با بسط مربع‌ها فرمول به دست می‌آید. $\blacksquare$

در `AlphaCutSample` برش‌ها میان سطوح خطی‌اند، پس همین انتگرال‌ها قطعه‌به‌قطعه دقیق محاسبه می‌شوند (قاعدهٔ Simpson برای انتگرال‌دهٔ درجهٔ دوم دقیق است).

## ۲. مولد معرفتی

$X \sim F$ به‌صورت یک عدد LR با مرکز هستهٔ $c = X + \varepsilon$ و عرض هستهٔ $w$ مشاهده می‌شود.

**گزارهٔ ۲ (مبدأ همیشه ممکن است).** با انتخاب

$$
l = l_0 + \max(0,\ \varepsilon - w/2), \qquad r = r_0 + \max(0,\ -\varepsilon - w/2), \qquad l_0, r_0 \ge 0,
$$

برای هر تحقق $X \in \operatorname{supp}(\tilde X)$ برقرار است.

*برهان.* اگر $\varepsilon \ge w/2$، آنگاه $X$ در سمت چپ هسته است و $c - w/2 - l = X + \varepsilon - w/2 - l_0 - (\varepsilon - w/2) = X - l_0 \le X$. حالت $\varepsilon \le -w/2$ متقارن است و برای $\lvert\varepsilon\rvert < w/2$، $X$ درون هسته است. $\blacksquare$

## ۳. منطبق‌سازی یک مشخصه

$f$ را *هم‌وردای انتقال* می‌نامیم اگر برای هر $t$ حقیقی $f(A + t) = f(A) + t$. مرکز ثقل، مقدار مورد انتظار، نقطهٔ میانی هسته و نقطهٔ میانی تکیه‌گاه چنین‌اند؛ مساحت، عرض و ابهام چنین نیستند.

**گزارهٔ ۳.** فرض کنید $A_0$ یک عدد فازی تصادفی («شکل») و $C \sim F$ مستقل از $A_0$ باشد. برای $f$ هم‌وردا قرار دهید $\tilde X = A_0 + \big(C - f(A_0)\big)$. آنگاه تقریباً به‌طور حتم $f(\tilde X) = C$؛ پس $f(\tilde X) \sim F$ به‌طور دقیق، و $f(\tilde X)$ از شکل $\tilde X - f(\tilde X) = A_0 - f(A_0)$ مستقل است.

*برهان.* $f(\tilde X) = f(A_0) + C - f(A_0) = C$. $\blacksquare$

بنابراین هر قانون پهناها و شکل‌ها را می‌توان بدون تقریب با هر قانون هدف $F$ ترکیب کرد. همین استدلال داده‌های وابسته را فازی می‌کند: اگر $(C_1, \dots, C_d)$ هر قانون توأمی (مفصل) داشته باشد، مشخصه‌های منطبق آن را حفظ می‌کنند (`multivariate`)، و پاسخ‌های رگرسیون $\mathbb{E}[f(\tilde Y) \mid x] = \beta_0 + x^\top \beta$ را حفظ می‌کنند (`regression`).

## ۴. تبدیل چندکی با پارامترهای فازی

فرض کنید $F(\cdot\,; \theta)$ یک خانوادهٔ پارامتری با تابع چندک $Q(u; \theta)$، $\theta = (\theta_1, \dots, \theta_k)$ باشد، $\tilde\Theta = (\tilde\Theta_1, \dots, \tilde\Theta_k)$ اعداد فازی (پارامترهای فازی) و $U \sim \mathcal U(0, 1)$. $\tilde X = Q(U; \tilde\Theta)$ را با اصل گسترش زاده تعریف می‌کنیم:

$$
\mu_{\tilde X}(x) = \sup\Big\{ \min_j \mu_{\tilde\Theta_j}(\theta_j) \;:\; Q(U; \theta) = x \Big\}.
$$

$B_\alpha = \tilde\Theta_{1,\alpha} \times \dots \times \tilde\Theta_{k,\alpha}$ را برای جعبهٔ برش‌های پارامترها می‌نویسیم.

**قضیهٔ ۴.** فرض کنید $\theta \mapsto Q(u; \theta)$ برای هر $u$ پیوسته باشد.

1. *(عدد فازی.)* $\tilde X_\alpha = Q(U; B_\alpha) = \big[\min_{B_\alpha} Q(U; \cdot),\ \max_{B_\alpha} Q(U; \cdot)\big]$، پس $\tilde X$ یک عدد فازی با برش‌های تودرتو است.
2. *(رأس‌ها.)* اگر $Q(u; \cdot)$ برای هر $u$ در هر مختص یکنوا باشد، کمینه و بیشینه در رأس‌های $B_\alpha$ رخ می‌دهند.
3. *(قوانین دقیق دو سر.)* اگر افزون بر این جهت یکنوایی در هر مختص به $u$ وابسته نباشد، رأس‌های قطعی $\theta_\alpha^L, \theta_\alpha^U$ وجود دارند که $\tilde X_\alpha^L = Q(U; \theta_\alpha^L)$ و $\tilde X_\alpha^U = Q(U; \theta_\alpha^U)$. بنابراین $\tilde X_\alpha^L \sim F(\cdot\,; \theta_\alpha^L)$ و $\tilde X_\alpha^U \sim F(\cdot\,; \theta_\alpha^U)$.
4. *(هسته.)* اگر هر $\tilde\Theta_j$ هسته‌ای تک‌نقطه‌ای $\theta_j^0$ داشته باشد، هستهٔ $\tilde X$ برابر $\{Q(U; \theta^0)\}$ است و $Q(U; \theta^0) \sim F(\cdot\,; \theta^0)$.
5. *(پوشش.)* تحت ۳، برای هر $x$ و $\alpha$: $\ P(x \in \tilde X_\alpha) = F(x; \theta_\alpha^L) - F(x; \theta_\alpha^U)$.
6. *(میانگین عضویت.)* تحت ۳: $\ \mathbb{E}\,\mu_{\tilde X}(x) = \displaystyle\int_0^1 \big[F(x; \theta_\alpha^L) - F(x; \theta_\alpha^U)\big]\, d\alpha$.

*برهان.*
(۱) هر $B_\alpha$ فشرده و همبند است و $Q(U; \cdot)$ پیوسته است، پس تصویر یک بازهٔ فشرده است. طبق قضیهٔ Nguyen [[Nguyen1978](references.md#nguyen1978)] برش‌های تصویر اصل گسترش همان تصاویر برش‌ها هستند، $[f(A)]_\alpha = f(A_\alpha)$، که دقیقاً به پیوستگی و فشردگی برش‌ها نیاز دارد. تودرتویی از $B_\beta \subset B_\alpha$ برای $\beta > \alpha$ نتیجه می‌شود.
(۲) تابعی که در هر مختص یکنواست، اکسترمم‌های خود روی یک جعبه را در رأس‌ها می‌گیرد: همهٔ مختص‌ها جز یکی را ثابت کنید و آن یکی را به سری ببرید که مقدار را کاهش (افزایش) می‌دهد؛ برای هر مختص تکرار کنید.
(۳) اگر جهت هر مختص برای همهٔ $u$ یکسان باشد، رأس کمینه‌ساز انتخاب‌شده در (۲) به $u$ وابسته نیست؛ آن را $\theta_\alpha^L$ بنامید. آنگاه $\tilde X_\alpha^L = Q(U; \theta_\alpha^L)$ و طبق تبدیل چندکی، برای $\theta$ ثابت $Q(U; \theta) \sim F(\cdot\,; \theta)$. همین برای بیشینه برقرار است.
(۴) $B_1 = \{\theta^0\}$، پس $\tilde X_1 = \{Q(U; \theta^0)\}$.
(۵) طبق (۳)، $x \in \tilde X_\alpha$ اگر و تنها اگر $Q(U; \theta_\alpha^L) \le x \le Q(U; \theta_\alpha^U)$. برای $F$ پیوسته، $Q(U; \theta) \le x$ اگر و تنها اگر $U \le F(x; \theta)$، پس پیشامد برابر $F(x; \theta_\alpha^U) \le U \le F(x; \theta_\alpha^L)$ با احتمال $F(x; \theta_\alpha^L) - F(x; \theta_\alpha^U)$ است.
(۶) از $\mu_{\tilde X}(x) = \int_0^1 \mathbf 1\{x \in \tilde X_\alpha\}\, d\alpha$ امید بگیرید و Fubini را با (۵) به کار ببرید. $\blacksquare$

**نکته‌ها.**

- شرط ۳ برای پارامترهای مکان و مقیاس و برای پارامترهای شکلی که خانواده را به‌طور تصادفی مرتب می‌کنند (مانند پارامتر شکل `a` در گاما، یا `a` در بتا با `b` ثابت) برقرار است. برای پارامتر شکل Weibull یعنی $c$ برقرار نیست: $Q(u; c) = (-\log(1-u))^{1/c}$ برای $u < 1 - 1/e$ در $c$ صعودی و بالاتر از آن نزولی است. در این حالت (۱) و (۲) همچنان برقرارند، پس `search="vertices"` همچنان دقیق است، اما (۳)، (۵) و (۶) برقرار نیستند؛ `theory.extreme_parameters` این را تشخیص می‌دهد و نمی‌پذیرد.
- گزارهٔ (۵) می‌گوید مجموعهٔ تصادفی $\tilde X_\alpha$ یک «جعبهٔ احتمال» (p-box) است: تابع پوشش آن فاصلهٔ میان دو تابع توزیع فرین است. گزارهٔ (۳) جفت‌سازی $Q(U; \theta_\alpha^L) \le Q(U; \theta^0) \le Q(U; \theta_\alpha^U)$ را می‌دهد، یعنی $F(\theta_\alpha^L) \le_{st} F(\theta^0) \le_{st} F(\theta_\alpha^U)$.
- هر شش گزاره به‌طور عددی در `tests/test_extensions.py` بررسی شده‌اند؛ (۵)، (۶) و قوانین دو سر به‌صورت `theory.coverage_probability`، `theory.expected_membership` و `theory.endpoint_distribution` در دسترس‌اند.

## ۵. حساب

برای عملیات پیوسته، برش‌های نتیجهٔ اصل گسترش همان تصاویر برش‌ها هستند [[Nguyen1978](references.md#nguyen1978)]، پس $A + B$، $A \cdot B$، $A / B$ (با $0 \notin \operatorname{supp} B$) و $f(A)$ برای $f$ یکنوا و پیوسته برش‌به‌برش محاسبه می‌شوند.

**گزارهٔ ۵.** اگر $A$ و $B$ اعداد LR با نمای چپ یکسان $p$ و نمای راست یکسان $q$ باشند، آنگاه $A + B$ یک عدد LR با هستهٔ $[m_1 + m_1',\ m_2 + m_2']$، پهناهای $l + l'$ و $r + r'$ و نماهای $p, q$ است؛ و $cA$ برای $c \ge 0$ یک عدد LR است که همهٔ پارامترهای مکان و پهنایش در $c$ ضرب شده‌اند.

*برهان.* $(A + B)_\alpha^L = m_1 + m_1' - (l + l')(1-\alpha)^{1/p}$؛ به همین ترتیب برای سر بالایی و برای $cA$. $\blacksquare$

## ۶. بوت‌استرپ معرفتی

`epistemic_bootstrap` بوت‌استرپ معرفتی استاندارد و متضاد (antithetic) [[GrzegorzewskiRomaniuk2022](references.md#grzegorzewskiromaniuk2022)] را پیاده می‌کند: برای هر مشاهدهٔ فازی $\alpha \sim \mathcal U(0,1)$ و سپس یک نقطه به‌طور یکنواخت از برش $\alpha$ کشیده می‌شود؛ نسخهٔ متضاد هر کشش $x$ را با قرینه‌اش $A_\alpha^L + A_\alpha^U - x$ در همان برش جفت می‌کند. نمونه‌های قطعی حاصل به هر برآوردگر یا آزمون کلاسیکی داده می‌شوند (`epistemic_estimate`، `epistemic_test` [[GrzegorzewskiRomaniuk2024](references.md#grzegorzewskiromaniuk2024)] و `fit_epistemic`)؛ پراکندگی نتایج میان تکرارهای بوت‌استرپ نشان می‌دهد نتیجه‌گیری تا چه حد به نادقیقی وابسته است.

## ۷. اعداد فازی بازه‌ای

یک IVFN زوجی $(\tilde A^-, \tilde A^+)$ با $\mu^- = h\,\mu_0 \le \mu^+$ است که در آن $\mu_0$ و $\mu^+$ اعداد فازی نرمال‌اند و $0 < h \le 1$. به‌طور هم‌ارز، برای هر $\alpha \le h$ برش $\alpha$ از $\tilde A^-$ (برش $\alpha/h$ از $\mu_0$) درون برش $\alpha$ از $\tilde A^+$ قرار دارد.

**گزارهٔ ۶ (جمع‌کردن).** فرض کنید $\tilde A^+$ برش‌های آلفای $[L_\alpha, U_\alpha]$ و هستهٔ $[c_L, c_U]$ داشته باشد و $\lambda \in (0, 1]$. $\mu_0$ را با برش‌های

$$
\big[\,c_L - \lambda (c_L - L_s),\ c_U + \lambda (U_s - c_U)\,\big], \qquad s \in [0, 1]
$$

تعریف کنید. آنگاه $(h\,\mu_0, \mu^+)$ برای هر $h \in (0, 1]$ یک IVFN است.

*برهان.* در سطح $\alpha \le h$ برش پایینی همان برش $s = \alpha/h \ge \alpha$ از $\mu_0$ است. چون $L$ نانزولی است، $c_L - \lambda(c_L - L_{\alpha/h}) \ge L_{\alpha/h} \ge L_\alpha$، و در سمت راست به‌طور متقارن. $\blacksquare$

بنابراین `interval_valued` تضمین توزیعی دقیق مولدی را که توابع بالایی را می‌سازد (گزاره‌های ۱–۳) به ارث می‌برد و هر نمونه‌ای که برمی‌گرداند یک IVFN معتبر است.

**حساب.** برای یک عمل دوتایی یکنوای $\ast$ که با اصل گسترش روی هر تابع اعمال می‌شود، تابع پایینی $\tilde A \ast \tilde B$ ارتفاع $\min(h_A, h_B)$ دارد و برش‌های آلفای آن ($\alpha \le \min(h_A, h_B)$) تصاویر برش‌های آلفای $\tilde A^-$ و $\tilde B^-$ هستند. چون حساب بازه‌ای شمول برش‌ها را حفظ می‌کند، نتیجه دوباره یک IVFN است.

**متریک.** اگر $d$ یک متریک روی اعداد فازی باشد، آنگاه

$$
D(\tilde A, \tilde B) = \Big[w\, d(\tilde A^+, \tilde B^+)^p + (1 - w)\, d(\tilde A^-, \tilde B^-)^p\Big]^{1/p} + (1 - w)\,\lvert h_A - h_B\rvert
$$

یک شبه‌متریک روی IVFNهاست (نابرابری Minkowski) و وقتی $0 < w < 1$ یک متریک است. در این فرمول توابع پایینی در ارتفاع مشترک مقایسه می‌شوند.

## ۸. اعداد فازی شهودی

یک IFN عضویت $\mu_A = w\,\mu_0$ و عدم عضویت $\nu_A = 1 - (1-u)\,\mu_1$ دارد که در آن $\mu_0, \mu_1$ نرمال‌اند، $0 < w \le 1$، $0 \le u < 1$ و $w + u \le 1$.

**گزارهٔ ۷.** اگر هر برش $\mu_0$ درون برش $\mu_1$ در همان سطح باشد، آنگاه $\mu_A + \nu_A \le 1$.

*برهان.* شمول برش‌ها نتیجه می‌دهد $\mu_0 \le \mu_1$ به‌طور نقطه‌ای. پس $\mu_A + \nu_A = 1 + w\,\mu_0 - (1-u)\,\mu_1 \le 1 + (w - 1 + u)\,\mu_1 \le 1$، زیرا $w + u \le 1$. $\blacksquare$

مولد `intuitionistic` هر پهنای $\mu_0$ را با ضریب $1 + h \ge 1$ پیرامون همان هسته گسترش می‌دهد که شمول برش‌ها را حفظ می‌کند؛ پس هر نمونه‌ای که برمی‌گرداند یک IFN معتبر است و تضمین مولد زیربنایی برای $\mu_0$ برقرار می‌ماند. با $u = 0$، $[\mu_A, 1 - \nu_A]$ یک IVFN به معنای بخش ۷ است [[DeschrijverKerre2003](references.md#deschrijverkerre2003)].

## ۹. منابع

به [منابع](references.md) مراجعه کنید.
