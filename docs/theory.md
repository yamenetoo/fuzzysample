# Theory behind fuzzysample

This note states and proves the results the generators rely on. Notation: a fuzzy number $A$ has nested, compact $\alpha$-cuts $A_\alpha = [A_\alpha^L, A_\alpha^U]$, $\alpha \in [0, 1]$, and its membership function is

$$
\mu_A(x) = \int_0^1 \mathbf{1}\{x \in A_\alpha\}\, d\alpha .
$$

## 1. LR numbers with power shapes

An `LRSample` number has core $[m_1, m_2]$, spreads $l, r \ge 0$, shape exponents $p, q > 0$ and cuts

$$
A_\alpha^L = m_1 - l\,(1-\alpha)^{1/p}, \qquad A_\alpha^U = m_2 + r\,(1-\alpha)^{1/q}.
$$

**Proposition 1 (closed forms).** With $e_1(p) = \dfrac{p}{p+1}$ and $e_2(p) = \dfrac{p}{p+2}$:

- area: $\displaystyle\int \mu_A = (m_2 - m_1) + l\,e_1(p) + r\,e_1(q)$;
- expected value: $\displaystyle \mathrm{EV}(A) = \int_0^1 \frac{A_\alpha^L + A_\alpha^U}{2}\, d\alpha = \frac{m_1 + m_2}{2} + \frac{r\,e_1(q) - l\,e_1(p)}{2}$;
- first moment: $\displaystyle\int x\,\mu_A(x)\,dx = \tfrac12\left[m_2^2 + 2 m_2 r\, e_1(q) + r^2 e_2(q) - m_1^2 + 2 m_1 l\, e_1(p) - l^2 e_2(p)\right]$,

and the centroid is the ratio of the last two.

*Proof.* $\int_0^1 (1-\alpha)^{k/p}\, d\alpha = p/(p+k)$. The area is $\int_0^1 (A_\alpha^U - A_\alpha^L)\, d\alpha$ and, by Fubini,

$$
\int x\,\mu_A(x)\,dx = \int_0^1 \int_{A_\alpha^L}^{A_\alpha^U} x\,dx\,d\alpha = \frac12 \int_0^1 \left[(A_\alpha^U)^2 - (A_\alpha^L)^2\right] d\alpha .
$$

Expanding the squares gives the formula. $\blacksquare$

For an `AlphaCutSample` the cuts are linear between levels, so the same integrals are evaluated exactly segment by segment (Simpson's rule is exact for the quadratic integrand).

## 2. Epistemic generator

$X \sim F$ is observed as an LR number with core centre $c = X + \varepsilon$ and core width $w$.

**Proposition 2 (the origin is always plausible).** Taking

$$
l = l_0 + \max(0,\ \varepsilon - w/2), \qquad r = r_0 + \max(0,\ -\varepsilon - w/2), \qquad l_0, r_0 \ge 0,
$$

gives $X \in \operatorname{supp}(\tilde X)$ for every realisation.

*Proof.* If $\varepsilon \ge w/2$, $X$ lies left of the core and $c - w/2 - l = X + \varepsilon - w/2 - l_0 - (\varepsilon - w/2) = X - l_0 \le X$. The case $\varepsilon \le -w/2$ is symmetric, and for $\lvert\varepsilon\rvert < w/2$, $X$ is in the core. $\blacksquare$

## 3. Matching a characteristic

Call $f$ *translation-equivariant* if $f(A + t) = f(A) + t$ for all real $t$. The centroid, expected value, core midpoint and support midpoint are; area, width and ambiguity are not.

**Proposition 3.** Let $A_0$ be a random fuzzy number (the "shape") and $C \sim F$ independent of $A_0$. For equivariant $f$ put $\tilde X = A_0 + \big(C - f(A_0)\big)$. Then $f(\tilde X) = C$ almost surely; hence $f(\tilde X) \sim F$ exactly, and $f(\tilde X)$ is independent of the shape $\tilde X - f(\tilde X) = A_0 - f(A_0)$.

*Proof.* $f(\tilde X) = f(A_0) + C - f(A_0) = C$. $\blacksquare$

So any law of spreads and shapes can be combined with any target law $F$, without approximation. The same argument fuzzifies dependent data: if $(C_1, \dots, C_d)$ has any joint law (copula), the matched characteristics keep it (`multivariate`), and regression responses keep $\mathbb{E}[f(\tilde Y) \mid x] = \beta_0 + x^\top \beta$ (`regression`).

## 4. The fuzzy-parameter quantile transform

Let $F(\cdot\,; \theta)$ be a parametric family with quantile function $Q(u; \theta)$, $\theta = (\theta_1, \dots, \theta_k)$, let $\tilde\Theta = (\tilde\Theta_1, \dots, \tilde\Theta_k)$ be fuzzy numbers (fuzzy parameters) and $U \sim \mathcal U(0, 1)$. Define $\tilde X = Q(U; \tilde\Theta)$ by Zadeh's extension principle,

$$
\mu_{\tilde X}(x) = \sup\Big\{ \min_j \mu_{\tilde\Theta_j}(\theta_j) \;:\; Q(U; \theta) = x \Big\}.
$$

Write $B_\alpha = \tilde\Theta_{1,\alpha} \times \dots \times \tilde\Theta_{k,\alpha}$ for the box of parameter cuts.

**Theorem 4.** Assume $\theta \mapsto Q(u; \theta)$ is continuous for every $u$.

1. *(Fuzzy number.)* $\tilde X_\alpha = Q(U; B_\alpha) = \big[\min_{B_\alpha} Q(U; \cdot),\ \max_{B_\alpha} Q(U; \cdot)\big]$, so $\tilde X$ is a fuzzy number with nested cuts.
2. *(Corners.)* If $Q(u; \cdot)$ is monotone in each coordinate for every $u$, the minimum and maximum are attained at corners of $B_\alpha$.
3. *(Exact endpoint laws.)* If moreover the direction of monotonicity in each coordinate does not depend on $u$, there are deterministic corners $\theta_\alpha^L, \theta_\alpha^U$ with $\tilde X_\alpha^L = Q(U; \theta_\alpha^L)$ and $\tilde X_\alpha^U = Q(U; \theta_\alpha^U)$. Hence $\tilde X_\alpha^L \sim F(\cdot\,; \theta_\alpha^L)$ and $\tilde X_\alpha^U \sim F(\cdot\,; \theta_\alpha^U)$.
4. *(Core.)* If every $\tilde\Theta_j$ has a one-point core $\theta_j^0$, the core of $\tilde X$ is $\{Q(U; \theta^0)\}$ and $Q(U; \theta^0) \sim F(\cdot\,; \theta^0)$.
5. *(Coverage.)* Under 3, for every $x$ and $\alpha$: $\ P(x \in \tilde X_\alpha) = F(x; \theta_\alpha^L) - F(x; \theta_\alpha^U)$.
6. *(Mean membership.)* Under 3: $\ \mathbb{E}\,\mu_{\tilde X}(x) = \displaystyle\int_0^1 \big[F(x; \theta_\alpha^L) - F(x; \theta_\alpha^U)\big]\, d\alpha$.

*Proof.*
(1) Each $B_\alpha$ is compact and connected and $Q(U; \cdot)$ is continuous, so the image is a compact interval. By Nguyen's theorem [[Nguyen1978](references.md#nguyen1978)] the cuts of the extension-principle image are the images of the cuts, $[f(A)]_\alpha = f(A_\alpha)$, which needs exactly continuity and compact cuts. Nestedness follows from $B_\beta \subset B_\alpha$ for $\beta > \alpha$.
(2) A function monotone in each coordinate attains its extremes on a box at corners: fix all coordinates but one and move it to the end that lowers (raises) the value; repeat for each coordinate.
(3) If the direction for each coordinate is the same for all $u$, the minimising corner chosen in (2) does not depend on $u$; call it $\theta_\alpha^L$. Then $\tilde X_\alpha^L = Q(U; \theta_\alpha^L)$ and, by the quantile transform, $Q(U; \theta) \sim F(\cdot\,; \theta)$ for fixed $\theta$. The same holds for the maximum.
(4) $B_1 = \{\theta^0\}$, so $\tilde X_1 = \{Q(U; \theta^0)\}$.
(5) By (3), $x \in \tilde X_\alpha$ iff $Q(U; \theta_\alpha^L) \le x \le Q(U; \theta_\alpha^U)$. For continuous $F$, $Q(U; \theta) \le x$ iff $U \le F(x; \theta)$, so the event is $F(x; \theta_\alpha^U) \le U \le F(x; \theta_\alpha^L)$, of probability $F(x; \theta_\alpha^L) - F(x; \theta_\alpha^U)$.
(6) Take expectations in $\mu_{\tilde X}(x) = \int_0^1 \mathbf 1\{x \in \tilde X_\alpha\}\, d\alpha$ and use Fubini with (5). $\blacksquare$

**Remarks.**

- Condition 3 holds for location and scale parameters and for shape parameters that order the family stochastically (e.g. the gamma shape `a`, or beta `a` with `b` fixed). It fails for the Weibull shape $c$: $Q(u; c) = (-\log(1-u))^{1/c}$ increases in $c$ for $u < 1 - 1/e$ and decreases above it. Then (1) and (2) still hold, so `search="vertices"` is still exact, but (3), (5) and (6) do not; `theory.extreme_parameters` detects this and refuses.
- Statement (5) says the random set $\tilde X_\alpha$ is a "p-box" sandwich: its coverage function is the gap between the two extreme distribution functions. Statement (3) gives the coupling $Q(U; \theta_\alpha^L) \le Q(U; \theta^0) \le Q(U; \theta_\alpha^U)$, i.e. $F(\theta_\alpha^L) \le_{st} F(\theta^0) \le_{st} F(\theta_\alpha^U)$.
- All six statements are checked numerically in `tests/test_extensions.py`; (5), (6) and the endpoint laws are available as `theory.coverage_probability`, `theory.expected_membership` and `theory.endpoint_distribution`.

## 5. Arithmetic

For continuous operations the cuts of the extension-principle result are the images of the cuts [[Nguyen1978](references.md#nguyen1978)], so $A + B$, $A \cdot B$, $A / B$ (with $0 \notin \operatorname{supp} B$) and $f(A)$ for monotone continuous $f$ are computed cut by cut.

**Proposition 5.** If $A$ and $B$ are LR numbers with the same left exponent $p$ and the same right exponent $q$, then $A + B$ is LR with core $[m_1 + m_1',\ m_2 + m_2']$, spreads $l + l'$, $r + r'$ and exponents $p, q$; and $cA$ for $c \ge 0$ is LR with all location and spread parameters multiplied by $c$.

*Proof.* $(A + B)_\alpha^L = m_1 + m_1' - (l + l')(1-\alpha)^{1/p}$; similarly for the upper end and for $cA$. $\blacksquare$

## 6. Epistemic bootstrap

`epistemic_bootstrap` implements the standard and antithetic epistemic bootstrap of [[GrzegorzewskiRomaniuk2022](references.md#grzegorzewskiromaniuk2022)]: for each fuzzy observation draw $\alpha \sim \mathcal U(0,1)$, then a point uniformly in the $\alpha$-cut; the antithetic version pairs each draw $x$ with its mirror $A_\alpha^L + A_\alpha^U - x$ in the same cut. The resulting crisp samples feed any classical estimator or test (`epistemic_estimate`, `epistemic_test` [[GrzegorzewskiRomaniuk2024](references.md#grzegorzewskiromaniuk2024)], and `fit_epistemic`); the spread of the results over bootstrap replicates measures how much the conclusion depends on the imprecision.

## 7. Interval-valued fuzzy numbers

An IVFN is a pair $(\tilde A^-, \tilde A^+)$ with $\mu^- = h\,\mu_0 \le \mu^+$, where $\mu_0$ and $\mu^+$ are normal fuzzy numbers and $0 < h \le 1$. Equivalently, for every $\alpha \le h$ the $\alpha$-cut of $\tilde A^-$ (the $\alpha/h$-cut of $\mu_0$) is contained in the $\alpha$-cut of $\tilde A^+$.

**Proposition 6 (shrinking).** Let $\tilde A^+$ have $\alpha$-cuts $[L_\alpha, U_\alpha]$ and core $[c_L, c_U]$, and let $\lambda \in (0, 1]$. Define $\mu_0$ by the cuts

$$
\big[\,c_L - \lambda (c_L - L_s),\ c_U + \lambda (U_s - c_U)\,\big], \qquad s \in [0, 1].
$$

Then $(h\,\mu_0, \mu^+)$ is an IVFN for every $h \in (0, 1]$.

*Proof.* At level $\alpha \le h$ the lower cut is the $s = \alpha/h \ge \alpha$ cut of $\mu_0$. Since $L$ is non-decreasing, $c_L - \lambda(c_L - L_{\alpha/h}) \ge L_{\alpha/h} \ge L_\alpha$, and symmetrically on the right. $\blacksquare$

Hence `interval_valued` inherits the exact distributional guarantee of the generator that produces the upper functions (Propositions 1–3), and every sample it returns is a valid IVFN.

**Arithmetic.** For a monotone binary operation $\ast$ applied by the extension principle to each function, the lower function of $\tilde A \ast \tilde B$ has height $\min(h_A, h_B)$, and its $\alpha$-cuts ($\alpha \le \min(h_A, h_B)$) are the images of the $\alpha$-cuts of $\tilde A^-$ and $\tilde B^-$. Since $\alpha$-cut inclusion is preserved by interval arithmetic, the result is again an IVFN.

**Metric.** If $d$ is a metric on fuzzy numbers, then

$$
D(\tilde A, \tilde B) = \Big[w\, d(\tilde A^+, \tilde B^+)^p + (1 - w)\, d(\tilde A^-, \tilde B^-)^p\Big]^{1/p} + (1 - w)\,\lvert h_A - h_B\rvert
$$

is a pseudo-metric on IVFNs (Minkowski's inequality), and a metric when $0 < w < 1$. In this formula the lower functions are compared at the common height.

## 8. Intuitionistic fuzzy numbers

An IFN has membership $\mu_A = w\,\mu_0$ and non-membership $\nu_A = 1 - (1-u)\,\mu_1$ with $\mu_0, \mu_1$ normal, $0 < w \le 1$, $0 \le u < 1$ and $w + u \le 1$.

**Proposition 7.** If every cut of $\mu_0$ lies inside the cut of $\mu_1$ at the same level, then $\mu_A + \nu_A \le 1$.

*Proof.* Cut inclusion gives $\mu_0 \le \mu_1$ pointwise. Hence $\mu_A + \nu_A = 1 + w\,\mu_0 - (1-u)\,\mu_1 \le 1 + (w - 1 + u)\,\mu_1 \le 1$, because $w + u \le 1$. $\blacksquare$

The generator `intuitionistic` widens each spread of $\mu_0$ by a factor $1 + h \ge 1$ around the same core, which preserves cut inclusion, so every sample it returns is a valid IFN and the guarantee of the underlying generator holds for $\mu_0$. With $u = 0$, $[\mu_A, 1 - \nu_A]$ is an IVFN in the sense of Section 7 [[DeschrijverKerre2003](references.md#deschrijverkerre2003)].

## 9. References

See [References](references.md).
