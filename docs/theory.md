# Theory behind fuzzysample

This note states and proves the results the generators rely on. Notation: a
fuzzy number A has nested, compact alpha-cuts A_α = [A_α^L, A_α^U], α ∈ [0, 1];
its membership function is μ_A(x) = ∫₀¹ 1{x ∈ A_α} dα.

## 1. LR numbers with power shapes

An `LRSample` number has core [m₁, m₂], spreads l, r ≥ 0, shape exponents
p, q > 0 and cuts

  A_α^L = m₁ − l (1−α)^{1/p},  A_α^U = m₂ + r (1−α)^{1/q}.

**Proposition 1 (closed forms).** With e₁(p) = p/(p+1), e₂(p) = p/(p+2):

* area ∫ μ_A = (m₂ − m₁) + l e₁(p) + r e₁(q);
* expected value EV(A) = ∫₀¹ (A_α^L + A_α^U)/2 dα = (m₁+m₂)/2 + (r e₁(q) − l e₁(p))/2;
* ∫ x μ_A(x) dx = ½ [m₂² + 2 m₂ r e₁(q) + r² e₂(q) − m₁² + 2 m₁ l e₁(p) − l² e₂(p)],

and the centroid is the ratio of the last two.

*Proof.* ∫₀¹ (1−α)^{k/p} dα = p/(p+k). The area is ∫₀¹ (A_α^U − A_α^L) dα and,
by Fubini, ∫ x μ_A(x) dx = ∫₀¹ ∫_{A_α^L}^{A_α^U} x dx dα = ½ ∫₀¹ [(A_α^U)² − (A_α^L)²] dα.
Expanding the squares gives the formula. ∎

For an `AlphaCutSample` the cuts are linear between levels, so the same
integrals are evaluated exactly segment by segment (Simpson's rule is exact for
the quadratic integrand).

## 2. Epistemic generator

X ~ F is observed as an LR number with core centre c = X + ε and core width w.

**Proposition 2 (the origin is always plausible).** Taking
l = l₀ + max(0, ε − w/2) and r = r₀ + max(0, −ε − w/2) with l₀, r₀ ≥ 0 gives
X ∈ supp(X̃) for every realisation.

*Proof.* If ε ≥ w/2, X lies left of the core and
c − w/2 − l = X + ε − w/2 − l₀ − (ε − w/2) = X − l₀ ≤ X. The case ε ≤ −w/2 is
symmetric, and for |ε| < w/2 X is in the core. ∎

## 3. Matching a characteristic

Call f translation-equivariant if f(A + t) = f(A) + t for all real t.
Centroid, expected value, core midpoint and support midpoint are; area,
width and ambiguity are not.

**Proposition 3.** Let A₀ be a random fuzzy number ("shape") and C ~ F with C
independent of A₀. For equivariant f put X̃ = A₀ + (C − f(A₀)). Then f(X̃) = C
almost surely; hence f(X̃) ~ F exactly, and f(X̃) is independent of the shape
X̃ − f(X̃) = A₀ − f(A₀).

*Proof.* f(X̃) = f(A₀) + C − f(A₀) = C. ∎

So any law of spreads and shapes can be combined with any target law F,
without approximation. The same argument fuzzifies dependent data: if
(C₁, …, C_d) has any joint law (copula), the matched characteristics keep it
(`multivariate`), and regression responses keep E[f(Ỹ) | x] = β₀ + xᵀβ
(`regression`).

## 4. The fuzzy-parameter quantile transform

Let F(·; θ) be a parametric family with quantile function Q(u; θ),
θ = (θ₁, …, θ_k), let Θ̃ = (Θ̃₁, …, Θ̃_k) be fuzzy numbers (fuzzy parameters) and
U ~ U(0, 1). Define X̃ = Q(U; Θ̃) by Zadeh's extension principle,

  μ_X̃(x) = sup { min_j μ_{Θ̃_j}(θ_j) : Q(U; θ) = x }.

Write B_α = Θ̃₁,α × … × Θ̃_k,α for the box of parameter cuts.

**Theorem 4.** Assume θ ↦ Q(u; θ) is continuous for every u.

1. (Fuzzy number.) X̃_α = Q(U; B_α) = [min_{B_α} Q(U; ·), max_{B_α} Q(U; ·)], so
   X̃ is a fuzzy number with nested cuts.
2. (Corners.) If Q(u; ·) is monotone in each coordinate for every u, the
   minimum and maximum are attained at corners of B_α.
3. (Exact endpoint laws.) If moreover the direction of monotonicity in each
   coordinate does not depend on u, there are deterministic corners θ_α^L, θ_α^U
   with X̃_α^L = Q(U; θ_α^L) and X̃_α^U = Q(U; θ_α^U). Hence
   X̃_α^L ~ F(·; θ_α^L) and X̃_α^U ~ F(·; θ_α^U).
4. (Core.) If every Θ̃_j has a one-point core θ_j⁰, the core of X̃ is
   {Q(U; θ⁰)} and Q(U; θ⁰) ~ F(·; θ⁰).
5. (Coverage.) Under 3, for every x and α,
   P(x ∈ X̃_α) = F(x; θ_α^L) − F(x; θ_α^U).
6. (Mean membership.) Under 3, E μ_X̃(x) = ∫₀¹ [F(x; θ_α^L) − F(x; θ_α^U)] dα.

*Proof.* (1) Each B_α is compact and connected and Q(U; ·) is continuous, so
the image is a compact interval; by Nguyen's theorem (Nguyen 1978) the cuts of
the extension-principle image are the images of the cuts, [f(A)]_α = f(A_α),
which needs exactly continuity and compact cuts. Nestedness follows from
B_β ⊂ B_α for β > α.
(2) A function monotone in each coordinate attains its extremes on a box at
corners: fix all coordinates but one and move it to the end that lowers
(raises) the value; repeat for each coordinate.
(3) If the direction for each coordinate is the same for all u, the
minimising corner chosen in (2) does not depend on u; call it θ_α^L. Then
X̃_α^L = Q(U; θ_α^L) and, by the quantile transform, Q(U; θ) ~ F(·; θ) for fixed θ.
Same for the maximum.
(4) B₁ = {θ⁰}, so X̃₁ = {Q(U; θ⁰)}.
(5) By (3), x ∈ X̃_α iff Q(U; θ_α^L) ≤ x ≤ Q(U; θ_α^U). For continuous F,
Q(U; θ) ≤ x iff U ≤ F(x; θ), so the event is F(x; θ_α^U) ≤ U ≤ F(x; θ_α^L), of
probability F(x; θ_α^L) − F(x; θ_α^U).
(6) Take expectations in μ_X̃(x) = ∫₀¹ 1{x ∈ X̃_α} dα and use Fubini with (5). ∎

**Remarks.**

* Condition 3 holds for location and scale parameters and for shape
  parameters that order the family stochastically (e.g. gamma shape `a`,
  beta `a` with `b` fixed). It fails for the Weibull shape `c`:
  Q(u; c) = (−log(1−u))^{1/c} increases in c for u < 1 − 1/e and decreases
  above it. Then (1) and (2) still hold, so `search="vertices"` is still exact,
  but (3), (5) and (6) do not; `theory.extreme_parameters` detects this and
  refuses.
* (5) says the random set X̃_α is a "p-box" sandwich: its coverage function is
  the gap between the two extreme distribution functions. Statement (3) gives
  the coupling Q(U; θ_α^L) ≤ Q(U; θ⁰) ≤ Q(U; θ_α^U), i.e.
  F(θ_α^L) ≤_st F(θ⁰) ≤_st F(θ_α^U).
* All six statements are checked numerically in `tests/test_extensions.py`;
  (5), (6) and the endpoint laws are available as
  `theory.coverage_probability`, `theory.expected_membership` and
  `theory.endpoint_distribution`.

## 5. Arithmetic

For continuous operations the cuts of the extension-principle result are the
images of the cuts (Nguyen 1978), so A + B, A·B, A/B (0 ∉ supp B) and f(A)
for monotone continuous f are computed cut by cut.

**Proposition 5.** If A and B are LR numbers with the same left exponent p and
the same right exponent q, then A + B is LR with core [m₁+m₁', m₂+m₂'],
spreads l+l', r+r' and exponents p, q; and cA for c ≥ 0 is LR with all
location and spread parameters multiplied by c.

*Proof.* (A+B)_α^L = m₁ + m₁' − (l + l')(1−α)^{1/p}; similarly for the upper end
and for cA. ∎

## 6. Epistemic bootstrap

`epistemic_bootstrap` implements the standard and antithetic epistemic
bootstrap of Grzegorzewski & Romaniuk (2022): for each fuzzy observation draw
α ~ U(0,1), then a point uniformly in the α-cut; the antithetic version pairs
each draw x with its mirror A_α^L + A_α^U − x in the same cut. The resulting
crisp samples feed any classical estimator or test (`epistemic_estimate`,
`epistemic_test`, following Grzegorzewski & Romaniuk 2024, and `fit_epistemic`); the spread of the results over bootstrap
replicates measures how much the conclusion depends on the imprecision.

## References

* Bertoluzza C., Corral N., Salas A. (1995). On a new class of distances
  between fuzzy numbers. *Mathware & Soft Computing* 2, 71–84.
* Delgado M., Vila M. A., Voxman W. (1998). On a canonical representation of
  fuzzy numbers. *Fuzzy Sets and Systems* 93, 125–135.
* Grzegorzewski P., Romaniuk M. (2022). Bootstrap methods for epistemic fuzzy
  data. *Int. J. Applied Mathematics and Computer Science* 32, 285–297.
* Grzegorzewski P., Romaniuk M. (2024). Bootstrapped tests for epistemic fuzzy
  data. *Int. J. Applied Mathematics and Computer Science* 34, 277–289.
* Nguyen H. T. (1978). A note on the extension principle for fuzzy sets.
  *J. Mathematical Analysis and Applications* 64, 369–380.
* Puri M. L., Ralescu D. A. (1986). Fuzzy random variables. *J. Mathematical
  Analysis and Applications* 114, 409–422.
* Romaniuk M., Grzegorzewski P., Parchami A. (2024). FuzzySimRes: Epistemic
  bootstrap – an efficient tool for statistical inference based on imprecise
  data. *The R Journal* 16(1).
* Trutschnig W., González-Rodríguez G., Colubi A., Gil M. Á. (2009). A new
  family of metrics for compact, convex (fuzzy) sets based on a generalized
  concept of mid and spread. *Information Sciences* 179, 3964–3972.


## Interval-valued fuzzy numbers

An IVFN is a pair (Ã⁻, Ã⁺) with μ⁻ = h·μ₀ ≤ μ⁺, μ₀ and μ⁺ normal fuzzy numbers and
0 < h ≤ 1. Equivalently, for every α ≤ h the α-cut of Ã⁻ (the α/h-cut of μ₀) is contained
in the α-cut of Ã⁺.

**Proposition 6 (shrinking).** Let Ã⁺ have α-cuts [L_α, U_α] and core [c_L, c_U], and let
λ ∈ (0, 1]. Define μ₀ by the cuts [c_L − λ(c_L − L_s), c_U + λ(U_s − c_U)], s ∈ [0, 1]. Then
(h·μ₀, μ⁺) is an IVFN for every h ∈ (0, 1].

*Proof.* At level α ≤ h the lower cut is the s = α/h ≥ α cut of μ₀. Since L is
non-decreasing, c_L − λ(c_L − L_{α/h}) ≥ L_{α/h} ≥ L_α, and symmetrically on the right. ∎

Hence `interval_valued` inherits the exact distributional guarantee of the generator that
produces the upper functions (Propositions 1–3), and every sample it returns is a valid IVFN.

**Arithmetic.** For a monotone binary operation ∗ applied by the extension principle to each
function, the lower function of Ã ∗ B̃ has height min(h_A, h_B), and its α-cuts
(α ≤ min(h_A, h_B)) are the images of the α-cuts of Ã⁻ and B̃⁻. Since α-cut inclusion is preserved
by interval arithmetic, the result is again an IVFN.

**Metric.** If d is a metric on fuzzy numbers, then
D = [w d(Ã⁺, B̃⁺)^p + (1 − w) d(Ã⁻, B̃⁻)^p]^{1/p} + (1 − w)|h_A − h_B| is a pseudo-metric on IVFNs
(Minkowski's inequality), and a metric when 0 < w < 1. In this formula the lower functions
are compared at the common height.
