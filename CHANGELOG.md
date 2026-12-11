# Changelog

## 0.7.1

- Documentation only: the README (and so the PyPI page) describes the 0.7.0 methods,
  with an example. No change to the code or the API.

## 0.7.0

New methods from the work of Abbas Parchami and co-authors (new guide page
"Fuzzy statistics and quality"). Each function cites its source in its docstring.

- `extension`: `extend` applies any continuous function to fuzzy arguments by the extension
  principle (exact for monotone functions, grid search plus optimiser otherwise).
- `testing`: fuzzy p-values for fuzzy data and/or fuzzy hypotheses with the
  Delta_PS/Delta_SP decision rule (`fuzzy_p_value`, `normal_mean_test`, `poisson_test`,
  `compare_fuzzy`), and weighted p-value tests of fuzzy hypotheses with a confidence factor
  (`weighted_p_value_test`, `weighted_normal_mean_test`).
- `capability`: fuzzy capability indices with fuzzy specification limits, Buckley-type fuzzy
  estimators of Cp, Cpk, Cpm, the mean and the variance, and a fuzzy capability test.
- `anova`: one-way ANOVA for symmetric triangular or normal fuzzy observations
  (`fuzzy_anova`), and a cut-wise variant with a fuzzy p-value (`fuzzy_anova_cuts`).
- `quality`: degrees of fuzzy quality and percentile-based X-bar and R charts (beta, empirical
  and kernel estimates).
- `density`: the membership-kernel density estimator `FuzzyKDE` and the copula bivariate
  density `FuzzyCopulaDensity`.
- `likelihood`: Zadeh probability of fuzzy events, fuzzy maximum likelihood for any
  `scipy.stats` family, and the EM algorithm for the normal model.
- 42 new tests, including the numerical examples of the source papers where available.

## 0.6.2

- Abbas Parchami (Department of Statistics, Shahid Bahonar University of Kerman) joins as
  co-author; package metadata, `CITATION.cff`, the license and `fuzzysample.cite()` updated.
- No change to the code or the API.

## 0.6.1

- Documentation only; no change to the code or the API.
- Mathematics in the README and on the documentation site is now written in LaTeX
  (rendered by GitHub and by MathJax on the site).
- The theory page is rewritten and gains a section on intuitionistic fuzzy numbers
  (Proposition 7).
- The documentation site is available in English, Arabic and Persian, with a language
  switcher and right-to-left layout.

## 0.6.0

- **Intuitionistic fuzzy numbers** (`fuzzysample.ifn`):
  - `IFNSample` (membership w * mu_0, non-membership 1 - (1 - u) * mu_1), with grades
    `membership`, `nonmembership`, `hesitation`, `alpha_cut` and `beta_cut`;
  - constructors `tifn` (triangular / trapezoidal IFNs), `ifn_from_fuzzy`, `ifn_from_ivfn`,
    and the random generator `intuitionistic` built on any fuzzy generator;
  - component-wise arithmetic (`+ - * /`, `apply`);
  - Li's value, ambiguity and ratio ranking indices (`ifn_ranking_index`, `ifn_rank`),
    computed from alpha-cuts for any shape;
  - `ifn_distance`, `ifn_mean`, `ifn_variance`; conversion to and from `IVFNSample`;
    `save` / `load` support.
- 5 new references (51 in total); documentation page *Intuitionistic fuzzy numbers* and
  `examples/ifn_demo.py`.
- 7 new tests (81 in total).

## 0.5.0

- **Fuzzy regression** (`fuzzysample.models`), crisp inputs and fuzzy response, with a common
  `fit` / `predict` / `score` / `summary` interface:
  - `PossibilisticRegression(h)`: Tanaka's linear-programming model;
  - `FuzzyLeastSquares("linear" | "dlr")`: least squares in Diamond's metric, with spreads
    linear in x or doubly linear in the centre (D'Urso & Gastaldi);
  - `FuzzyQuantileRegression(tau)`: alpha-cut-wise linear quantile regression with monotone
    rearrangement, so predictions are always nested.
- **Ranking** (`fuzzysample.ranking`): `ranking_index` with the Yager / signed-distance,
  centroid, Cheng, Liou-Wang, Abbasbandy-Asady, Chen and value indices; `rank`, `argsort`,
  `sort`, `compare`; Dubois-Prade `possibility` degree and `preference_matrix`.
- 10 new references (46 in total).
- Documentation website (MkDocs Material) at https://yamenetoo.github.io/fuzzysample,
  deployed by `.github/workflows/docs.yml`; new pages *Fuzzy regression* and *Ranking*.
- PyPI release workflow (`.github/workflows/publish.yml`, trusted publishing on `v*` tags);
  README links made absolute so that it renders on PyPI.
- 9 new tests (74 in total).

## 0.4.2

Robustness release; no change to results for valid inputs.

- Clear errors instead of silent NaN or raw numpy messages:
  - `variance` / `ivfn_variance` with n <= ddof;
  - negative or non-integer `n` in the generators;
  - NaN or infinite parameters, spreads or crisp data (`_draw`, `from_crisp`, `LRSample`,
    `AlphaCutSample`);
  - `apply` with a function that is not finite on the support (e.g. `log` of a number
    whose support contains values <= 0);
  - `triangular` / `trapezoidal` with unordered vertices (`a <= b <= c [<= d]`);
  - distances between samples of different lengths (one side of length 1 still broadcasts).
- `save` / `load` support `IVFNSample`.
- `interval_valued(shrink=None)` now means Uniform(0.3, 0.9) (same default, no call in the signature).
- Code passes `ruff` (E, F, W, B); lint step added to CI.
- 8 new tests (65 in total).

## 0.4.1

- Documentation restructured: concise README and a `docs/` site (user guide, distances,
  interval-valued fuzzy numbers, theory, generated API reference, references).
- `tools/gen_api.py` generates `docs/api.md` from the docstrings; all public members documented.
- `CITATION.cff`, `CONTRIBUTING.md` and issue templates.
- Project logo (`docs/logo/`, light and dark variants), generated by `tools/make_logo.py`.

- Every module now ends its docstring with a *References* section, and functions cite the
  works they implement by key (e.g. `[HesamianAkbari2018]`).
- New `fuzzysample.references` module: `REFERENCES` (36 entries), `cite(key)`, `BIBTEX`.
- README: complete, grouped reference list.

## 0.4.0

- Interval-valued fuzzy numbers: `IVFNSample` (lower function of height h <= 1 inside a
  normal upper function), constructors `ivfn`, `from_fuzzy`, random generator
  `interval_valued`.
- Characteristics (centroids, FOU area, expected interval, signed value, membership),
  arithmetic (+, -, *, /, monotone maps; height of a result = min of the heights) and FOU plots.
- `ivfn_distance` (any fuzzy metric, weighted L_p combination), `ivfn_hausdorff`,
  `ivfn_signed_distance`, `ivfn_mean`, `ivfn_variance`.
- 7 new tests (56 in total); example `examples/ivfn_demo.py`.

## 0.3.0

- Distances between fuzzy numbers: `grzegorzewski` (L_p family D_{p,q}), `signed_distance`
  (Yao & Wu 2000), `hesamian` and the fuzzy-valued `hesamian_fuzzy` (Hesamian 2020),
  `fuzzy_absolute_error` (Hesamian & Akbari 2018).
- Operations: `alpha_values`, `generalized_difference` (always-existing difference),
  `fuzzy_abs`.
- `distance_matrix` accepts every crisp metric by name (`distances.METRICS`).
- 8 new tests (49 in total).

## 0.2.0
* Fuzzy arithmetic, element-wise with broadcasting: `+ - * /`, negation,
  `apply` (monotone functions), `minimum`, `maximum`; LR form kept when exact.
* Metrics: Bertoluzza mid/spread distance, L2 metric `rho2`, `hausdorff_sup`,
  `distance_matrix`.
* Statistics: fuzzy (Aumann) mean, Frechet variance, cut-wise median;
  standard / antithetic / resampling epistemic bootstrap, `epistemic_estimate`,
  `epistemic_test` (KS, Cramer-von Mises, two-sample KS, Mann-Whitney, t),
  `fit_epistemic` (MLE of any scipy family from fuzzy data).
* Generators: value-dependent spreads (`proportional`, `conditional`),
  `from_crisp`, `multivariate` (any joint law or copula), `regression` data,
  fuzzy parameters given as curved LR numbers.
* `theory` module: exact coverage probability, mean membership function and
  endpoint laws of the fuzzy-parameter quantile transform, with a check of
  the u-independent monotonicity condition.
* Characteristics: Delgado-Vila-Voxman value and ambiguity, width,
  `contains`, `describe`, per-row alpha-cuts.
* I/O: `save`/`load` (.npz), `from_dataframe`, `concat`.
* docs/theory.md with statements and proofs; GitHub Actions tests on
  Python 3.10, 3.12 and 3.13.

## 0.1.0
* LR and alpha-cut samples; generators `epistemic`, `matched`,
  `fuzzy_parameter`, `piecewise`; checks `is_nested`, `coverage`, `ks_check`.
