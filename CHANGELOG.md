# Changelog

## 0.4.1

- Documentation restructured: concise README and a `docs/` site (user guide, distances,
  interval-valued fuzzy numbers, theory, generated API reference, references).
- `tools/gen_api.py` generates `docs/api.md` from the docstrings; all public members documented.
- `CITATION.cff`, `CONTRIBUTING.md` and issue templates.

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
