"""Generate docs/api.md from the docstrings of the public API.

Run from the repository root:  python tools/gen_api.py
"""
import inspect
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import fuzzysample as fs  # noqa: E402

SECTIONS = [
    ("Fuzzy number containers", "fuzzysample.numbers",
     ["FuzzySample", "LRSample", "AlphaCutSample", "triangular", "trapezoidal", "concat",
      "save", "load"]),
    ("Generators", "fuzzysample.generators",
     ["epistemic", "matched", "fuzzy_parameter", "piecewise", "from_crisp", "multivariate",
      "regression", "proportional", "conditional"]),
    ("Arithmetic", "fuzzysample.arithmetic",
     ["add", "neg", "mul", "reciprocal", "div", "apply", "minimum", "maximum"]),
    ("Distances and operations", "fuzzysample.distances",
     ["bertoluzza", "rho2", "hausdorff_sup", "grzegorzewski", "signed_distance", "alpha_values",
      "hesamian", "hesamian_fuzzy", "generalized_difference", "fuzzy_abs",
      "fuzzy_absolute_error", "distance_matrix"]),
    ("Statistics", "fuzzysample.statistics",
     ["mean", "variance", "median", "epistemic_bootstrap", "epistemic_estimate",
      "epistemic_test", "fit_epistemic"]),
    ("Interval-valued fuzzy numbers", "fuzzysample.ivfn",
     ["IVFNSample", "ivfn", "from_fuzzy", "interval_valued", "ivfn_distance", "ivfn_hausdorff",
      "ivfn_signed_distance", "ivfn_mean", "ivfn_variance"]),
    ("Intuitionistic fuzzy numbers", "fuzzysample.ifn",
     ["IFNSample", "tifn", "from_fuzzy", "from_ivfn", "intuitionistic", "ifn_distance",
      "ifn_ranking_index", "ifn_rank", "ifn_mean", "ifn_variance"]),
    ("Fuzzy regression", "fuzzysample.models",
     ["PossibilisticRegression", "FuzzyLeastSquares", "FuzzyQuantileRegression"]),
    ("Ranking", "fuzzysample.ranking",
     ["ranking_index", "rank", "argsort", "sort", "compare", "possibility",
      "preference_matrix"]),
    ("Extension principle", "fuzzysample.extension", ["extend", "interval_range"]),
    ("Fuzzy hypothesis testing", "fuzzysample.testing",
     ["fuzzy_p_value", "normal_mean_test", "poisson_test", "compare_fuzzy",
      "weighted_p_value_test", "weighted_normal_mean_test", "FuzzyTestResult",
      "WeightedTestResult"]),
    ("Process capability", "fuzzysample.capability",
     ["capability_indices", "fuzzy_estimate", "buckley_estimator", "capability_test"]),
    ("Fuzzy ANOVA", "fuzzysample.anova", ["fuzzy_anova", "fuzzy_anova_cuts", "AnovaResult"]),
    ("Fuzzy quality control", "fuzzysample.quality",
     ["quality_degree", "quality_charts", "fit_beta", "QualityChart"]),
    ("Fuzzy density estimation", "fuzzysample.density", ["FuzzyKDE", "FuzzyCopulaDensity"]),
    ("Likelihood with fuzzy data", "fuzzysample.likelihood",
     ["fuzzy_event_probability", "fuzzy_loglik", "fuzzy_mle", "fuzzy_em_normal"]),
    ("Exact theory", "fuzzysample.theory",
     ["extreme_parameters", "coverage_probability", "expected_membership",
      "endpoint_distribution"]),
    ("Validation", "fuzzysample.validate", ["is_nested", "coverage", "ks_check"]),
    ("References", "fuzzysample.references", ["cite"]),
]


KEY = r"[A-Z][A-Za-z]+[0-9]{4}"


def link_refs(text):
    """Turn citation groups such as [A2001; B2002] into links to docs/references.md."""
    def repl(m):
        keys = [k.strip() for k in m.group(1).split(";")]
        return "[" + "; ".join(f"[{k}](references.md#{k.lower()})" for k in keys) + "]"
    return re.sub(rf"\[((?:{KEY})(?:;\s*{KEY})*)\]", repl, text)


def sig(obj, name):
    try:
        s = str(inspect.signature(obj))
    except (TypeError, ValueError):
        s = "(...)"
    return f"{name}{s}"


def main():
    import importlib

    out = ["# API reference", "",
           f"*Generated from the docstrings of fuzzysample {fs.__version__} by "
           "`tools/gen_api.py`.*", "",
           "Everything listed here is importable from the top-level package, e.g. "
           "`fuzzysample.hesamian`, except the arithmetic functions, which are used through "
           "the operators `+ - * /` or as `fuzzysample.arithmetic.<name>`.", ""]
    out += ["**Contents:** " + " · ".join(
        f"[{t}](#{t.lower().replace(' ', '-')})" for t, _, _ in SECTIONS), ""]
    for title, modname, names in SECTIONS:
        mod = importlib.import_module(modname)
        out += [f"## {title}", "", f"Module `{modname}`.", ""]
        for name in names:
            obj = getattr(mod, name)
            doc = inspect.getdoc(obj) or ""
            kind = "class" if inspect.isclass(obj) else "function"
            out += [f"### `{name}`", "", "```python", f"{kind} {sig(obj, name)}", "```", ""]
            out += [link_refs(doc), ""]
            if inspect.isclass(obj):
                members = [(m, v) for m, v in vars(obj).items()
                           if not m.startswith("_") and (callable(v) or isinstance(v, property))]
                if members:
                    out += ["| Member | Description |", "|---|---|"]
                    for m, v in members:
                        d = inspect.getdoc(v.fget if isinstance(v, property) else v) or ""
                        first = link_refs(d.split("\n\n")[0].replace("\n", " ")).replace("|", "\\|")
                        out += [f"| `{m}` | {first} |"]
                    out += [""]
    Path(__file__).resolve().parents[1].joinpath("docs", "api.md").write_text("\n".join(out))


if __name__ == "__main__":
    main()
