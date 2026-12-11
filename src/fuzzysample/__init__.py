"""fuzzysample: random samples of fuzzy numbers from a given probability distribution.

Generators
    epistemic, matched, fuzzy_parameter, piecewise, from_crisp, multivariate,
    regression; value-dependent spreads with proportional / conditional.
Fuzzy numbers
    LRSample, AlphaCutSample, triangular, trapezoidal, concat, save, load;
    element-wise arithmetic (+ - * /, apply, minimum, maximum).
Metrics and statistics
    distances (bertoluzza, rho2, hausdorff_sup, grzegorzewski, signed_distance,
    hesamian, hesamian_fuzzy, generalized_difference, fuzzy_abs,
    fuzzy_absolute_error, alpha_values, distance_matrix);
    statistics (mean, variance, median, epistemic_bootstrap,
    epistemic_estimate, epistemic_test, fit_epistemic).
Intuitionistic fuzzy numbers
    IFNSample, tifn, intuitionistic, ifn_from_fuzzy, ifn_from_ivfn, ifn_distance,
    ifn_ranking_index, ifn_rank, ifn_mean, ifn_variance (module ``ifn``).
Fuzzy regression
    PossibilisticRegression (Tanaka), FuzzyLeastSquares (Diamond, D'Urso-Gastaldi),
    FuzzyQuantileRegression.
Ranking
    ranking_index, rank, argsort, sort, compare, possibility, preference_matrix
    (module ``ranking``; methods yager, centroid, cheng, liou_wang,
    abbasbandy_asady, chen, value).
Exact theory
    theory (coverage_probability, expected_membership, endpoint_distribution).
Fuzzy statistics and fuzzy quality (methods of A. Parchami and co-authors)
    extend (extension principle calculator); fuzzy_p_value, normal_mean_test,
    poisson_test, weighted_p_value_test, weighted_normal_mean_test (module
    ``testing``); capability_indices, fuzzy_estimate, capability_test (module
    ``capability``); fuzzy_anova, fuzzy_anova_cuts (module ``anova``);
    quality_degree, quality_charts (module ``quality``); FuzzyKDE,
    FuzzyCopulaDensity (module ``density``); fuzzy_mle, fuzzy_em_normal,
    fuzzy_event_probability (module ``likelihood``).
Checks
    is_nested, coverage, ks_check.
"""
from . import (arithmetic, distances, ifn as ifn_module, models, ranking, references, ivfn as ivfn_module,  # noqa: F401
               statistics, theory)
from .references import BIBTEX, cite
from .ivfn import (IVFNSample, from_fuzzy, interval_valued, ivfn, ivfn_distance,
                   ivfn_hausdorff, ivfn_mean, ivfn_signed_distance, ivfn_variance)
from .arithmetic import apply, maximum, minimum
from .ifn import (IFNSample, ifn_distance, ifn_mean, ifn_rank, ifn_ranking_index, ifn_variance,
                  intuitionistic, tifn)
from .ifn import from_fuzzy as ifn_from_fuzzy
from .ifn import from_ivfn as ifn_from_ivfn
from .models import FuzzyLeastSquares, FuzzyQuantileRegression, PossibilisticRegression
from .ranking import (argsort, compare, possibility, preference_matrix, rank, ranking_index,
                      sort)
from .distances import (alpha_values, bertoluzza, distance_matrix, fuzzy_abs,
                        fuzzy_absolute_error, generalized_difference, grzegorzewski,
                        hausdorff_sup, hesamian, hesamian_fuzzy, rho2, signed_distance)
from .generators import (Conditional, conditional, epistemic, from_crisp, fuzzy_parameter,
                         matched, multivariate, piecewise, proportional, regression)
from .numbers import (AlphaCutSample, FuzzySample, LRSample, concat, load, save, trapezoidal,
                      triangular)
from .statistics import (epistemic_bootstrap, epistemic_estimate, epistemic_test,
                         fit_epistemic, mean, median, variance)
from .validate import coverage, is_nested, ks_check
from . import anova, capability, density, extension, likelihood, quality, testing  # noqa: F401
from .extension import extend
from .testing import (FuzzyTestResult, WeightedTestResult, compare_fuzzy, fuzzy_p_value,
                      normal_mean_test, poisson_test, weighted_normal_mean_test,
                      weighted_p_value_test)
from .capability import buckley_estimator, capability_indices, capability_test, fuzzy_estimate
from .anova import fuzzy_anova, fuzzy_anova_cuts
from .quality import fit_beta, quality_charts, quality_degree
from .density import FuzzyCopulaDensity, FuzzyKDE
from .likelihood import fuzzy_em_normal, fuzzy_event_probability, fuzzy_loglik, fuzzy_mle

__version__ = "0.7.1"

__all__ = [
    "epistemic", "matched", "fuzzy_parameter", "piecewise", "from_crisp", "multivariate",
    "regression", "Conditional", "proportional", "conditional",
    "FuzzySample", "LRSample", "AlphaCutSample", "triangular", "trapezoidal",
    "concat", "save", "load", "apply", "minimum", "maximum",
    "cite", "BIBTEX", "references",
    "IVFNSample", "ivfn", "from_fuzzy", "interval_valued", "ivfn_distance",
    "ivfn_hausdorff", "ivfn_signed_distance", "ivfn_mean", "ivfn_variance",
    "bertoluzza", "rho2", "hausdorff_sup", "distance_matrix", "grzegorzewski",
    "signed_distance", "alpha_values", "hesamian", "hesamian_fuzzy",
    "generalized_difference", "fuzzy_abs", "fuzzy_absolute_error",
    "mean", "variance", "median", "epistemic_bootstrap", "epistemic_estimate",
    "epistemic_test", "fit_epistemic",
    "is_nested", "coverage", "ks_check",
    "IFNSample", "tifn", "intuitionistic", "ifn_from_fuzzy", "ifn_from_ivfn", "ifn_distance",
    "ifn_ranking_index", "ifn_rank", "ifn_mean", "ifn_variance",
    "PossibilisticRegression", "FuzzyLeastSquares", "FuzzyQuantileRegression",
    "ranking_index", "rank", "argsort", "sort", "compare", "possibility", "preference_matrix",
    "arithmetic", "distances", "statistics", "theory", "models", "ranking",
    "extend", "FuzzyTestResult", "WeightedTestResult", "compare_fuzzy", "fuzzy_p_value",
    "normal_mean_test", "poisson_test", "weighted_p_value_test", "weighted_normal_mean_test",
    "capability_indices", "fuzzy_estimate", "buckley_estimator", "capability_test",
    "fuzzy_anova", "fuzzy_anova_cuts", "quality_degree", "quality_charts", "fit_beta",
    "FuzzyKDE", "FuzzyCopulaDensity", "fuzzy_mle", "fuzzy_em_normal", "fuzzy_loglik",
    "fuzzy_event_probability",
    "extension", "testing", "capability", "anova", "quality", "density", "likelihood",
]
