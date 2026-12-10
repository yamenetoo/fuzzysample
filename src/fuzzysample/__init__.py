"""fuzzysample: random samples of fuzzy numbers from a given probability distribution.

Generators
    epistemic, matched, fuzzy_parameter, piecewise, from_crisp, multivariate,
    regression; value-dependent spreads with proportional / conditional.
Fuzzy numbers
    LRSample, AlphaCutSample, triangular, trapezoidal, concat, save, load;
    element-wise arithmetic (+ - * /, apply, minimum, maximum).
Metrics and statistics
    distances (bertoluzza, rho2, hausdorff_sup, distance_matrix);
    statistics (mean, variance, median, epistemic_bootstrap,
    epistemic_estimate, epistemic_test, fit_epistemic).
Exact theory
    theory (coverage_probability, expected_membership, endpoint_distribution).
Checks
    is_nested, coverage, ks_check.
"""
from . import arithmetic, distances, statistics, theory
from .arithmetic import apply, maximum, minimum
from .distances import bertoluzza, distance_matrix, hausdorff_sup, rho2
from .generators import (Conditional, conditional, epistemic, from_crisp, fuzzy_parameter,
                         matched, multivariate, piecewise, proportional, regression)
from .numbers import (AlphaCutSample, FuzzySample, LRSample, concat, load, save, trapezoidal,
                      triangular)
from .statistics import (epistemic_bootstrap, epistemic_estimate, epistemic_test,
                         fit_epistemic, mean, median, variance)
from .validate import coverage, is_nested, ks_check

__version__ = "0.2.0"

__all__ = [
    "epistemic", "matched", "fuzzy_parameter", "piecewise", "from_crisp", "multivariate",
    "regression", "Conditional", "proportional", "conditional",
    "FuzzySample", "LRSample", "AlphaCutSample", "triangular", "trapezoidal",
    "concat", "save", "load", "apply", "minimum", "maximum",
    "bertoluzza", "rho2", "hausdorff_sup", "distance_matrix",
    "mean", "variance", "median", "epistemic_bootstrap", "epistemic_estimate",
    "epistemic_test", "fit_epistemic",
    "is_nested", "coverage", "ks_check",
    "arithmetic", "distances", "statistics", "theory",
]
