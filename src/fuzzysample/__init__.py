"""fuzzysample: random samples of fuzzy numbers from a given probability distribution."""
from .generators import epistemic, fuzzy_parameter, matched, piecewise
from .numbers import AlphaCutSample, FuzzySample, LRSample, trapezoidal, triangular
from .validate import coverage, is_nested, ks_check

__version__ = "0.1.0"

__all__ = [
    "epistemic", "matched", "fuzzy_parameter", "piecewise",
    "FuzzySample", "LRSample", "AlphaCutSample", "triangular", "trapezoidal",
    "is_nested", "coverage", "ks_check",
]
