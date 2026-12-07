"""Support-derived witnesses, optimization on a fixed layout, and exact scoring."""

from .guarantee import guarantee_tables, verify_avoidance
from .fitting import fit_cover
from .noise import compare_crossings, noise_crossing, verify_noise_crossing
from .problem import CoverProblem, build_problem
from .search import discover_witness

__all__ = ["discover_witness", "build_problem", "fit_cover", "CoverProblem", "noise_crossing",
           "compare_crossings", "verify_noise_crossing", "guarantee_tables", "verify_avoidance"]
