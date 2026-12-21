"""Topological entropy of interval maps via transition matrices.

An exploratory companion to coursework and research interests in
one-dimensional dynamics, built around two textbook examples: the
tent map and the logistic map.  The headline computation is

    h = log rho(A),

the logarithm of the spectral radius of a Markov transition matrix.
See README.md for the tour and LEARN.md for the mathematics.
"""

from .eigenvalues import compare_methods, power_iteration, spectral_radius_numpy
from .entropy import (
    LOG_TWO,
    entropy_from_matrix,
    logistic_entropy_bounds,
    logistic_entropy_sweep,
    tent_entropy,
)
from .maps import logistic_map, tent_map
from .matrices import logistic_transition_matrix, tent_transition_matrix

__all__ = [
    "LOG_TWO",
    "compare_methods",
    "entropy_from_matrix",
    "logistic_entropy_bounds",
    "logistic_entropy_sweep",
    "logistic_map",
    "logistic_transition_matrix",
    "power_iteration",
    "spectral_radius_numpy",
    "tent_entropy",
    "tent_map",
    "tent_transition_matrix",
]
