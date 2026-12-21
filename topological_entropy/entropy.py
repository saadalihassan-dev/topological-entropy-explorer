"""Topological entropy from transition matrices.

For a piecewise-monotone interval map with a Markov transition
matrix A, the topological entropy is

    h = log rho(A),

where rho(A) is the spectral radius (natural logarithm throughout
this project).  Intuition: the number of distinct orbit segments of
length n grows like rho(A)^n (it is the total number of length-n
paths in the transition graph, i.e. the sum of the entries of A^n),
and entropy is the exponential growth rate of that count.  See
LEARN.md for the full story.

Known analytic values used as ground truth in the tests:

* Tent map: rho = 2, h = log 2 ~ 0.6931.  (Each iterate doubles the
  number of monotone pieces, so complexity grows by a factor 2.)
* Logistic map at r = 4: rho = 2, h = log 2.  (At r = 4 the logistic
  map is conjugate to the tent map, so they share the same entropy.)
* Logistic map at r = 3.5: h = 0.  (The dynamics settles onto a
  period-4 cycle; orbit complexity does not grow exponentially.)
"""

from __future__ import annotations

import numpy as np

from .eigenvalues import spectral_radius_numpy
from .matrices import logistic_transition_matrix, tent_transition_matrix

#: Analytic entropy of the tent map and of the logistic map at r = 4.
LOG_TWO = float(np.log(2.0))


def entropy_from_matrix(A):
    """Topological entropy h = log rho(A) of a transition matrix.

    A spectral radius of 1 (or less) means no exponential growth of
    orbit complexity, i.e. entropy 0; we clamp at 0 to avoid
    returning log of a number below 1 for degenerate inputs.
    """
    rho = spectral_radius_numpy(A)
    if rho <= 1.0:
        return 0.0
    return float(np.log(rho))


def tent_entropy(n_intervals=2):
    """Entropy of the tent map from a dyadic Markov partition.

    Exact at every refinement level: rho = 2, h = log 2.
    """
    return entropy_from_matrix(tent_transition_matrix(n_intervals))


def logistic_entropy_bounds(r, depth=8):
    """Lower and upper bounds for the logistic map's entropy at ``r``.

    Builds the critical-preimage partition of the given depth and
    returns ``(h_lower, h_upper)`` from the covering and
    intersecting transition matrices.  The true entropy lies between
    them, and the bracket tightens as ``depth`` increases.  At r = 4
    both bounds equal log 2 exactly (the partition is Markov there).
    """
    A_cover = logistic_transition_matrix(r, depth=depth, mode="cover")
    A_intersect = logistic_transition_matrix(r, depth=depth, mode="intersect")
    return entropy_from_matrix(A_cover), entropy_from_matrix(A_intersect)


def logistic_entropy_sweep(r_values, depth=7):
    """Entropy bounds over a grid of logistic parameters.

    Returns ``(r_values, h_lower, h_upper)`` as NumPy arrays, ready
    for plotting.  The default depth of 7 keeps the largest matrices
    at a few hundred rows so a sweep over ~50 parameter values runs
    in seconds; increase ``depth`` for tighter brackets.
    """
    r_values = np.asarray(r_values, dtype=float)
    h_lower = np.empty_like(r_values)
    h_upper = np.empty_like(r_values)
    for k, r in enumerate(r_values):
        h_lower[k], h_upper[k] = logistic_entropy_bounds(float(r), depth=depth)
    return r_values, h_lower, h_upper
