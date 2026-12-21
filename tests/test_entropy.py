"""Tests for the topological-entropy explorer.

Every numeric claim is checked against a known analytic value:

* tent map: spectral radius exactly 2, entropy exactly log 2;
* logistic map at r = 4: entropy exactly log 2 (it is conjugate to
  the tent map);
* logistic map at r = 3.5: entropy 0 (period-4 regime, no
  exponential growth of orbit complexity);
* power iteration (from scratch) agrees with numpy.linalg.eigvals.
"""

import numpy as np
import pytest

from topological_entropy import (
    LOG_TWO,
    logistic_entropy_bounds,
    logistic_transition_matrix,
    power_iteration,
    spectral_radius_numpy,
    tent_entropy,
    tent_transition_matrix,
)
from topological_entropy.entropy import entropy_from_matrix


# ---------------------------------------------------------------- tent map


def test_tent_transition_matrix_is_all_ones():
    A = tent_transition_matrix(2)
    assert np.array_equal(A, np.ones((2, 2)))


def test_tent_spectral_radius_is_two():
    A = tent_transition_matrix(2)
    assert spectral_radius_numpy(A) == pytest.approx(2.0, abs=1e-12)


def test_tent_entropy_is_log_two():
    assert tent_entropy(2) == pytest.approx(LOG_TWO, abs=1e-12)


@pytest.mark.parametrize("n_intervals", [2, 4, 8, 16])
def test_tent_entropy_is_partition_independent(n_intervals):
    # Every dyadic partition is Markov for the tent map, so the
    # entropy must come out as log 2 at every refinement level.
    assert tent_entropy(n_intervals) == pytest.approx(LOG_TWO, abs=1e-9)


# ------------------------------------------------------------- logistic map


def test_logistic_r4_entropy_is_log_two():
    h_lower, h_upper = logistic_entropy_bounds(4.0, depth=4)
    assert h_lower == pytest.approx(LOG_TWO, abs=1e-9)
    assert h_upper == pytest.approx(LOG_TWO, abs=1e-9)


def test_logistic_r35_entropy_is_zero():
    # r = 3.5 sits in the period-4 window of the period-doubling
    # cascade: orbit complexity grows sub-exponentially, h = 0.
    h_lower, h_upper = logistic_entropy_bounds(3.5, depth=8)
    # Tolerance is 1e-6 rather than 1e-9: the spectral radius here is
    # exactly 1, and dense eigensolvers return it with ~1e-8 noise.
    assert h_lower == pytest.approx(0.0, abs=1e-6)
    assert h_upper == pytest.approx(0.0, abs=1e-6)


@pytest.mark.parametrize("r", [3.6, 3.7, 3.8, 3.9, 3.95])
def test_logistic_bounds_bracket(r):
    h_lower, h_upper = logistic_entropy_bounds(r, depth=7)
    assert 0.0 <= h_lower <= h_upper <= LOG_TWO + 1e-9


def test_logistic_entropy_grows_toward_log_two():
    # Lower bounds at a few parameters: entropy is 0 in the periodic
    # regime and climbs toward log 2 as r approaches 4.
    h_35, _ = logistic_entropy_bounds(3.5, depth=7)
    h_38, _ = logistic_entropy_bounds(3.8, depth=7)
    h_39, _ = logistic_entropy_bounds(3.9, depth=7)
    h_40, _ = logistic_entropy_bounds(4.0, depth=7)
    assert h_35 < h_38 < h_39 < h_40
    assert h_40 == pytest.approx(LOG_TWO, abs=1e-9)


def test_logistic_bounds_tighten_with_depth():
    # Refining the partition must not widen the bracket.
    lo6, hi6 = logistic_entropy_bounds(3.9, depth=6)
    lo8, hi8 = logistic_entropy_bounds(3.9, depth=8)
    assert (hi8 - lo8) <= (hi6 - lo6) + 1e-9


# ---------------------------------------------------------- power iteration


def test_power_iteration_on_tent_matrix():
    A = tent_transition_matrix(2)
    lam, _, _, converged = power_iteration(A)
    assert converged
    assert lam == pytest.approx(2.0, abs=1e-9)


def test_power_iteration_on_known_matrix():
    # [[2, 1], [1, 2]] has eigenvalues 3 and 1.
    A = np.array([[2.0, 1.0], [1.0, 2.0]])
    lam, _, _, converged = power_iteration(A)
    assert converged
    assert lam == pytest.approx(3.0, abs=1e-9)


@pytest.mark.parametrize(
    "A",
    [
        tent_transition_matrix(4),
        logistic_transition_matrix(3.9, depth=5, mode="cover"),
        logistic_transition_matrix(3.8, depth=5, mode="intersect"),
        np.array([[0.0, 1.0, 1.0], [1.0, 0.0, 1.0], [1.0, 1.0, 0.0]]),
    ],
)
def test_power_iteration_matches_numpy(A):
    lam_power, _, _, converged = power_iteration(A, tol=1e-12)
    lam_numpy = spectral_radius_numpy(A)
    assert converged
    assert lam_power == pytest.approx(lam_numpy, abs=1e-8)


def test_entropy_from_matrix_clamps_at_zero():
    # A pure cycle permutation matrix has spectral radius 1: no
    # exponential growth, entropy 0.
    A = np.array([[0.0, 1.0], [1.0, 0.0]])
    assert entropy_from_matrix(A) == 0.0
