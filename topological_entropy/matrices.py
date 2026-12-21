"""Transition (Markov) matrices from partitions.

Given a map f and a partition of [0, 1] into intervals I_0, ..., I_{N-1}
on each of which f is monotone, the transition matrix A records where
each interval goes:

* ``mode="cover"``:     A[i, j] = 1 if f(I_i) *covers* I_j entirely.
* ``mode="intersect"``: A[i, j] = 1 if f(I_i) *meets* I_j at all.

For a genuinely Markov partition the two modes agree, and A encodes
the dynamics exactly: A[i, j] = 1 precisely when an orbit can pass
from I_i to I_j in one step.  For a general (non-Markov) partition
the two modes bracket the truth -- covering can only *miss*
transitions the map really makes at a finer scale, intersecting can
only *invent* transitions -- which is why their spectral radii give
lower and upper bounds for exp(entropy).  See LEARN.md for details.

Because f is monotone on each I_i, the image f(I_i) is the interval
between f(p_i) and f(p_{i+1}), so both modes are computed from
endpoint values only.
"""

from __future__ import annotations

import numpy as np

from .maps import logistic_map, tent_map
from .partitions import critical_preimage_partition, tent_partition

_TOL = 1e-9


def transition_matrix(f, cut_points, mode="cover"):
    """Build the 0-1 transition matrix of ``f`` for a partition.

    Parameters
    ----------
    f : callable
        The interval map.  Must be monotone on every subinterval of
        the partition (true for our maps whenever 1/2 is a cut point).
    cut_points : array_like
        Sorted cut points including 0 and 1.
    mode : {"cover", "intersect"}
        ``"cover"`` requires f(I_i) to contain I_j; ``"intersect"``
        only requires the two intervals to overlap.
    """
    if mode not in ("cover", "intersect"):
        raise ValueError(f"mode must be 'cover' or 'intersect', got {mode!r}")
    points = np.asarray(cut_points, dtype=float)
    n = len(points) - 1
    if n < 1:
        raise ValueError("cut_points must contain at least two points")

    # Images of the cut points; monotonicity makes each image interval
    # simply [min(f(p_i), f(p_{i+1})), max(...)].  (If the critical
    # point were interior to some I_i this would be wrong -- our
    # partitions always include it as a cut point.)
    images = np.asarray(f(points), dtype=float)
    lows = np.minimum(images[:-1], images[1:])
    highs = np.maximum(images[:-1], images[1:])

    A = np.zeros((n, n), dtype=float)
    for i in range(n):
        for j in range(n):
            if mode == "cover":
                if lows[i] <= points[j] + _TOL and highs[i] >= points[j + 1] - _TOL:
                    A[i, j] = 1.0
            else:  # intersect: overlap of positive length
                if highs[i] > points[j] + _TOL and lows[i] < points[j + 1] - _TOL:
                    A[i, j] = 1.0
    return A


def tent_transition_matrix(n_intervals=2):
    """Transition matrix of the tent map for a dyadic partition.

    For the basic 2-interval partition this is [[1, 1], [1, 1]]:
    each half of the interval maps onto the whole interval.  Finer
    dyadic partitions give larger matrices with the same spectral
    radius, 2 -- a good sanity check that the entropy is a property
    of the map, not of the partition.
    """
    points = tent_partition(n_intervals)
    # Dyadic partitions are Markov, so cover and intersect agree.
    return transition_matrix(tent_map, points, mode="cover")


def logistic_transition_matrix(r, depth=6, mode="cover"):
    """Transition matrix of the logistic map f_r from an adapted partition.

    Uses the critical-preimage partition of the given depth.  At
    r = 4 both modes reproduce the exact Markov matrix (spectral
    radius 2) at any depth; for r < 4 the two modes give lower and
    upper bounds that tighten as ``depth`` grows.
    """
    points = critical_preimage_partition(r, depth)
    return transition_matrix(lambda x: logistic_map(x, r), points, mode=mode)
