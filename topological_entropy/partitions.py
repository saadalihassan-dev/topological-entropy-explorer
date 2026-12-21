"""Partitions of [0, 1] into subintervals.

A *partition* is a finite set of cut points
0 = p_0 < p_1 < ... < p_N = 1, dividing [0, 1] into the subintervals
I_i = [p_i, p_{i+1}].  A partition is *Markov* for a map f when f maps
every partition interval onto a union of partition intervals; then the
dynamics can be encoded exactly by a 0-1 transition matrix (see
``matrices.py``).

This module builds three partitions:

* ``tent_partition`` -- dyadic partitions for the tent map.  These are
  genuinely Markov, so the resulting entropy is exact.
* ``logistic_partition_r4`` -- the two-interval partition {0, 1/2, 1},
  Markov for the logistic map at r = 4.
* ``critical_preimage_partition`` -- for general r, the partition
  whose cut points are the critical point c = 1/2 and its preimages
  up to a given depth.  This partition is adapted to the map: every
  subinterval lies inside one monotone branch, and refining the depth
  makes the transition-matrix entropy bounds squeeze onto the true
  entropy (see ``entropy.logistic_entropy_bounds``).
"""

from __future__ import annotations

import numpy as np

from .maps import CRITICAL_POINT, logistic_preimages


def tent_partition(n_intervals):
    """Return dyadic cut points splitting [0, 1] into ``n_intervals`` pieces.

    ``n_intervals`` must be a power of two.  The tent map sends each
    dyadic interval of length 1/2^k onto a dyadic interval of length
    1/2^(k-1), which is a union of two partition intervals, so every
    dyadic partition is Markov for the tent map.
    """
    if n_intervals < 1 or (n_intervals & (n_intervals - 1)) != 0:
        raise ValueError(f"n_intervals must be a power of two, got {n_intervals}")
    return np.linspace(0.0, 1.0, n_intervals + 1)


def logistic_partition_r4():
    """Return the Markov partition {0, 1/2, 1} for the logistic map at r = 4.

    At r = 4 the critical point maps 1/2 -> 1 -> 0 -> 0, so f sends
    each of [0, 1/2] and [1/2, 1] onto the whole interval [0, 1]:
    a Markov partition with transition matrix [[1, 1], [1, 1]].
    """
    return np.array([0.0, CRITICAL_POINT, 1.0])


def critical_preimage_partition(r, depth):
    """Return cut points from the critical point and its preimages.

    Starting from c = 1/2, repeatedly take preimages under f_r up to
    ``depth`` generations, and collect every point found together
    with the endpoints 0 and 1.  The result is a partition adapted
    to f_r: because c itself is a cut point, f_r is monotone on
    every subinterval.

    The number of cut points grows roughly like exp(h * depth),
    where h is the entropy -- the partition literally gets finer
    where the dynamics is more complex.  Branches of the preimage
    tree die whenever a point exceeds r/4 (no preimage), which is
    the mechanism that keeps h < log 2 for r < 4.
    """
    if depth < 0:
        raise ValueError(f"depth must be non-negative, got {depth}")
    points = {0.0, 1.0, CRITICAL_POINT}
    level = [CRITICAL_POINT]
    for _ in range(depth):
        next_level = []
        for y in level:
            next_level.extend(logistic_preimages(y, r))
        if not next_level:
            break
        points.update(next_level)
        level = next_level
    return np.array(sorted(points))
