"""Interval maps used in this project.

Both maps act on the unit interval [0, 1] and are textbook examples
from one-dimensional dynamics:

* the *tent map*  T(x) = 2x for x < 1/2,  T(x) = 2(1 - x) for x >= 1/2
* the *logistic map*  f_r(x) = r x (1 - x)  for a parameter r in [0, 4]

Each map is *unimodal*: it increases on [0, 1/2] and decreases on
[1/2, 1].  The point c = 1/2 where the direction changes is called the
*critical point*.  Unimodality is what makes the Markov-partition
machinery in this package work: on any interval that does not contain
c in its interior, the map is monotone, so the image of the interval
is easy to compute from its endpoints.
"""

from __future__ import annotations

import numpy as np

#: The critical point shared by both maps.
CRITICAL_POINT = 0.5


def tent_map(x):
    """Evaluate the tent map T(x) = 1 - |2x - 1| on [0, 1].

    Works for scalars and NumPy arrays alike.
    """
    x = np.asarray(x, dtype=float)
    return 1.0 - np.abs(2.0 * x - 1.0)


def logistic_map(x, r):
    """Evaluate the logistic map f_r(x) = r x (1 - x).

    Parameters
    ----------
    x : float or ndarray
        Point(s) in [0, 1].
    r : float
        Parameter in [0, 4].  For r <= 4 the map sends [0, 1] into
        itself; the interesting chaotic regime is roughly r > 3.57.
    """
    if not 0.0 <= r <= 4.0:
        raise ValueError(f"logistic parameter r must lie in [0, 4], got {r}")
    x = np.asarray(x, dtype=float)
    return r * x * (1.0 - x)


def logistic_preimages(y, r):
    """Return the points x in [0, 1] with f_r(x) = y, as a sorted list.

    Solving r x (1 - x) = y is a quadratic equation:
    x = (1 +/- sqrt(1 - 4y/r)) / 2.  Real solutions exist only when
    y <= r/4, the maximum value of the logistic map.  Points above
    r/4 have no preimage at all -- this "pruning" of the preimage
    tree is exactly what makes the entropy drop below log 2 for r < 4.
    """
    if r <= 0:
        raise ValueError("r must be positive to compute preimages")
    discriminant = 1.0 - 4.0 * y / r
    if discriminant < 0.0:
        # Tolerate tiny negative values from floating-point round-off.
        if discriminant < -1e-12:
            return []
        discriminant = 0.0
    root = np.sqrt(discriminant)
    candidates = [(1.0 - root) / 2.0, (1.0 + root) / 2.0]
    # Keep only genuine preimages inside the interval, deduplicated
    # (the two candidates coincide when y = r/4, giving x = 1/2).
    result = []
    for x in candidates:
        if -1e-12 <= x <= 1.0 + 1e-12 and all(abs(x - p) > 1e-12 for p in result):
            result.append(float(min(max(x, 0.0), 1.0)))
    return sorted(result)
