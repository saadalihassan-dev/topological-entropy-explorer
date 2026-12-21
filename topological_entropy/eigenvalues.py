"""Eigenvalue toolkit: spectral radius via NumPy and via power iteration.

The *spectral radius* of a matrix A is rho(A) = max |lambda| over all
eigenvalues lambda of A.  For a non-negative matrix (all our
transition matrices are 0-1), the Perron-Frobenius theorem guarantees
that rho(A) is itself an eigenvalue with a non-negative eigenvector,
so we can hunt for it with the *power iteration*:

    v_{k+1} = A v_k / ||A v_k||

Repeatedly applying A amplifies the component of v along the dominant
eigenvector by a factor rho each step, while every other component
grows by at most |lambda_2| < rho, so v_k aligns with the Perron
vector and the Rayleigh quotient v^T A v / v^T v converges to rho.
The convergence is linear with rate |lambda_2| / rho -- fast when the
dominant eigenvalue is well separated, slow when it is not.

This module implements power iteration from scratch (only NumPy array
arithmetic, no eigenvalue solver) and a NumPy reference computation,
so the two can be compared head-to-head in tests and examples.
"""

from __future__ import annotations

import numpy as np


def spectral_radius_numpy(A):
    """Spectral radius of A computed with ``numpy.linalg.eigvals``."""
    A = np.asarray(A, dtype=float)
    eigenvalues = np.linalg.eigvals(A)
    return float(np.max(np.abs(eigenvalues)))


def power_iteration(A, tol=1e-12, max_iter=100_000, x0=None):
    """Dominant eigenvalue of a non-negative matrix by power iteration.

    Parameters
    ----------
    A : array_like, shape (n, n)
        Non-negative matrix (our transition matrices are 0-1).
    tol : float
        Stop when the Rayleigh-quotient estimate changes by less
        than ``tol`` between successive iterations.
    max_iter : int
        Safety cap on the number of iterations.
    x0 : array_like, optional
        Starting vector.  Defaults to the all-ones vector, which for
        a non-negative matrix always has a component along the
        Perron vector (the Perron vector is non-negative and nonzero,
        so its dot product with ones is positive).

    Returns
    -------
    lam : float
        Estimate of the spectral radius (Perron root).
    vector : ndarray
        Approximate Perron eigenvector, normalised to unit length.
    iterations : int
        Number of iterations performed.
    converged : bool
        Whether the tolerance was met before ``max_iter``.

    Notes
    -----
    Power iteration can fail to converge when another eigenvalue has
    the same magnitude as the Perron root (an *imprimitive* matrix,
    e.g. a pure cycle).  Our transition matrices are typically
    primitive in the chaotic regime, but the ``converged`` flag is
    returned honestly so callers can check.  A standard fix in the
    imprimitive case is to iterate with A + I or A^2 instead, which
    preserves the Perron vector while breaking the tie.
    """
    A = np.asarray(A, dtype=float)
    n = A.shape[0]
    if A.shape != (n, n):
        raise ValueError(f"A must be square, got shape {A.shape}")

    if x0 is None:
        v = np.ones(n)
    else:
        v = np.asarray(x0, dtype=float).copy()
    norm = np.linalg.norm(v)
    if norm == 0:
        raise ValueError("starting vector x0 must be nonzero")
    v /= norm

    lam_old = 0.0
    lam = 0.0
    converged = False
    iterations = 0
    for iterations in range(1, max_iter + 1):
        w = A @ v
        w_norm = np.linalg.norm(w)
        if w_norm == 0:
            # A annihilates v: the spectral radius estimate is 0.
            return 0.0, v, iterations, True
        v = w / w_norm
        # Rayleigh quotient: the best scalar lambda with A v ~ lambda v.
        lam = float(v @ (A @ v))
        if abs(lam - lam_old) < tol:
            converged = True
            break
        lam_old = lam
    return lam, v, iterations, converged


def compare_methods(A, tol=1e-12):
    """Compare power iteration against NumPy on the same matrix.

    Returns a dict with both spectral-radius estimates, the absolute
    difference, and the power-iteration diagnostics.  Used by the
    example script and the tests to show the from-scratch method
    agrees with the library solver.
    """
    lam_numpy = spectral_radius_numpy(A)
    lam_power, _, iterations, converged = power_iteration(A, tol=tol)
    return {
        "numpy": lam_numpy,
        "power_iteration": lam_power,
        "abs_difference": abs(lam_numpy - lam_power),
        "iterations": iterations,
        "converged": converged,
    }
