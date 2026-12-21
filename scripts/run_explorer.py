"""Run the headline computations of the topological-entropy explorer.

Usage (from the repository root):

    python scripts/run_explorer.py

Prints:
  1. the tent map's transition matrix, spectral radius, and entropy,
     checked against the analytic value log 2;
  2. the logistic map's entropy at r = 4 (also log 2) and entropy
     brackets at several parameters in the chaotic regime;
  3. a head-to-head comparison of the from-scratch power iteration
     against numpy.linalg.eigvals.
"""

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from topological_entropy import (  # noqa: E402
    LOG_TWO,
    compare_methods,
    logistic_entropy_bounds,
    logistic_transition_matrix,
    spectral_radius_numpy,
    tent_entropy,
    tent_transition_matrix,
)


def main():
    print("=" * 64)
    print("1) Tent map: exact entropy from a Markov partition")
    print("=" * 64)
    A = tent_transition_matrix(2)
    print("Transition matrix (partition [0, 1/2], [1/2, 1]):")
    print(A.astype(int))
    rho = spectral_radius_numpy(A)
    print(f"Spectral radius rho = {rho:.12f}   (analytic value: 2)")
    print(f"Entropy h = log rho = {tent_entropy(2):.12f}")
    print(f"Analytic value log 2 = {LOG_TWO:.12f}")
    for n in (4, 8, 16):
        print(f"  refined partition, {n:2d} intervals: h = {tent_entropy(n):.12f}")

    print()
    print("=" * 64)
    print("2) Logistic map: entropy brackets from adapted partitions")
    print("=" * 64)
    print("Covering matrices give lower bounds, intersecting matrices")
    print("give upper bounds; both are exact (log 2) at r = 4.")
    print(f"{'r':>6} {'h_lower':>10} {'h_upper':>10} {'bracket width':>14}")
    for r in (3.5, 3.6, 3.7, 3.8, 3.83, 3.9, 3.95, 4.0):
        h_lo, h_hi = logistic_entropy_bounds(r, depth=8)
        print(f"{r:6.2f} {h_lo:10.6f} {h_hi:10.6f} {h_hi - h_lo:14.6f}")

    print()
    print("=" * 64)
    print("3) Power iteration (from scratch) vs numpy.linalg.eigvals")
    print("=" * 64)
    cases = {
        "tent map, 2 intervals": tent_transition_matrix(2),
        "tent map, 8 intervals": tent_transition_matrix(8),
        "logistic r=3.9, depth 6 (cover)": logistic_transition_matrix(
            3.9, depth=6, mode="cover"
        ),
        "logistic r=3.8, depth 6 (intersect)": logistic_transition_matrix(
            3.8, depth=6, mode="intersect"
        ),
    }
    for name, matrix in cases.items():
        result = compare_methods(matrix)
        print(
            f"{name:38s} numpy={result['numpy']:.10f}  "
            f"power={result['power_iteration']:.10f}  "
            f"|diff|={result['abs_difference']:.2e}  "
            f"iters={result['iterations']}  converged={result['converged']}"
        )


if __name__ == "__main__":
    main()
