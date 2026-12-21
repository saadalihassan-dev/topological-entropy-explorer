"""Generate the logistic-map entropy sweep plot used in the README.

Usage (from the repository root):

    python scripts/make_sweep_plot.py

Writes ``assets/logistic_entropy_sweep.png``: entropy brackets
(lower bound from covering transition matrices, upper bound from
intersecting ones) for r in [3.5, 4.0], with the analytic ceiling
log 2 marked.  The brackets are computed from critical-preimage
partitions of depth 7, so the shaded band is an honest error bar:
the true entropy curve lies inside it.
"""

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")  # headless: write a PNG without a display
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from topological_entropy import LOG_TWO, logistic_entropy_sweep  # noqa: E402


def main():
    r_values = np.linspace(3.5, 4.0, 51)
    r_values, h_lower, h_upper = logistic_entropy_sweep(r_values, depth=7)

    fig, ax = plt.subplots(figsize=(8, 5))
    ax.fill_between(
        r_values,
        h_lower,
        h_upper,
        alpha=0.3,
        label="entropy bracket (lower–upper bound)",
    )
    ax.plot(r_values, h_lower, lw=1.5, label="lower bound (covering matrix)")
    ax.plot(r_values, h_upper, lw=1.5, label="upper bound (intersecting matrix)")
    ax.axhline(LOG_TWO, color="crimson", ls="--", lw=1.2, label="log 2 (analytic max)")
    ax.set_xlabel("logistic parameter r")
    ax.set_ylabel("topological entropy h")
    ax.set_title("Logistic map entropy vs. parameter r")
    ax.set_xlim(3.5, 4.0)
    ax.set_ylim(-0.03, 0.78)
    ax.grid(alpha=0.3)
    ax.legend(loc="upper left", fontsize=9)
    fig.tight_layout()

    out = Path(__file__).resolve().parents[1] / "assets" / "logistic_entropy_sweep.png"
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=200)
    print(f"wrote {out}")
    print(f"at r=4.00: bracket = [{h_lower[-1]:.6f}, {h_upper[-1]:.6f}], log 2 = {LOG_TWO:.6f}")
    print(f"at r=3.50: bracket = [{h_lower[0]:.6f}, {h_upper[0]:.6f}]")


if __name__ == "__main__":
    main()
