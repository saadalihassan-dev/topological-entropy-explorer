# Topological Entropy Explorer

**How complex is a dynamical system?** This project computes the
*topological entropy* of two classic one-dimensional maps — the tent
map and the logistic map — by turning their dynamics into matrices
and reading the entropy off the largest eigenvalue:

$$h = \log \rho(A)$$

where $A$ is a 0–1 *transition matrix* built from a partition of the
interval, and $\rho(A)$ is its spectral radius (largest eigenvalue
magnitude). It is an exploratory companion to my coursework and
research interests in one-dimensional dynamics, built entirely around
textbook examples. A from-scratch walkthrough of the mathematics —
written so I can defend every line — is in [LEARN.md](LEARN.md).

## What topological entropy measures, in plain terms

Iterate a map $f$ and watch an orbit $x, f(x), f^2(x), \dots$ If the
dynamics is simple (say, everything settles onto a cycle), then
knowing an orbit roughly for a while tells you its future for a long
time: there are only a few distinguishable orbit patterns. If the
dynamics is chaotic, the number of distinguishable orbit patterns of
length $n$ grows exponentially, like $e^{hn}$. The constant $h$ —
the *topological entropy* — is that exponential growth rate. It is a
single number measuring how much "new information" the system
produces per step: $h = 0$ means no exponential complexity (periodic
behaviour), and for the maps here $h = \log 2$ is the maximum, where
the number of patterns doubles every step.

## How transition matrices encode it

1. **Partition.** Chop $[0,1]$ into subintervals $I_0, \dots, I_{N-1}$
   (a *Markov partition* when $f$ maps each piece onto a union of
   pieces).
2. **Transition matrix.** Set $A_{ij} = 1$ when an orbit can pass
   from $I_i$ to $I_j$ in one step, else 0. Orbits become paths in
   the directed graph of $A$, and the number of orbit patterns of
   length $n$ is the total number of length-$n$ paths — the sum of
   the entries of $A^n$.
3. **Spectral radius.** By Perron–Frobenius theory, that path count
   grows like $\rho(A)^n$, so the growth rate is
   $h = \log \rho(A)$.

For the logistic map at general $r < 4$ no finite partition is
exactly Markov, so the code builds partitions adapted to the map
(cut points = the critical point $c = 1/2$ and its preimages) and
computes two matrices: a *covering* matrix (only transitions the map
provably makes — a lower bound) and an *intersecting* matrix (every
transition it might make — an upper bound). The true entropy lies
between the two bounds, and the bracket tightens as the partition
refines. At $r = 4$ the partition is Markov and both bounds are
exact.

The eigenvalue computation is done two ways: with
`numpy.linalg.eigvals`, and with a power iteration written from
scratch (`topological_entropy/eigenvalues.py`), which converges to
the Perron root because the matrices are non-negative.

## Headline results

All numbers below are produced by `scripts/run_explorer.py` and
checked against analytic values in the test suite.

**Tent map (exact).** Transition matrix $\begin{pmatrix}1&1\\1&1\end{pmatrix}$,
spectral radius $\rho = 2$, entropy $h = \log 2 \approx 0.693147$ —
matching the analytic value to machine precision, and unchanged
under refinement to 4, 8, or 16 partition intervals.

**Logistic map (brackets at partition depth 8).** The true entropy
lies inside each bracket; both endpoints are exact at $r = 3.5$
($h = 0$, period-4 regime) and $r = 4$ ($h = \log 2$).

| r    | h_lower  | h_upper  | bracket width |
|------|----------|----------|---------------|
| 3.50 | 0.000000 | 0.000000 | 0.000000      |
| 3.60 | 0.000000 | 0.240606 | 0.240606      |
| 3.70 | 0.365556 | 0.382245 | 0.016689      |
| 3.80 | 0.452591 | 0.468258 | 0.015667      |
| 3.83 | 0.468258 | 0.481212 | 0.012954      |
| 3.90 | 0.539792 | 0.543535 | 0.003743      |
| 3.95 | 0.596954 | 0.601001 | 0.004048      |
| 4.00 | 0.693147 | 0.693147 | 0.000000      |

**Power iteration vs. NumPy.** The from-scratch power iteration
agrees with `numpy.linalg.eigvals` to ~1e-12 on every test matrix
(e.g. logistic $r = 3.9$ covering matrix: $\rho = 1.6859261508$ by
both methods, 58 iterations).

## Entropy sweep

Entropy brackets for $r \in [3.5, 4.0]$ (depth-7 partitions). The
true entropy curve lies inside the shaded band. The bracket is
widest just past the period-doubling accumulation point
($r \approx 3.57$), where the entropy is small and fine dynamical
structure matters most; it collapses to $\log 2$ at $r = 4$.

![Logistic map entropy vs. parameter r](assets/logistic_entropy_sweep.png)

## How to run

Requires Python 3.10+.

```bash
python -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt

pytest                              # 23 tests, all against analytic values
python scripts/run_explorer.py      # headline computations
python scripts/make_sweep_plot.py   # regenerate the sweep plot
```

## Repository layout

```
topological_entropy/
  maps.py         tent map, logistic map, logistic preimages
  partitions.py   dyadic partitions; critical-preimage partitions
  matrices.py     covering / intersecting transition matrices
  eigenvalues.py  spectral radius: NumPy + from-scratch power iteration
  entropy.py      h = log rho(A); tent entropy; logistic bounds & sweep
scripts/
  run_explorer.py     headline computations
  make_sweep_plot.py  entropy-vs-r plot
tests/
  test_entropy.py     analytic-value tests (tent log 2, r=4 log 2, ...)
assets/
  logistic_entropy_sweep.png
LEARN.md          the mathematics from scratch + interview Q&A
```

## Method notes and limitations

- **Exact vs. bracketed.** Tent-map and $r = 4$ logistic entropies
  are exact (Markov partitions). For $r < 4$ the code reports
  *bounds*, not point values — that is the honest output of a
  finite-partition method. Sharper tools exist (kneading theory
  computes $h$ from the itinerary of the critical point); the
  bracket approach here is chosen because it makes the
  transition-matrix idea concrete and its error visible.
- **Why not a uniform grid?** A naive equal-interval partition with
  "image intersects interval" transitions overcounts paths and can
  produce $h > \log 2$, which is impossible for a unimodal map
  (at most $2^n$ monotone pieces after $n$ iterates). The
  critical-preimage partition is adapted to the map, which is what
  makes the bounds valid. This failure mode is discussed in
  LEARN.md.
- **Power iteration** converges linearly at rate
  $|\lambda_2|/\rho$ and can stall on imprimitive matrices (another
  eigenvalue tying the Perron root in magnitude); the implementation
  reports a `converged` flag rather than hiding this.

## References

- R. L. Devaney, *An Introduction to Chaotic Dynamical Systems* —
  tent/logistic maps, symbolic dynamics, entropy basics.
- J. Milnor & W. Thurston, "On iterated maps of the interval" —
  kneading theory and entropy for unimodal maps.
- M. Misiurewicz & W. Szlenk, "Entropy of piecewise monotone
  mappings" — entropy as the growth rate of lap counts, $h = \lim
  \frac{1}{n}\log \ell(f^n)$.
- L. Block, J. Guckenheimer, M. Misiurewicz & L.-S. Young,
  "Periodic points and topological entropy of one dimensional maps."
