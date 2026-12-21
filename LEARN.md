# LEARN.md — the mathematics behind this project

A from-scratch walkthrough of everything the code does, written so
that each idea can be explained out loud, on a whiteboard, without
hand-waving. It ends with interview questions and model answers.

**Roadmap.** §1 sets up interval maps. §2 defines topological
entropy as a growth rate. §3 introduces Markov partitions and
transition matrices. §4 proves (at the level of a convincing sketch)
why $h = \log \rho(A)$. §5 works the tent map by hand. §6 explains
the logistic-map bounds. §7 derives power iteration and its
convergence rate. §8 is interview Q&A. §9 has exercises.

---

## 1. Interval maps and orbits

An **interval map** is a function $f : [0,1] \to [0,1]$. Starting
from a point $x$, its **orbit** is the sequence
$x, f(x), f^2(x), \dots$ Both maps in this project are **unimodal**:
they increase on $[0, \tfrac12]$ and decrease on $[\tfrac12, 1]$.
The turning point $c = \tfrac12$ is the **critical point**.

- **Tent map:** $T(x) = 1 - |2x - 1|$. Two straight-line pieces with
  slopes $\pm 2$.
- **Logistic map:** $f_r(x) = r x (1-x)$, a parabola with maximum
  $r/4$ at $c$. The parameter $r \in [0,4]$ tunes the dynamics from
  a fixed point, through a period-doubling cascade, to chaos.

Unimodality matters because on any interval *not* containing $c$ in
its interior, $f$ is monotone, so the image of the interval is
determined by the images of its endpoints. That one fact powers all
the matrix computations in this repo.

A useful picture: the graph of $f^n$ (the $n$-fold iterate) is a
zigzag with some number of monotone pieces, called **laps**. The
tent map's $T^n$ has exactly $2^n$ laps — each iterate folds the
graph once more. The logistic map's $f_r^n$ has at most $2^n$ laps,
and fewer when the folding "misses": a lap only splits if the graph
actually crosses the critical level. Lap growth is the raw material
of entropy.

## 2. Topological entropy: complexity as a growth rate

**Intuition.** Fix a resolution: say you can only tell which half of
the interval an orbit is in, not its exact position. An orbit then
produces a symbol sequence like L R R L R … (left/right half at each
step). The number of *different* symbol sequences of length $n$
that actually occur measures how many orbit patterns the system can
produce. If that count grows like $e^{hn}$, then $h$ is the rate at
which the system generates new, distinguishable behaviour.

**Definition (lap version, Misiurewicz–Szlenk).** For a piecewise
monotone interval map,

$$h(f) = \lim_{n \to \infty} \frac{1}{n} \log \ell(f^n),$$

where $\ell(f^n)$ is the number of laps of $f^n$. (The limit exists
because $\ell(f^{m+n}) \le \ell(f^m)\,\ell(f^n)$, so
$\log \ell(f^n)$ is subadditive.) This matches the intuition: laps
of $f^n$ are exactly the maximal intervals on which the first $n$
symbols of an orbit are constant, so $\ell(f^n)$ counts
distinguishable length-$n$ orbit patterns at the finest resolution
the dynamics itself provides.

Sanity checks:

- If $f$ is eventually periodic everywhere (e.g. logistic at
  $r = 3.5$, period-4 regime), $\ell(f^n)$ grows at most linearly,
  so $h = 0$.
- For the tent map, $\ell(T^n) = 2^n$, so $h = \log 2$.
- For any unimodal map, $\ell(f^n) \le 2^n$, so $h \le \log 2$:
  $\log 2$ is a hard ceiling. (This is a great test of numerical
  methods — any scheme returning $h > \log 2$ for a unimodal map
  is wrong. See §6.)

## 3. Markov partitions and transition matrices

Counting laps of $f^n$ directly gets expensive. **Markov
partitions** turn the counting into linear algebra.

A **partition** is a set of cut points
$0 = p_0 < p_1 < \dots < p_N = 1$, giving subintervals
$I_i = [p_i, p_{i+1}]$. The partition is **Markov** for $f$ if $f$
maps every $I_i$ *onto a union of partition intervals*. Then the
dynamics is captured exactly by the **transition matrix**

$$A_{ij} = \begin{cases} 1 & f(I_i) \supseteq I_j \\ 0 & \text{otherwise} \end{cases}$$

Reading $A$ as a directed graph: vertices are intervals, and an
edge $i \to j$ means "an orbit can go from $I_i$ to $I_j$ in one
step." An orbit pattern of length $n$ is a path
$i_0 \to i_1 \to \dots \to i_{n-1}$ in this graph, and the number
of such paths is the sum of all entries of $A^{n-1}$ — because
$(A^k)_{ij}$ counts paths of length $k$ from $i$ to $j$ (standard
adjacency-matrix fact: matrix multiplication composes paths).

## 4. Why $h = \log \rho(A)$

Let $\rho = \rho(A)$ be the **spectral radius** of $A$ (largest
eigenvalue magnitude). For a non-negative matrix, Perron–Frobenius
theory says $\rho$ is itself an eigenvalue with a non-negative
eigenvector, and — for the matrices arising here — the entries of
$A^k$ grow like $C \rho^k$ for some constant $C > 0$. Therefore

$$\text{(number of length-}n\text{ patterns)} \;\approx\; C \rho^{\,n},$$

and taking $\frac1n \log$ of both sides,

$$h = \lim_{n\to\infty} \frac1n \log\big(C\rho^n\big) = \log \rho.$$

So entropy is the log of the growth factor of admissible paths.
$\rho = 1$ means path counts grow sub-exponentially ($h = 0$);
$\rho = 2$ means they double each step ($h = \log 2$). This is why
the whole project reduces to: *build the right matrix, find its
largest eigenvalue.*

## 5. Worked example: the tent map

Partition $[0,1]$ into $I_0 = [0, \tfrac12]$, $I_1 = [\tfrac12, 1]$.
The tent map sends each half onto the *whole* interval, so

$$A = \begin{pmatrix} 1 & 1 \\ 1 & 1 \end{pmatrix},
\qquad \text{eigenvalues } 2 \text{ and } 0,
\qquad \rho = 2,
\qquad h = \log 2 \approx 0.6931.$$

By hand: every symbol sequence over {L, R} occurs (the tent map is
the full 2-shift), so there are $2^n$ patterns of length $n$ —
matching $\ell(T^n) = 2^n$ from §2. Refining to 4, 8, 16 dyadic
intervals gives bigger matrices but the same $\rho = 2$: entropy is
a property of the map, not the partition. The tests check all of
this.

**Conjugacy remark.** The logistic map at $r = 4$ has the *same*
entropy, and there is a reason: $\phi(t) = \sin^2(\pi t / 2)$
conjugates the tent map to $f_4$, i.e.
$\phi(T(t)) = f_4(\phi(t))$. Conjugate maps have identical orbit
structure up to relabelling, hence identical entropy. At $r = 4$
the partition $\{0, \tfrac12, 1\}$ is Markov for $f_4$ (since
$\tfrac12 \mapsto 1 \mapsto 0$), giving the same matrix
$\begin{pmatrix}1&1\\1&1\end{pmatrix}$.

## 6. The logistic map for $r < 4$: bounds, not exact values

For $r < 4$ the critical value $f_r(c) = r/4 < 1$, so
$\{0, \tfrac12, 1\}$ is no longer Markov: $f_r(I_0) = [0, r/4]$ is
not a union of partition intervals. Two adaptations make the
computation honest:

**Adapted partition.** Take as cut points the critical point $c$
and its preimages up to some depth $m$: all points $x$ with
$f_r^k(x) = c$ for some $k \le m$, plus 0 and 1. Preimages are
computed exactly by solving the quadratic
$x = \big(1 \pm \sqrt{1 - 4y/r}\,\big)/2$, which has real solutions
only for $y \le r/4$. When a branch of the preimage tree exceeds
$r/4$ it dies — that pruning *is* the entropy deficit below
$\log 2$. Because $c$ is a cut point, $f_r$ is monotone on every
subinterval, so images are computed from endpoints.

**Cover vs. intersect.** With $A^{\text{cover}}_{ij} = 1$ iff
$f(I_i) \supseteq I_j$ and $A^{\text{intersect}}_{ij} = 1$ iff
$f(I_i) \cap I_j \neq \emptyset$:

- Covering transitions are transitions the map genuinely makes at
  this resolution, so $\log \rho(A^{\text{cover}})$ is a **lower
  bound** for $h$.
- Intersecting transitions include every genuine transition (plus
  possibly spurious ones the coarse partition cannot rule out), so
  $\log \rho(A^{\text{intersect}})$ is an **upper bound**.
- Refining (larger $m$) can only add covering transitions and
  remove spurious intersecting ones, so the bracket
  $[h_{\text{lower}}, h_{\text{upper}}]$ tightens around $h$.

Numerically (depth 8): at $r = 3.9$ the bracket is
$[0.5398, 0.5435]$ — width under $0.004$; at $r = 4$ it collapses
to $\log 2$ exactly; at $r = 3.5$ both bounds are 0. The bracket
is widest just past the period-doubling accumulation point
$r \approx 3.57$, where entropy is small and the relevant
structure is fine — the plot in the README shows this honestly
rather than hiding it.

**Why not a uniform grid?** With equal intervals and the
intersect rule, the spectral radius can exceed 2 (we observed
$\rho \approx 3.1$, i.e. $h \approx 1.14 > \log 2$) — impossible by
the lap ceiling in §2. The flaw: a uniform cell merges points
whose futures differ, inventing paths no orbit follows, and
refining the grid does not fix the merging at the critical point.
Adapting the partition to the critical preimages is the fix. Being
able to explain *why the naive approach fails* is as valuable in an
interview as the method that works.

## 7. Power iteration: finding $\rho$ from scratch

`numpy.linalg.eigvals` computes all eigenvalues in $O(N^3)$ time.
We only need the largest one, and non-negativity (Perron–Frobenius)
makes the **power iteration** the right tool:

$$v_{k+1} = \frac{A v_k}{\|A v_k\|}, \qquad
\lambda_k = \frac{v_k^\top A v_k}{v_k^\top v_k}
\;\; \text{(Rayleigh quotient).}$$

**Why it converges.** Expand $v_0$ in an eigenbasis:
$v_0 = \sum_j \alpha_j u_j$ with eigenvalues ordered
$\rho = \lambda_1 > |\lambda_2| \ge \dots$ Then
$A^k v_0 = \rho^k \big(\alpha_1 u_1 + \sum_{j \ge 2} \alpha_j
(\lambda_j/\rho)^k u_j\big)$. Every unwanted term decays like
$|\lambda_j/\rho|^k$, so $v_k \to u_1$ (the Perron vector) and
$\lambda_k \to \rho$, with error shrinking by a factor
$\approx |\lambda_2|/\rho$ per iteration — **linear convergence**
with rate set by the spectral gap ratio. Starting from the
all-ones vector is safe here: the Perron vector is non-negative and
nonzero, so $\alpha_1 = \langle \mathbf{1}, u_1 \rangle \neq 0$.

**Cost.** Each iteration is one matrix–vector product: $O(N^2)$
dense, or $O(\text{nnz})$ sparse — and transition matrices are
sparse (each interval image covers few partition intervals). That
is why power iteration, not dense eigendecomposition, is the
method that scales to fine partitions.

**When it fails.** If another eigenvalue ties $\rho$ in magnitude
(an *imprimitive* matrix — think of a pure cycle, whose eigenvalues
are roots of unity), the unwanted terms never decay and the
iteration oscillates. The implementation returns a `converged`
flag instead of pretending otherwise. Standard fixes: iterate
with $A + I$ or $A^2$, which keep the Perron vector but break the
tie. Our chaotic-regime matrices are primitive, and the tests
confirm agreement with NumPy to ~1e-12 (e.g. 58 iterations for the
$r = 3.9$ covering matrix at depth 6).

## 8. Interview Q&A

**Q: What is topological entropy?**
A: A single number measuring how fast a dynamical system's orbit
patterns multiply. Count the distinguishable orbit segments of
length $n$; if the count grows like $e^{hn}$, then $h$ is the
entropy. $h = 0$ for eventually periodic dynamics; $h = \log 2$
for the tent map, where patterns double each step. For piecewise
monotone interval maps it equals $\lim \frac1n \log \ell(f^n)$,
the growth rate of lap counts.

**Q: Why does the spectral radius give the entropy?**
A: With a Markov partition, orbit patterns of length $n$ are paths
of length $n$ in the transition graph, counted by the entries of
$A^n$. Perron–Frobenius says those entries grow like $\rho(A)^n$.
Entropy is the exponential growth rate, so $h = \log \rho(A)$.
The eigenvalue is doing the counting asymptotics for you.

**Q: How does power iteration converge, and when does it fail?**
A: Repeatedly applying $A$ amplifies the Perron component by
$\rho$ each step and everything else by at most $|\lambda_2|$, so
the iterate aligns with the Perron vector at linear rate
$|\lambda_2|/\rho$; the Rayleigh quotient then estimates $\rho$.
It fails when $|\lambda_2| = \rho$ (imprimitive matrices, e.g.
pure cycles) — the fix is iterating with $A + I$ or $A^2$. I check
a convergence flag rather than assuming success, and validate
against `numpy.linalg.eigvals` in tests.

**Q: Why do you report bounds for the logistic map instead of a
single number?**
A: For $r < 4$ no finite partition is exactly Markov, so a single
finite matrix cannot give the exact entropy. The covering matrix
counts only transitions the map provably makes (lower bound); the
intersecting matrix counts every transition it might make (upper
bound). The true value is sandwiched, and the bracket provably
tightens under refinement — at $r = 3.9$ it is under 0.004 wide.
Reporting the bracket is the honest numerical answer.

**Q: Why do the tent map and the logistic map at $r = 4$ have the
same entropy?**
A: They are topologically conjugate: $\phi(t) = \sin^2(\pi t/2)$
satisfies $\phi \circ T = f_4 \circ \phi$, so their orbits are in
bijection and pattern counts agree. Both have $h = \log 2$, the
maximum possible for a unimodal map, since $\ell(f^n) \le 2^n$.

**Q: Your naive-grid attempt gave $h > \log 2$. What went wrong?**
A: Uniform cells merge points with different futures, so the
intersection graph contains paths no real orbit follows; the
spectral radius then counts fictitious patterns and can exceed
the theoretical ceiling of 2. The fix is a partition adapted to
the dynamics — cut points at the critical point's preimages — so
that cells respect the map's monotone pieces and the
cover/intersect bounds become valid.

**Q: How does this scale? What would you do next?**
A: Dense eigensolvers cost $O(N^3)$; the partition size grows
like $e^{hm}$ in the depth, so for fine partitions I would switch
to sparse power iteration ($O(\text{nnz})$ per step, and these
matrices are sparse). For sharper entropy values, kneading theory
(Milnor–Thurston) computes $h$ from the critical point's itinerary
via a determinant whose smallest root gives $e^h$ — that is the
natural next step, and the bracket method here would validate it.

## 9. Exercises (try these before an interview)

1. Compute the tent entropy with 32 and 64 dyadic intervals and
   confirm $\rho = 2$ to machine precision. Why does refinement
   change nothing?
2. At $r = 3.9$, increase the partition depth from 6 to 10 and
   watch the bracket width shrink. How does the matrix size grow?
3. Break power iteration: run it on the 2-cycle permutation matrix
   $\begin{pmatrix}0&1\\1&0\end{pmatrix}$. Observe the oscillation,
   then fix it by iterating with $A + I$ and recovering
   $\rho = 1$.
4. The golden ratio appears in this project: at $r = 3.8$, the
   depth-6 intersecting matrix has $\rho = \varphi =
   (1+\sqrt5)/2 \approx 1.618$. Find the sub-graph responsible
   (hint: count its paths — they grow like the Fibonacci numbers).
5. Explain in two sentences why $h \le \log 2$ for every unimodal
   map, and why that makes $h > \log 2$ a proof of a numerical
   bug rather than a discovery.
