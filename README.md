# Cayley walks and the Aldous–Fill compactness conjecture

[**Start with the smooth counterexample**](continuity.pdf) · [Degree three](cubic.pdf) · [Same spectrum, different limits](SPECTRUM.md) · [The short proof](paper.pdf#page=2) · [Prior work](PRIOR_ART.md) · [Checks](checks/README.md)

**Research drafts, 26 December 2026.** These manuscripts were generated and cross-checked using AI. They have not undergone human peer review or formal proof verification. The authors of the conjecture are David Aldous and James Allen Fill. We make no claim of priority. In particular, a [December 2026 preprint](https://hexagonmath.org/pdf/2612.06990#page=5) already gives another route to the basic pointwise counterexample after a product with a slow bit.

## The question and the answer proposed here

A random walk on a finite group gradually loses information about its starting point. Measure the distance to uniform at time $t$ in units of the relaxation time, the reciprocal spectral gap. The resulting curve is its mixing profile.

[Aldous and Fill, Conjecture 13.10](https://www.stat.berkeley.edu/~aldous/RWG/Book_Ralph/Ch13.S2.html) asks whether a bounded ratio of mixing time to relaxation time guarantees a subsequence with the following behavior. Up to an initial threshold the limiting distance is one. After the threshold it is the profile of a reversible Lévy process on a compact group. A [1996 precursor](https://www.stat.berkeley.edu/~aldous/RWG/Chap15.pdf#page=22) predates the [2001 threshold formulation](https://www.stat.berkeley.edu/~aldous/RWG/Chap13.pdf#page=32).

The [smooth counterexample](continuity.pdf) gives a negative answer even if agreement is required only at continuity points. The finite walks are simple walks on connected Cayley graphs. Their mixing-to-relaxation ratio tends to **one**. Their profiles converge **uniformly** to a function $D$ that is smooth for all positive times. Even their low eigenvalues converge to those of a compact process.

The contradiction uses two times. Set $h=\log(3/2)$.

- The limit is below one at every positive time, forcing the threshold to be zero. For $t\ge1$ it equals $e^{-t}/2$.
- [Lemma 2 and Proposition 3](continuity.pdf#page=2) show that any symmetric compact-group process matching those values at $3h,6h,9h,\ldots$ must have distance **at most $8/9$** at $2h$.
- The constructed limit at $2h$ is **greater than $19/20$**. No subsequence can remove the discrepancy.

![The limiting distance exceeds 0.95 at a time when the compact bound is 8/9. The second panel compares the Poisson targets for a pair with identical spectra.](comparison.png)

The left panel shows lower and upper bounds that coincide visually. The right panel shows the target curves for a separate construction. The [verification guide](checks/README.md) gives the formulas and errors.

## Five manuscripts and a corollary

| Paper | Main result | Source |
| --- | --- | --- |
| [A smooth counterexample](continuity.pdf) · 8 pages | No compact profile fits the uniform limit, even if its spectrum may differ. | [LaTeX](continuity.tex) |
| [Cubic Cayley walks](cubic.pdf) · 24 pages | A pointwise counterexample on finite solvable groups with exactly three neighbors per vertex, the minimum possible degree. | [LaTeX](cubic.tex) |
| [Universal cutoff profiles on cospectral Cayley graphs](universality.pdf) · 11 pages | The same group, degree, and full spectrum allow mixing times in a diverging ratio and all four combinations of total variation and separation cutoff. | [LaTeX](universality.tex) |
| [A fixed-degree counterexample](fixed-degree.pdf) · 11 pages | The pointwise conjecture fails on finite metabelian groups with a single fixed, potentially very large degree. | [LaTeX](fixed-degree.tex) |
| [Cospectral Cayley walks and the Aldous–Fill compactness conjecture](paper.pdf) · 12 pages | A short proof, arbitrary countable sets of jumps, smooth profiles at one spectrum, and a positive criterion under uniform integrability for abelian walks. | [LaTeX](paper.tex) |

The last two papers form the [initial release](https://github.com/yuk1yaX/cayley-mixing-profiles/tree/046c6baa8e259dd85ac714eb8e9254e088f69ee3). Their scope notes concern those constructions. The smooth proof addresses the continuity-point question left open there. The constructions are separate. We do not claim fixed degree for the smooth or cospectral examples.

**[Can the full spectrum decide compactness?](SPECTRUM.md)** The corollary combines three papers. Two sequences can have the same group, degree, and spectrum at every stage, with both mixing-to-relaxation ratios tending to one. One sequence realizes the proposed compact limit. The other has a smooth limit that no compact process can match. The note gives a continuum of incompatible limits at the same spectra, and shows that the degree requirement for these examples is sharp in order on binary groups.

## Why degree three matters

Each graph in [the cubic example](cubic.pdf) has just three choices at every step. Two move a cursor around a cycle. The third changes lamps and updates an internal permutation. At $t_*=4\pi^2$ the limiting lower bound on the distance is greater than $4\times10^{-6}$. At every fixed time immediately to its right the limiting upper bound is smaller than $10^{-6}$. At each positive time the upper limit is strictly less than one. This combination contradicts right continuity of any proposed compact profile.

Degree two cannot give such a counterexample. A connected simple graph of constant degree two is a cycle, and the rescaled cycle profiles converge to the circle heat-kernel profile. The cubic and smooth results use different sequences. The degree-three proof concerns the original pointwise conjecture.

## What the spectrum misses

Two graphs are cospectral if every eigenvalue agrees, counting multiplicity. In [Theorem 1 of the universality paper](universality.pdf), both graphs have diameter three and the same probabilities of return at every step. One needs only two steps to get close to uniform in total variation. The other needs a number of steps tending to infinity. In continuous time the latter has a sharp drop in a Gaussian window. The former has a smooth limiting curve and bounded mixing times.

The paper also constructs a finite collection at each stage with one common spectrum. A choice from each collection can realize any two continuous cutoff profiles $p\le q$ for total variation and separation in a window wider than the square root of the time scale and narrower than the time scale itself. [Section 7](universality.pdf#page=10) gives a separate construction of much smaller degree after rescaling time.

## The shortest counterexample

[Page 2 of the original paper](paper.pdf#page=2) uses one bit, a hypercube and a clock that resets the whole system to uniform. It gives the pointwise limit

```math
D(t)=
\begin{cases}
e^{-t}, & 0\lt t\le 1,\\
e^{-t}/2, & t\gt 1.
\end{cases}
```

The value at time one is twice the right limit. Every reversible compact-group profile is right-continuous at positive times.

![A discontinuous pointwise limit and two distinct smooth limits of cospectral graphs.](profiles.png)

## Try a finite example

On the group of five-bit strings with addition by XOR, use the following two sets of eight generators, written as integers.

~~~text
A = {1, 2, 4, 8, 16, 3, 12, 21}
B = {1, 2, 4, 8, 16, 3,  5, 30}
~~~

They have identical spectra. At $2\log 2$ relaxation times the total variation distances are $860/4096$ and $870/4096$, respectively. Run [spectra.py](checks/spectra.py) to check the numbers using rational arithmetic.

## Reproduce the work

With Python 3.9 or newer, run the following from the repository root. The checks use only the standard library. Their [recorded output](checks/results.txt) includes exact rational and integer tests. The optional plotting scripts use Matplotlib.

~~~sh
python -B checks/profiles.py
python -B checks/spectra.py
python -B checks/pattern.py
python -B checks/continuity.py
python -B checks/universality.py
python -B checks/cubic.py
~~~

Rebuild the manuscripts with Tectonic or two passes of XeLaTeX.

~~~sh
tectonic continuity.tex
tectonic cubic.tex
tectonic universality.tex
tectonic fixed-degree.tex
tectonic paper.tex
~~~

The proofs are analytic and combinatorial. The programs check finite cases and constants. Corrections and references to earlier work are welcome, especially with a page or equation number.
