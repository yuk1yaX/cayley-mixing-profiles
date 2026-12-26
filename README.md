# Cospectral Cayley walks and the Aldous–Fill compactness conjecture

[Main paper · 12 pages](paper.pdf) · [Fixed-degree companion · 11 pages](fixed-degree.pdf) · [Proof history and scope](PRIOR_ART.md) · [Reproduce the checks](checks/README.md)

**Research drafts, 26 December 2026.** These manuscripts were generated and cross-checked using AI. They have not undergone human peer review. The results below concern the pointwise formulation of [Aldous and Fill, Conjecture 13.10](https://www.stat.berkeley.edu/~aldous/RWG/Book_Ralph/Ch13.S2.html). We make no priority claim. In particular, a [December 2026 preprint](https://hexagonmath.org/pdf/2612.06990#page=5) gives another route to the basic counterexample after adding a slow two-state factor.

## Why the conjecture fails

Consider a random walk on a finite group. Its mixing profile records how far it is from uniform at time $t$, measured in units of the relaxation time. Aldous and Fill asked whether a bounded ratio of mixing time to relaxation time guarantees a subsequence with the following behavior. Up to a threshold the limiting distance is one. After that threshold it is the profile of a reversible Lévy process on a compact group.

The example on **page 2 of the main paper** needs only a bit, a hypercube and a Poisson clock that resets the entire system to uniform. The mixing-to-relaxation ratio is one, and the full sequence converges pointwise to

$$
D(t)=
\begin{cases}
e^{-t}, & 0<t\le 1,\\
e^{-t}/2, & t>1.
\end{cases}
$$

Because $D(t)<1$ at every positive time, the allowed threshold must be zero. At time one the value is twice the right limit. Every reversible compact-group profile is right-continuous at positive times. No subsequence can satisfy the proposed conclusion.

![Left, the counterexample has value 0.3679 at time one and right limit 0.1839. Right, another family of cospectral graphs has distinct smooth limiting distances.](profiles.png)

## What the two papers prove

| Question | Answer | Location |
| --- | --- | --- |
| Can the failure occur on simple graphs with one fixed degree? | Yes, on Cayley graphs of finite metabelian groups. The fixed degree can be very large. | [Companion, Theorem 1](fixed-degree.pdf) |
| Can one choose more than one jump time? | Any nonempty countable subset of positive times, including all positive rationals. | [Main, Theorem 3](paper.pdf) |
| Does matching every finite eigenvalue and multiplicity fix the jump values? | No. One can choose a limiting value independently at each jump, anywhere between the two sides. | Main, §§3–6 |
| Can cospectral walks have different smooth limits? | Yes. Two examples give $e^{-t}$ and $(1+t)e^{-t}$, which differ at every $t>0$. | Main, Theorem 4 |
| Is there a sufficient condition for compactness? | For abelian walks, uniform integrability of transition densities at each positive rescaled time suffices. | Main, Theorem 5 |

The fixed-degree construction and the cospectral construction are separate. The examples disprove the demand for convergence at **every** time past the threshold. The variant requiring convergence only at continuity points of the proposed limit is not settled here.

## Try a finite example

On the group of five-bit strings with addition by XOR, use the following two sets of eight generators, written as integers.

~~~text
A = {1, 2, 4, 8, 16, 3, 12, 21}
B = {1, 2, 4, 8, 16, 3,  5, 30}
~~~

They have identical spectra. At $2\log 2$ relaxation times the total variation distances are $860/4096$ and $870/4096$, respectively. Run [spectra.py](checks/spectra.py) to check the numbers using rational arithmetic.

## Source and verification

[Main LaTeX](paper.tex) · [Companion LaTeX](fixed-degree.tex) · [Recorded output](checks/results.txt)

From the repository root, with Python 3.9 or newer, run

~~~sh
python -B checks/profiles.py
python -B checks/spectra.py
python -B checks/pattern.py
~~~

The checks use only the standard library. The optional figure script uses Matplotlib. To rebuild the manuscripts use Tectonic or two passes of XeLaTeX.

~~~sh
tectonic paper.tex
tectonic fixed-degree.tex
~~~

The analytic proofs cover the limiting statements. The programs check finite identities and constants. Corrections and references to prior work are welcome, especially with a page or equation number.
