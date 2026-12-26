# The problem, related work and limits of the claims

The reference check was conducted on **26 December 2026**. The statements have been separated by time scale, graph class and mode of convergence to avoid attributing a stronger question to the original authors.

## Historical formulation

1. D. Aldous and J. A. Fill, [*Infinite Graphs*, March 6, 1996, §6.4, p. 22](https://www.stat.berkeley.edu/~aldous/RWG/Chap15.pdf#page=22). Conjecture 12 is a discrete-time predecessor, with no exceptional threshold.
2. The same authors, [chapter draft of June 23, 2001, p. 32](https://www.stat.berkeley.edu/~aldous/RWG/Chap13.pdf#page=32). Conjecture 10 introduces the threshold to allow for an initial period of distance one.
3. The authors cite the [unfinished monograph](https://www.stat.berkeley.edu/~aldous/RWG/book.html) as 2002, recompiled 2014. See [pp. 438–439](https://www.stat.berkeley.edu/~aldous/RWG/book.pdf#page=438) and [§13.2.10, Conjecture 13.10](https://www.stat.berkeley.edu/~aldous/RWG/Book_Ralph/Ch13.S2.html). The revised pointwise conjecture is the target of both papers.

We follow [§2.4, (2.14)](https://www.stat.berkeley.edu/~aldous/RWG/Book_Ralph/Ch2.S4.html), [§4.3, (4.11)](https://www.stat.berkeley.edu/~aldous/RWG/Book_Ralph/Ch4.S3.html) and [§4.4](https://www.stat.berkeley.edu/~aldous/RWG/Book_Ralph/Ch4.S4.html). The mixing threshold uses the largest distance between two starting points. The profile uses distance from stationarity.

The book says that (iv) replaces (ii), although (iii) is the profile clause. Our counterexamples contradict (iv) itself under either reading. For the limit we use Haar distance from the identity. Taking the subscript in (i) literally as a stationary initial distribution would give a zero profile and would fail as well. Section 9 of the main paper explains why deleting the requirement at every discontinuity changes the problem.

## Close precedents

- **Earlier route to a disproof.** Theorem 4 of requirebuzz, [*Cutoff profiles on vertex-transitive graphs*](https://hexagonmath.org/pdf/2612.06990#page=5), December 2026, allows the jump values of certain macroscopic profiles to be specified when the gap times the observation scale tends to infinity. The Aldous–Fill scale has that product equal to one. An elementary independent slow bit bridges the difference in scales. Page 11 of our paper spells out this deduction, so the basic negative answer already follows from that result. Our proof on page 2 is self-contained. The earlier paper also uses auxiliary coordinates to remove weights. Its finite-step construction and Poisson averaging give related individual smooth profiles. Our additional requirement is exact simultaneous cospectrality.
- **Resets.** Caputo and Quattropani, [*Mixing time of PageRank surfers on sparse random digraphs*](https://arxiv.org/abs/1905.04993), analyze reset multipliers and macroscopic transitions. Their graph and timing hypotheses differ from ours.
- **Singularity thresholds.** Berg, [*Potential theory on the infinite dimensional torus*](https://doi.org/10.1007/BF01389771), Theorem 4.3 and Remark 4.4, studies product heat laws with a designated singularity threshold and either endpoint behavior. Our infinite product uses resets and independent blocks to create countably many jumps of the distance itself.
- **Spectral data.** Cheung and Godsil, [*Perfect state transfer in cubelike graphs*](https://arxiv.org/abs/1010.4721), §3, give the binary character viewpoint. Hermon and Kozma, [*Sensitivity of mixing times of Cayley graphs*](https://arxiv.org/abs/2008.07517), study a different comparison via quasi-isometry. Our constructions compare full spectra and limiting distances. We do not infer a diverging ratio of mixing times.
- **Fixed degree.** See Peres and Revelle, [*Mixing times for random walks on finite lamplighter groups*](https://arxiv.org/abs/math/0404190), for the connection between mixing and coverage. The companion proof uses a cyclic cursor with two kinds of lamp updates. One update can change many unvisited lamps simultaneously.
- **Distinct limit questions.** [Teyssier](https://arxiv.org/abs/2509.23069) treats profiles in cutoff windows. [Aldous's later compactification problem](https://www.stat.berkeley.edu/~aldous/Research/OP/compact.html), [Towsner's limit construction](https://arxiv.org/abs/1404.3815) and [Zhang's manuscript](https://arxiv.org/abs/2612.34790) use other notions of limits. The present counterexamples are directed at the 2001 pointwise assertion only.

## Search scope

The search used the conjecture numbers and authors, the section title, the compactness and relaxation-time hypotheses, and combinations of *Cayley walks*, *isospectral*, *cospectral*, *mixing profiles*, *prescribed jumps*, *compact groups*, *uniform integrability* and *bounded degree*. It included arXiv, web search, public DOI and citation indices (DataCite, Crossref and OpenAlex), GitHub, Zenodo, Hexagon, aiXiv and other public mathematics archives. Some searches were incomplete, timed out or returned metadata only.

We did not locate an earlier explicit resolution of the fixed-degree version or either simultaneous cospectral construction. This does not establish priority. Other work may phrase the problem differently or may be unpublished, inaccessible or absent from the indices. No human review, journal acceptance or machine-checked proof is claimed.
