# Can the full spectrum decide compactness?

[Reading guide](README.md) · [The compactness problem](https://www.stat.berkeley.edu/~aldous/RWG/Book_Ralph/Ch13.S2.html) · [Smooth obstruction](continuity.pdf) · [Universal families](universality.pdf) · [Removing weights](paper.pdf#page=7)

The following corollary combines three manuscripts in this repository. The comparison uses simple random walk in continuous time. A compact profile means the total variation distance to Haar probability of a symmetric convolution process started at the identity. All statements here use the point-start convention described in [the historical note](PRIOR_ART.md).

**Corollary.** There is a sequence of finite families of connected simple Cayley graphs on elementary abelian two-groups with the following properties.

1. At each stage the group, degree, and every eigenvalue with multiplicity are identical across the family. Each fixed eigenvalue in increasing order of the negative generator in relaxation units converges to the corresponding one for an infinite compact group process with finite heat trace at all positive times.
2. One choice of graphs satisfies the compactness conclusion of Aldous and Fill with threshold zero, including the spectral condition.
3. A continuum of other choices give pairwise distinct limiting profiles, none of which can agree with a compact profile, even if one only requires agreement at continuity points and allows a different limiting spectrum.
4. The convergence of the distances is uniform in both the choice parameter and nonnegative time. Every limiting profile is smooth at positive times. Each mixing-to-relaxation ratio tends to one.

Each limit is below one at every positive time. This requires superlogarithmic degree on these binary groups. The degree can be made asymptotic to $c_m\log|G_m|$ on groups of order $2^m$, for any $c_m\to\infty$ with $\log c_m=o(m)$, using a common additional factor.

## Proof

### 1. Fast walks with one spectrum

For $1/200\le c\le1/100$, let

```math
q_c(t)=
\begin{cases}
\exp(-ct/(1-t)), & 0\lt t\lt 1,\\
0, & t\ge 1.
\end{cases}
```

Also put $q_\ast(t)=0$ for $t>0$. In the common families of [Corollary 5 and §6](universality.pdf#page=8), run the selected walk at rate $n$ instead of one. For each finite $c$ the total variation and separation distances tend to $q_c(t)$ for every fixed $t>0$. Indeed $q_c(t)^{1/t}$ is nonincreasing and $q_c(2t)\le q_c(t)^2$, so use the macroscopic construction with $P=Q=q_c$. For the choice $\ast$ use the fast member with targets $\Pr(N<2)$ and $\Pr(N<3)$ for a Poisson clock $N$ of mean $nt$.

At each $n$ this selects from a single finite family, allowing repeated choices for different $c$. The fast rates off the constant mode are all at least $n(1-1/n)$. The graph choices have exactly the same spectrum before taking limits.

Here and below, one can make the fast approximation uniform in the finite parameter $c$ for each fixed $t>0$. Use the threshold sequences in the macroscopic construction with $K=n^2$ and error $1/n$. The prescribed powers at steps $3\le j\le n^2$ are $q_c(j/n)$. For a Poisson variable of mean $nt$, the probability of leaving that step range vanishes. The functions $q_c$ are jointly continuous in $(c,t)$ on each compact time interval, with the common extension $q_c(0)=1$. Uniform continuity and concentration of the clock divided by $n$ give the assertion. For the label $\ast$ use the fixed-step targets above.

### 2. Separating the rare mass

Fix a choice, a positive time $t$, and write $q=q_c(t)$ or $q=q_\ast(t)$. Let $\rho_n$ be the fast law and $\pi_n$ its uniform probability. Write $d_n,s_n$ for its two distances. By the definition of separation,

```math
\rho_n=(1-s_n)\pi_n+s_n\nu_n
```

for a probability $\nu_n$, chosen arbitrarily if $s_n=0$. When $q>0$ we have $d_n/s_n\to1$. Since this ratio equals the total variation distance of $\nu_n$ to $\pi_n$, there is a set $E_n$ with $\pi_n(E_n)+\nu_n(E_n^c)\to0$.

Now adjoin any independent slow law. In computing overlap with joint uniform probability, the component with fast factor $s_n\nu_n$ contributes at most $\pi_n(E_n)+s_n\nu_n(E_n^c)=o(1)$ by splitting over $E_n$ and its complement. When $q=0$ its contribution is at most $s_n=o(1)$ directly.

The error is uniformly at most $\sqrt{s_n-d_n}$. Indeed, if $s_n>0$, take a maximizing set for $\nu_n-\pi_n$. The two bounds $s_n$ and $\pi_n(E_n)+s_n\nu_n(E_n^c)\le1-d_n/s_n$ give that estimate by their geometric mean. At $s_n=0$ the error vanishes.

### 3. The slow law and the obstruction

Take the slow bits of [§4 of the smooth paper](continuity.pdf#page=4) through level $n$. With independent fair signs as the reference measure, their density is

```math
P_{n,t}=(1+X_0e^{-t})\prod_{j=1}^n\prod_{\ell=1}^{j^2}(1+X_{j\ell}e^{-(6+j)t}).
```

It converges uniformly in the signs to a strictly positive density $P_t$ at each fixed $t>0$. By Step 2 the distance of the product tends to

```math
D_c(t)=1-\mathbb E\min\{1,(1-q_c(t))P_t\}
```

with the same formula for $\ast$. The latter is precisely the distance of the infinite slow product, which is a symmetric Lévy process. All the limits are below one at positive times, forcing any exceptional threshold to be zero. The smooth-density argument of [§5](continuity.pdf#page=6) applies to every finite $c$ and to $\ast$. It uses only the smoothness of $q$ at positive times and the positivity of $1-q$ there. In particular every limit is $e^{-t}/2$ for $t\ge1$.

Set $h=\log(3/2)$. For finite $c$, $q_c(2h)>19/20$ by $2h<5/6$. In fact $D_c(2h)=q_c(2h)$. To see this, put $r=e^{-2h}=4/9$. Since $\sum_{j\ge1}j^2r^j\le6$, we have $P_{2h}\le (1+r)\exp(6r^6)<4$, so the minimum always selects the second argument. Thus these limits are pairwise distinct. In fact at every $0<t<1$ the profiles strictly decrease as $c$ increases, and all exceed $D_\ast(t)$. The expectation in the overlap formula increases strictly on the event $0<P_t<1$, which has positive probability because $P_t$ is positive, has mean one and is nonconstant. [Proposition 3](continuity.pdf#page=3) forces the value at $2h$ of any compact profile matching the common tail to be at most $8/9$. A nonincreasing compact profile agreeing with a continuous function at its continuity points must agree everywhere, by approaching each point from both sides.

### 4. Simple walks and convergence

The independent products have rational jump rates and identical spectra, obtained by adding the rates of the factors with multiplicities. For large $n$ the gap is one and below any fixed bound only the slow factor contributes. Its ordered rates eventually agree exactly there with those of the infinite slow product, as shown in [§6 of the smooth paper](continuity.pdf#page=7).

Apply the common lift in [§6 of the original paper](paper.pdf#page=7) so the extra reset rate is at least $n+1$. This preserves equality of all finite spectra, contributes no bounded nonzero rates from the new factor, and changes each positive-time distance by at most $e^{-(n+1)t}$ before rate normalization. Conversion to simple walks of rate one leaves all conclusions unchanged in relaxation units.

All limits extend continuously to value one at zero. For $\ast$ this follows by projection to arbitrarily many initial bits, whose point-start distances at zero approach one. The finite $c$ cases follow from $D_c(t)\ge q_c(t)$. The finite profiles are nonincreasing, converge at zero, and have a common limiting tail tending to zero. The finite-partition argument of [§6](continuity.pdf#page=7) yields uniform convergence in both time and the parameter. Indeed the limiting profiles form an equicontinuous family on each compact time interval. Away from zero this follows by the product formula and joint continuity. At zero use the common lower bound $D_\ast(t)$ by projection. The tail beyond any fixed time larger than one is common, so a single finite partition and the uniform fixed-time estimates suffice. The slow sign gives a lower bound $e^{-t}$ on the maximum distance between starts, and twice the distance to uniform tends to $e^{-t}$ at each fixed $t>1$. This proves the ratio claim.

### 5. Smaller degrees

Use the additional common factor of [Corollary 6](universality.pdf#page=10). Let $h_n,k_n,\tau_n$ be the dimension, degree and relaxation time of the lifted graphs in Step 4. Choose $n=n(m)\to\infty$ slowly enough that $h_n=o(m)$ and $k_n=o(c_m)$. Add a common walk on the other $m-h_n$ bits of degree $L=\lfloor c_m m\log 2\rfloor$ with absolute nonconstant eigenvalues at most $1/2$. Use the disjoint union of the two sets of generators, each acting only on its own coordinates.

With $\theta=k_n/(k_n+L)$ the new relaxation time is eventually $\tau_n/\theta$, since $\tau_n\ge1/2$ and the second gap is bounded below before rescaling. The second component then runs for time $t\tau_nL/k_n$ at $t$ relaxation units. Its sup norm density error is at most $2^{m-h_n}\exp(-t\tau_nL/(2k_n))=o(1)$ at every fixed $t>0$. Its nonzero rates in relaxation units diverge. Thus all profile and spectral conclusions persist, with uniform convergence again by monotonicity. This proves the existence statements.

### 6. Why logarithmic degree alone cannot suffice here

For a connected simple Cayley graph of degree $d$ on $\mathbb F_2^m$, every nonconstant character is negative on at least one generator, so the rate-one spectral gap is at least $2/d$. Suppose $d\le Cm$ on a subsequence. Choose $0<\delta<1/2$ with $C H_2(\delta)<1$, where $H_2(x)=-x\log_2 x-(1-x)\log_2(1-x)$.

At any fixed $0<t<2\delta$ in relaxation units, the mean number of steps is at most $td/2$. With probability tending to one there are at most $\delta d$ steps, because $d\ge m\to\infty$. In a group of exponent two the resulting position is a sum of at most $\delta d$ distinct generators. All such subset sums together occupy at most

```math
\sum_{j\le\delta d}\binom dj \le 2^{dH_2(\delta)}=o(2^m)
```

points. The inequality follows by weighting the sum by $\delta^j(1-\delta)^{d-j}$ and bounding that weight below by $2^{-dH_2(\delta)}$. Hence the distance tends to one on this subsequence. This contradicts a limit below one for every $t>0$, proving the degree requirement. It is specific to this property on binary groups. The [cubic example](cubic.pdf) uses different groups.

## Two more distinctions

**Mass above a density threshold.** Fix a positive time $t$ and let $f_{n,t}$ be the full finite density with respect to uniform probability $U_n$, in relaxation units. Write $q=q_c(t)$ or $q=q_\ast(t)$. For any fixed $K$ larger than the uniform bound on the slow densities at $t$,

```math
\lim_n \int (f_{n,t}-K)_+\,dU_n=q.
```

Before lifting, the uniform part in Step 2 has density at most $K$, and the remaining mass is $s_n$. For $q>0$, testing on the exceptional set $E_n$ times the slow group gives the lower bound $s_n\nu_n(E_n)-K\pi_n(E_n)\to q$. For $q=0$ the upper bound suffices. The integral is the supremum over events $A$ of the probability of $A$ minus $K U_n(A)$. It consequently changes by at most the total variation error when replacing auxiliary coordinates by uniform ones. Thus uniform integrability at each positive time holds on the compact branch and fails at every $0<t<1$ on the other branches. Compare [Theorem 5 of the original paper](paper.pdf#page=9).

**Ordered eigenvalues and heat traces.** Although every fixed rate converges, the heat traces in relaxation units diverge at every fixed $t>0$. To see this, the very same fast spectrum admits a graph with the target of fewer than $n^2$ steps, using $a_j=b_j=\mathbf 1_{\{j<n^2\}}$ in [Theorem 2](universality.pdf#page=2). At fast time $nt/2$ its distance tends to one. A set of vanishing uniform probability then carries almost all the probability, forcing the squared density norm to diverge by Cauchy–Schwarz. This norm equals the heat trace at fast time $nt$ by transitivity and reversibility. The spectrum of the full walk in relaxation units contains those fast rates multiplied by $n$. Functions of the fast factor still form an invariant subspace after the two lifts. The full trace therefore diverges as well. This explains why convergence to a spectrum with finite heat trace gives no contradiction.

---

AI-generated research note, 26 December 2026. The proof uses results of the linked drafts and is subject to their verification. No claim of human peer review or priority is made.
