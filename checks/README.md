# Verification guide

Run the following commands from the repository root. All five programs use Python's standard library and no network access. They exit with an error if a test fails. [results.txt](results.txt) records a run with Python 3.9.12. The final floating-point digit of a diagnostic may vary by platform.

~~~sh
python -B checks/profiles.py
python -B checks/spectra.py
python -B checks/pattern.py
python -B checks/continuity.py
python -B checks/universality.py
~~~

## The reset walk

[profiles.py](profiles.py) checks the direct formula from §2 of [the original paper](../paper.pdf). Conditional on no global reset, the first bit stays at zero and the number of positive signs has binomial parameters $m$ and $(1+u)/2$. At each count we take the smaller of this mass and half the corresponding fair binomial mass. The sum is the overlap. Multiply one minus the overlap by $e^{-t}$.

For small dimensions the code also enumerates individual states. The large-dimension diagnostic uses the theoretical upper bounds on the absolute error

$$
e^{-t}\min\left(\tfrac12,\frac8{mu^2}\right)\quad(0<t\le1),\qquad
\frac{e^{-t}}2\min\left(1,\sqrt{\exp(mu^2)-1}\right)\quad(t>1).
$$

The first uses two Chebyshev tails and the fixed-bit projection. The second uses the chi-squared bound. Working with the logarithm of the dimension in this diagnostic avoids materializing a huge state space. These decimal diagnostics are not interval certificates.

## Exact spectra and finite distances

[spectra.py](spectra.py) uses integer Walsh transforms and rational arithmetic.

1. It computes the rates of the two 32-state graphs both by dot products and by Walsh inversion. The rate per edge is one. At time $(\log 2)/2$ the multipliers are powers of $1/2$.
2. It builds the two character sets in §4 with $L=4$, $Q=8$, $c=1$. It constructs the rates on the group from those sets and transforms the rates back. The spectrum has multiplicities $1,28,4067$ at $0,4,5$. The probability densities at $\log 2$ are checked against equation (6). The increment laws are also used to verify the eigenvalue change under Poisson averaging.
3. It constructs four actual lifts using the tagged generators from equation (8). It compares the full Walsh spectra with the binomial multiplicity formula in §6 and checks simplicity and connectivity. The two lifted 32-state examples have 8,192 vertices each.

## The fixed-degree construction

[pattern.py](pattern.py) checks the algebraic pattern on ten odd primes through 31. It computes both Gram matrices and the ranks over the prime fields. For primes 3 and 5 it enumerates all lamp-frequency vectors of a single class, checks the support bound, and performs the lift in equation (3) of [the companion paper](../fixed-degree.pdf) for every possible image.

The same script verifies the numerical margins in §6 and equations (11)–(12) using rational enclosures. Machin's formula for $\pi$ uses alternating-series bounds. For $e^x$ with $0<x<96$, a positive Taylor sum gives a lower bound. The remaining terms are bounded by a geometric series beginning at the first omitted term. To bound $\sum_{j\ge1} e^{-a j^2}$ we use $j^2\ge1+3(j-1)$.

Small primes are tests of identities. They are far below the graph sizes used in the asymptotic proof. No finite test checks the universal quantifier over times or orders.

## Smooth compactness obstruction

[continuity.py](continuity.py) encloses $\log(3/2)$ by the series for twice the inverse hyperbolic tangent of $1/5$, then checks the rational inequalities on [pages 3 and 5](../continuity.pdf#page=3).

- On the dihedral group of order eight, the script uses a symmetric probability whose restrictions to the two sign classes do not commute under convolution. It checks the saturation identity for six powers of the three-step law and tests the order-sensitive convolution bound, the squared density estimates and the final inequality. This is a discrete algebra test. It does not assume a continuous-time embedding of the example.
- For three small blocks it compares the complete law obtained from the earliest reset index with an inverse Walsh transform. It also checks all generator eigenvalues with the rates in §4. The block dimensions are reduced to 1, 2 and 3 for enumeration.

## Cospectrality and cutoff

[universality.py](universality.py) tests the two transformations and the shared-mark calculation in [the universality paper](../universality.pdf).

- A weighted example on 256 points has seven eigenvalues $1/16$ and nine $1/256$ outside the constant and zero modes. The script replaces each multiplicity by a sum of terms $2^d-1$ and compares the entire spectrum of the resulting law with the original by direct transformation.
- In the lift, $R=4$, $N=32$, $M=24$. The script uses all permutations on four letters and represents the field of order 32 modulo $X^5+X^2+1$. The projection keeps the two low coefficients. For each of two base groups, the script explicitly constructs two differently ordered lifts. It checks the complete adjacency spectrum against a count based only on the base eigenvalues. For a list with $u$ plus signs, a balanced test with $i$ of its plus signs among them has correlation sum $4i-2u$. There are $\binom{u}{i}\binom{R-u}{R/2-i}((R/2)!)^2$ permutations giving that overlap.
- The first four powers count ordered paths exactly. The test checks diameter three, projection, and both distance estimates on their specified ranges. These small lifts test the formulas. They are not the asymptotic family, and distinct orderings need not yield nonisomorphic graphs.
- A four-coordinate model checks the law computed from the maximum of the shared marks against the character formula through step six.

## Optional figures

[figure.py](figure.py) plots the exact limiting formulas in Theorems 2 and 4. It uses Matplotlib, tested with version 3.5.1. Run it with Python to regenerate [the figure](../profiles.png). It is independent of the verification scripts.

[comparison.py](comparison.py) regenerates [the comparison figure](../comparison.png). The right panel plots the two Poisson probabilities in the proof of Theorem 1 with $n=24$. These are analytic targets, with uniform approximation error at most $1/n$ for the graphs selected there.

For the left panel put $r=e^{-t}$ and use $q$ from [the smooth proof](../continuity.pdf#page=4). Averaging out $F_t$ in equation (5) gives the lower bound $L=\max(q,(q+(1-q)r)/2)$ by concavity of the minimum. The overlap change is at most $(1-q)$ times the variation distance of the law with density $F_t$ from uniform. The product formula for the second moment gives

$$
0\le D(t)-L\le\frac{1-q}2\sqrt{\exp\left(r^{12}\frac{r^2(1+r^2)}{(1-r^2)^3}\right)-1}.
$$

At and after time one the exact value is $r/2$. The two bounds differ by less than 0.001 at the plotted sample points. The rendering uses ordinary floating-point arithmetic. The proof of the strict inequalities is independent of this graphic.
