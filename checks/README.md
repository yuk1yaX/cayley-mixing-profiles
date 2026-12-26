# Verification guide

Run the following commands from the repository root. All three programs use Python's standard library and no network access. They exit with an error if a test fails. [results.txt](results.txt) records a run with Python 3.9.12. The final floating-point digit of a diagnostic may vary by platform.

~~~sh
python -B checks/profiles.py
python -B checks/spectra.py
python -B checks/pattern.py
~~~

## The reset walk

[profiles.py](profiles.py) checks the direct formula from §2 of [the main paper](../paper.pdf). Conditional on no global reset, the first bit stays at zero and the number of positive signs has binomial parameters $m$ and $(1+u)/2$. At each count we take the smaller of this mass and half the corresponding fair binomial mass. The sum is the overlap. Multiply one minus the overlap by $e^{-t}$.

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

## Optional figure

[figure.py](figure.py) plots the exact limiting formulas in Theorems 2 and 4. It uses Matplotlib, tested with version 3.5.1. Run it with Python to regenerate [the figure](../profiles.png). It is independent of the verification scripts.
