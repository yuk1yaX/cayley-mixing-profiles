"""Exact examples for the smooth counterexample. Python 3.9+, no dependencies."""
from fractions import Fraction as F
from itertools import product
from math import prod

from spectra import check, rates, tv, walsh


def constants():
    # log(3/2) = 2 atanh(1/5). Bound the tail by a geometric series.
    x = F(1, 5)
    lower = sum(2*x**j/j for j in range(1, 22, 2))
    upper = lower + 2*x**23/(23*(1-x*x))
    check(3*lower > 1 and 2*upper < F(5, 6), "two times")
    exponent = 2*upper / (100*(1-2*upper))
    q_lower = 1 - exponent
    check(q_lower > F(19, 20), "smooth profile lower bound")
    z = F(2, 3)
    b1, b2 = (1-z)/2, (1-z*z)/2
    check(1-b2+b1 == F(8, 9) < q_lower, "early distance bound")
    # With r=exp(-t)<1/2, S<=6r^6 and 2S<r/2 on t>=1.
    check(12*F(1, 2)**5 < F(1, 2), "exact tail")
    print("Rational bounds: 2h < 5/6 < 1 < 3h and D(2h) > 19/20 > 8/9.")


def parity_example():
    # Dihedral group of order eight, x = r^i s^j encoded as 2*i+j.
    # The sign is (-1)^i. E and O are symmetric but do not commute.
    group = range(8)

    def mul(x, y):
        a, b = divmod(x, 2)
        c, d = divmod(y, 2)
        return 2*((a + (-1)**b*c) % 4) + (b ^ d)

    def conv(f, g):
        v = [F(0)]*8
        for x, y in product(group, repeat=2):
            v[mul(x, y)] += f[x]*g[y]
        return v

    even = lambda x: (x//2) % 2 == 0
    pi = F(1, 8)
    z = F(2, 3)
    residual = [F(2, 3), F(1, 6), F(0), F(1, 6)] + [F(0)]*4
    mu = [F(3, 4)*(F(5, 24) if even(i) else F(1, 24)) +
          residual[i]/4 for i in group]
    check(sum(mu) == 1, "unit mass")
    E = [p*even(i) for i, p in enumerate(mu)]
    O = [x-y for x, y in zip(mu, E)]
    V = conv(E, O)
    Vrev = conv(O, E)
    check(V != Vrev, "the order of multiplication is nontrivial")
    check(all(V[i] == Vrev[next(j for j in group if mul(i, j) == 0)]
              for i in group), "inversion")
    powers = [[F(1)]+[F(0)]*7]
    for _ in range(18):
        powers.append(conv(powers[-1], mu))
    for n in range(1, 7):
        check(sum(abs(p-pi) for p in powers[3*n]) == z**(3*n),
              "saturated powers")
    odd2 = [p*(not even(i)) for i, p in enumerate(powers[2])]
    odd3 = [p*(not even(i)) for i, p in enumerate(powers[3])]
    check(odd2 == [x+y for x, y in zip(V, Vrev)], "odd decomposition")
    check(all(x <= y <= sum(O)*pi for x, y in
              zip(conv(Vrev, V), conv(odd3, O))), "convolution domination")
    check(sum(x*x for x in V)/pi <= sum(O), "squared norm of V")
    check(sum(x*x for x in odd2)/pi <= 4*sum(O), "squared norm on odd coset")
    check(tv([p/pi for p in powers[2]]) <= F(8, 9), "early-time conclusion")
    print("Dihedral example: noncommuting even and odd measures, six saturated powers.")

def nested_resets():
    # Three blocks of 1, 2 and 3 bits. Vary the individual biases
    # independently of the rates to test the algebra of the mixture.
    sizes = (1, 2, 3)
    survival = (F(9, 10), F(3, 5), F(4, 7))
    biases = (F(1, 5), F(3, 7), F(5, 6))
    blocks = tuple(i for i, size in enumerate(sizes) for _ in range(size))
    group = range(1 << len(blocks))

    def active(x):
        return [i for bit, i in enumerate(blocks) if (x >> bit) & 1]

    mixture = [F(0)]*len(group)
    for first in range(4):
        prob = prod(survival[:first])
        if first < 3:
            prob *= 1-survival[first]
        for x in group:
            density = prod(1 + (-1)**((x >> bit) & 1)*biases[i]
                           for bit, i in enumerate(blocks) if i < first)
            mixture[x] += prob*density

    transform = []
    for x in group:
        last = max(active(x), default=-1)
        transform.append(prod(survival[:last+1])*prod(biases[i] for i in active(x)))
    check(walsh(transform) == mixture, "suffix mixture and transform")
    # Independently derive the generator spectrum with the rates from Section 4.
    a = [F(i, 4) for i in (1, 2, 3)]
    b = [F(0)]+[1/(100*(1-x)) for x in a]
    flip = [3/(4*x) for x in a]  # ceil(3 log 2) = 3
    jumps = [F(0)]*len(group)
    for bit, i in enumerate(blocks):
        jumps[1 << bit] += flip[i]
    for i in range(3):
        step = 1 << sum(sizes[:i])
        for x in range(0, len(group), step):
            jumps[x] += (b[i+1]-b[i])*F(step, len(group))
    spectrum = rates(jumps)
    for x in group:
        expected = b[max(active(x), default=-1)+1]+2*sum(flip[i] for i in active(x))
        check(spectrum[x] == expected, "suffix generator")
    print("Nested resets: mixture, Walsh inversion and all 64 generator rates agree.")


if __name__ == "__main__":
    constants()
    parity_example()
    nested_resets()
