"""Exact finite tests for Sections 4-7. Standard library only."""
from collections import Counter
from fractions import Fraction as F
from math import comb


def check(test, label):
    if not test:
        raise AssertionError(label)


def walsh(a):
    """Unnormalized character sums for a binary group indexed by bit strings."""
    a = list(a)
    n = len(a)
    check(n > 0 and n & (n-1) == 0, "size must be a power of two")
    k = 1
    while k < n:
        for i in range(0, n, 2*k):
            for j in range(i, i+k):
                a[j], a[j+k] = a[j]+a[j+k], a[j]-a[j+k]
        k *= 2
    return a


def rates(weights):
    hat = walsh(weights)
    return [hat[0]-v for v in hat]


def tv(density):
    check(min(density) >= 0 and sum(density) == len(density), "invalid density")
    return F(sum(abs(u-1) for u in density), 2*len(density))


def small_pair():
    base = [1, 2, 4, 8, 16, 3]
    for extra, numerator in [([12, 21], 860), ([5, 30], 870)]:
        S = base+extra
        lam = rates([int(i in S) for i in range(32)])
        # Direct dot products independently of the Walsh butterfly.
        k = [sum(bin(i & s).count("1") % 2 for s in S) for i in range(32)]
        check(lam == [2*x for x in k], "generator rates")
        check([k.count(i) for i in range(7)] == [1,0,3,8,7,8,5], "32-point spectrum")
        p = walsh([F(1, 2**j) for j in k])
        check(tv(p) == F(numerator, 4096), "32-point TV distance")
        print(f"32 states, generators {S}: TV = {numerator}/4096")


def comparison_pair():
    # m=1, L=4 and Q=8, rate multiplier c=1. Evaluate at log 2.
    L, Q, n = 4, 8, 8**4
    dense = set(range(L, L*Q))
    dispersed = {a*Q**i for i in range(L) for a in range(1, Q)}
    x, y = F(1, 16), F(1, 32)
    for name, S in [("A", dense), ("B", dispersed)]:
        z = walsh([int(i in S) for i in range(n)])
        check(len(S) == 28 and min(z) >= -4, "character set")
        jump = [0]+[F(5+z[i], n) for i in range(1, n)]
        check(min(jump[1:]) > 0, "positive rates")
        lam = rates(jump)
        check(Counter(lam) == {0: 1, 4: 28, 5: 4067}, "cospectrality")
        density = walsh([F(1, 2**int(r)) for r in lam])
        formula = [1-y+(x-y)*z[i]+(n*y if i == 0 else 0) for i in range(n)]
        check(density == formula, "equation (6)")
        check([w/n for w in rates(density)] ==
              [1-F(1, 2**int(r)) for r in lam], "Poisson eigenvalues")
        delta = tv(density)
        if name == "A":
            check(delta <= x, "type A bound")
            rare = [i for i in range(n) if i % (L*Q) == 0]
            check(sum(density[i] for i in rare)/n >= x*(1-F(1, Q)), "type A event")
        else:
            C = 1-L*x+(L-1)*y
            for i in range(n):
                rare = any((i//Q**j) % Q == 0 for j in range(L))
                check(density[i] >= C and (rare or density[i] == C), "type B support")
        print(f"4096 states, type {name}: spectrum 0^1 4^28 5^4067, TV = {delta}")


def lifted_spectrum(increments, dimension):
    size = 1 << dimension
    R = len(increments)
    generators = [h*size for h in range(1, 1 << R)]
    generators += [size*(1 << i)+g for i, g in enumerate(increments)]
    check(len(set(generators)) == len(generators) and 0 not in generators, "simple lift")
    actual = [0]*(size << R)
    for gen in generators:
        actual[gen] = 1
    spec = Counter(rates(actual))
    base = Counter(rates([increments.count(i) for i in range(size)]))
    check(base[0] == 1, "connected base")
    expected = base.copy()
    for k in range(R+1):
        expected[(1 << R)+2*k] += size*comb(R,k)-base[2*k]
    check(spec == expected and spec[0] == 1, "tagged lift")
    return spec


if __name__ == "__main__":
    small_pair()
    comparison_pair()
    for steps in ([1, 1, 2, 2, 3, 4], [1, 2, 4, 5, 5, 7]):
        lifted_spectrum(steps, 3)
    spectra = [lifted_spectrum([1, 2, 4, 8, 16, 3]+pair, 5)
               for pair in ([12, 21], [5, 30])]
    check(spectra[0] == spectra[1], "unweighted comparison")
    print("Four lifts checked, including a cospectral pair on 8192 vertices.")
