"""Exact finite checks of the transformations in universality.tex."""
from collections import Counter
from fractions import Fraction as F
from itertools import permutations, product
from math import comb, factorial

from spectra import check, tv, walsh


def compressed_pair():
    # Positive density with seven one-bit and nine two-bit Fourier terms.
    # One extra bit of uniform padding suffices for the replacement.
    p = F(1, 16)
    terms = []
    for count, eigen in [(7, p), (9, p*p)]:
        remaining = count
        while remaining:
            width = (remaining+1).bit_length()-1
            terms.append((width, eigen))
            remaining -= (1 << width)-1
    size = 1 << sum(width for width, _ in terms)
    cost = sum(eigen for _, eigen in terms)
    check(cost < 1, "finite weight bound")
    singles = [1 << i for i in range(7)]
    pairs = [x | y for x in singles for y in singles if x < y][:9]
    active = [1 + p*sum(sign(x, y) for y in singles)
              + p*p*sum(sign(x, y) for y in pairs) for x in range(size)]
    fast = [1-cost]*size
    start = 0
    for width, eigen in terms:
        for x in range(size):
            if not (x >> start) % (1 << width):
                fast[x] += eigen*(1 << width)
        start += width
    check(min(fast) >= 1-cost, "density minorization")
    target = Counter({1: 1, p: 7, p*p: 9, 0: size-17})
    for density in (active, fast):
        check(Counter(x/size for x in walsh(density)) == target, "fast spectrum")
    check(tv(active) > tv(fast), "distinct finite profiles")
    print(f"Fast replacement on {size} states: TV = {tv(active)} vs {tv(fast)}.")


def mul32(x, y):
    # Polynomial basis of F_32 modulo X^5 + X^2 + 1.
    v = 0
    while y:
        if y & 1:
            v ^= x
        x <<= 1
        if x & 32:
            x ^= 0b100101
        y >>= 1
    return v


def sign(a, b):
    return (-1)**(bin(a & b).count("1"))


def law_metrics(spec, degree, k):
    # Raising the integer adjacency eigenvalues counts ordered k-step paths.
    # Keep the factor of the group order in the inverse transform.
    raw = walsh([x**k for x in spec])
    size = len(raw)
    denominator = degree**k
    check(sum(raw) == size*denominator and min(raw) >= 0, "path counts")
    check(all(x % size == 0 for x in raw), "integral path counts")
    d = F(sum(abs(x-denominator) for x in raw), 2*size*denominator)
    s = 1-F(min(raw), denominator)
    return d, s, raw


def lifted_list(steps, base):
    # R=4 and N=32. Each of the 24 permutations is used once.
    r, n = 4, 32
    orders = list(permutations(range(r)))
    m = len(orders)
    tags = range(1, m+1)
    h = r*n
    size = base*n*h
    degree = m*h
    points = [0]*size
    for z, sigma in zip(tags, orders):
        for w, j in product(range(n), range(r)):
            v = sigma[j] ^ (mul32(z, w) % r)
            idx = ((steps[j]*n+z)*n+w)*r+v
            check(idx != 0 and not points[idx], "simple generators")
            points[idx] = 1
    spec = walsh(points)
    check(spec[0] == degree and max(map(abs, spec[1:])) < degree, "connected")
    check(set(steps) == set(range(base)), "full support")
    # Predict the adjacency spectrum from only the base eigenvalues,
    # without using the order of the list. A random balanced +/- pattern
    # has a hypergeometric overlap with the plus signs of a base character.
    extra_zeros = n*base*((h-1)-m*(r-1))
    expected = Counter({0: extra_zeros})
    tag_spec = walsh([int(z in tags) for z in range(n)])
    base_spec = walsh([steps.count(i) for i in range(base)])
    for lam in base_spec:
        expected.update(s*lam*(h//r) for s in tag_spec)
        plus = (lam+r)//2
        for common in range(r//2+1):
            arrangements = (comb(plus, common)*comb(r-plus, r//2-common)
                            * factorial(r//2)**2)
            if not arrangements:
                continue
            value = (4*common-2*plus)*(h//r)
            for orientation in (1, -1):
                expected[value*orientation] += arrangements*(r-1)*(n//2)
    check(expected == Counter(spec), "complete spectral formula")
    metrics = []
    for k in (1, 2, 3, 4):
        d, s, counts = law_metrics(spec, degree, k)
        d0, s0, projected = law_metrics(base_spec, r, k)
        for x in range(base):
            mass = sum(counts[x*n*h:(x+1)*n*h])
            check(F(mass, size*degree**k) == F(projected[x], base*r**k),
                  "projected power")
        if k <= 2:
            check(counts[n*h] == 0, "vertex missed at zero, one and two")
        if k >= 2:
            check(d0 <= d <= d0+F(n-m, n)+F(1, m), "TV lift")
        if k >= 3:
            check(min(counts) > 0, "three-step coverage")
            check(s0 <= s <= s0+F((n-m)**2+n, m*m), "separation lift")
        metrics.append((d, s))
    return Counter(spec), metrics


def lifts():
    check(all({mul32(a, b) for b in range(32)} == set(range(32))
              for a in range(1, 32)), "finite field")
    for base, word in ((2, (0, 0, 0, 1)), (4, (0, 1, 2, 3))):
        records = [lifted_list(s, base) for s in (word, word[::-1])]
        check(records[0][0] == records[1][0], "permuted lifts")
        print(f"Lift on {base*4096} states: degree 3072, diameter 3, "
              f"full spectrum and four powers verified.")


def shared_mark():
    # Small blocks of order 4,4,2,2 with different thresholds.
    # Compute the complete k-step law by conditioning on the maximum mark.
    sizes = (4, 4, 2, 2)
    cuts = (F(1), F(1, 4), F(1), F(3, 4))
    r = F(1, 8)
    levels = sorted({F(0), *cuts})
    states = list(product(*[range(q) for q in sizes]))
    spectrum = []
    for x in states:
        active = [a for v, a in zip(x, cuts) if v]
        spectrum.append(min(active, default=1)*r**len(active))
    for k in range(1, 7):
        density = [F(0)]*len(states)
        for low, high in zip(levels, levels[1:]):
            mass = high**k-low**k
            for i, x in enumerate(states):
                contribution = mass
                for v, a, q in zip(x, cuts, sizes):
                    if a >= high:
                        contribution *= 1+r**k*(q*(v == 0)-1)
                density[i] += contribution
        check(density == walsh([x**k for x in spectrum]), "shared-mark transform")
        check(min(density) == density[-1], "common minimum")
    print("Shared marks: full 64-state laws and a common minimum through step six.")


if __name__ == "__main__":
    compressed_pair()
    lifts()
    shared_mark()
