"""Finite checks for cubic.tex. No simulation and no external packages."""
from fractions import Fraction as F
from itertools import combinations, permutations, product

from pattern import atan_bounds, positive_exp
from spectra import check

IDENTITY = (0, 1, 2, 3)
TRANS = tuple(tuple(b if i == a else a if i == b else i for i in IDENTITY)
              for a, b in combinations(IDENTITY, 2))
ROOT = (1, -1, 0, 0)
ZERO = (0, 0, 0, 0)
ROOTS = set(permutations(ROOT))


def compose(p, q):
    return tuple(p[i] for i in q)


def act(p, vector):
    return tuple(vector[p.index(i)] for i in IDENTITY)


def scale(c, vector):
    return tuple(c*v for v in vector)


def add(v, w):
    return tuple(x+y for x, y in zip(v, w))


def dot(v, w):
    return sum(x*y for x, y in zip(v, w))


def pure_switches():
    # D is set to one for these word identities only. The 1000-fold spacing
    # is needed in the analytic estimates. The reduced parameters give a
    # concrete finite cyclic lamp array. Its vectors are kept over Z, so
    # cancellation is checked before reducing the entries modulo p.
    C, K, p, W, q = 3, 203, 13, 406, 2
    n = W*p
    offsets = [2**i for i in range(6)]
    check(len({(i-j) % K for i, j in product(offsets, repeat=2) if i != j}) == 30,
          "ordered differences")
    chi = [0]+[-1]*(p-1)
    for i in range(1, p):
        chi[i*i % p] = 1
    pattern = {100+j: q**j for j in range(3)}
    for k in range(C):
        for i in range(1, p):
            pattern[(103+k+W*(k*p//C+i)) % n] = chi[i]
    phases = dict(zip(offsets, TRANS))

    # Entries are (lamp translation, global sign, sparse layer permutations).
    unit = ({}, 1, {})

    def multiply(a, b):
        f, s, P = a
        g, t, Q = b
        v = f.copy()
        for x, vec in g.items():
            inc = scale(s, act(P.get(x % K, IDENTITY), vec))
            v[x] = add(v.get(x, ZERO), inc)
        W0 = {j: compose(P.get(j, IDENTITY), Q.get(j, IDENTITY))
              for j in P.keys() | Q.keys()}
        return ({x: u for x, u in v.items() if u != ZERO}, s*t,
                {j: w for j, w in W0.items() if w != IDENTITY})

    def inverse(a):
        v, s, P = a
        Q = {j: tuple(w.index(i) for i in IDENTITY) for j, w in P.items()}
        return ({x: scale(-s, act(Q.get(x % K, IDENTITY), u))
                 for x, u in v.items()}, s, Q)

    def conjugate(a, b):
        return multiply(multiply(a, b), inverse(a))

    def commutator(a, b):
        return multiply(conjugate(a, b), inverse(b))

    def shift(t):
        return ({(x+t) % n: scale(c, ROOT) for x, c in pattern.items()}, -1,
                {(j+t) % K: perm for j, perm in phases.items()})

    check(multiply(shift(0), shift(0)) == unit, "involution")
    words = [commutator(shift(-x), shift(-y))
             for x in offsets for y in offsets if x != y]
    for v, s, P in words:
        check(s == 1 and set(P) <= {0} and all(x % K for x in v),
              "isolation at the target layer")
    klein = set()
    for a, b in product(words, repeat=2):
        v, s, P = commutator(a, b)
        check(not v and s == 1 and set(P) <= {0}, "pure Klein action")
        klein.add(P.get(0, IDENTITY))
    check(len(klein) == 4 and {p0[0] for p0 in klein} == set(IDENTITY),
          "transitive Klein four-group")

    pure = set(klein)
    for word in words:
        result = unit
        for perm in sorted(klein):
            simultaneous = ({}, 1, {i: perm for i in range(1, K)})
            result = multiply(result, conjugate(simultaneous, word))
        check(result == ({}, 1, word[2]), "removing translations by averaging")
        pure.add(word[2].get(0, IDENTITY))
    check(len(pure) == 12 and {act(g, ROOT) for g in pure} == ROOTS, "A4 orbit")
    directions = {add(act(g, ROOT), scale(-1, act(j, ROOT))) for g, j in product(pure, repeat=2)}
    check(ROOTS <= directions, "all root differences")
    for j in range(100, 103+C):
        for perm in pure:
            v, s, P = commutator(({}, 1, {j: perm}), shift(0))
            diff = add(act(perm, ROOT), scale(-1, ROOT))
            check(s == 1 and not P, "translation without phase")
            check(v == {x: scale(c, diff) for x, c in pattern.items()
                        if x % K == j and diff != ZERO}, "isolated translation")
    print(f"Cubic switches: 30 commutators, {len(words)**2} double commutators, "
          "all 12 directions and six roles checked.")


def second_moment():
    # A reduced cursor and one layer with a uniform signed permutation.
    # Positions 0, 2, 4 carry translations. At the other two positions
    # the switch performs a transposition and a global sign reversal.
    z = [ROOT, ZERO, (0, 1, -2, 1), ZERO, (-1, 2, 0, -1)]
    n = len(z)
    omega = [IDENTITY, TRANS[0], IDENTITY, TRANS[4], IDENTITY]
    phase = list(product((-1, 1), permutations(IDENTITY)))
    states = [(x, s, p) for x in range(n) for s, p in phase]
    nexts = {(x, s, p): (((x+1) % n, s, p), ((x-1) % n, s, p),
                         (x, -s, compose(p, omega[x]))) for x, s, p in states}
    f = {(x, s, p): s*dot(act(p, ROOT), z[x]) for x, s, p in states}
    check(all(f[nexts[u][2]] == -f[u] for u in states), "sign reversal")
    check(F(sum(x*x for x in f.values()), len(phase)) ==
          F(2, 3)*sum(dot(w, w) for w in z), "phase covariance")

    # Compute correlations directly, and independently from the reduced
    # vector walk I-G/3. All arrays are numerators with denominator 3^ell.
    correlations = []
    propagated = f.copy()
    matrix = [[ROOT if x == y else ZERO for y in range(n)] for x in range(n)]
    for ell in range(10):
        actual = F(sum(f[u]*propagated[u] for u in states), len(phase)*3**ell)
        reduced = F(sum(dot(z[x], z[y])*dot(ROOT, matrix[x][y])
                        for x, y in product(range(n), repeat=2)), 3**(ell+1))
        check(actual == reduced, "reduced covariance matrix")
        correlations.append(actual)
        propagated = {u: sum(propagated[a] for a in nexts[u]) for u in states}
        matrix = [[add(add(matrix[(x+1) % n][y], matrix[(x-1) % n][y]),
                       scale(-1, act(omega[x], matrix[x][y])))
                   for y in range(n)] for x in range(n)]

    # Exact first and second moments summed over all length-k words.
    # A switch at either of two prescribed step indices costs a factor 1/3.
    first = dict.fromkeys(states, 0)
    second = dict.fromkeys(states, 0)
    for k in range(1, 12):
        second = {u: sum(second[a] for a in nexts[u])
                  + 2*f[u]*first[nexts[u][2]] + f[u]**2*3**(k-1)
                  for u in states}
        first = {u: sum(first[a] for a in nexts[u]) + f[u]*3**(k-1) for u in states}
        actual = F(sum(second.values()), len(phase)*3**k)
        prediction = F(k, 3)*correlations[0] - F(2, 9)*sum(
            (k-1-ell)*correlations[ell] for ell in range(k-1))
        check(actual == prediction, "ordered pair contribution")
    print("Cubic variance: ten correlations and second moments through 11 steps agree.")


def constants():
    # Rational bounds for Sections 5 and 6. The confinement
    # constants are checked independently by pattern.py.
    eps0 = F(1, 10**20)
    check(96*F(11, 12)**1000 < eps0, "off-diagonal resolvent tail")
    check((1-F(43, 100)+eps0)**2 < F(1, 3) < (1-F(42, 100)-eps0)**2,
          "infinite diagonal")
    check((8*F(4, 3)**2)**2 * 72 < 121**2, "fourth moment coefficient")
    check(48+121*122 <= 122**2 and 8*(122**2+1) <= 200000, "fourth moment")
    check(9*200000 < 10**7, "interpolation")
    check(F(13, 12)**8 < 2 and 10**5*(3+2*12) < 10**7, "dyadic chaining")
    check(F(4*10**7, 10**20) < F(1, 10**8), "exception probability")
    check(F(2*10**7, 10**15)+F(1, 10**18) < F(1, 10**5), "grid margin")
    check(F(1, 10**5) + F(1, 10**18) < F(1, 800), "intermediate costs")
    # Check the sharper numerical margins on page 23 in rational arithmetic.
    a, b = atan_bounds(5)
    c, d = atan_bounds(239)
    pi_lo, pi_hi = 16*a-4*d, 16*b-4*c
    lower = 1/positive_exp(pi_hi**2/F(9, 10)**2)[1]-F(1, 10**8)
    check(lower > F(509, 10**8), "critical lower margin")
    def theta_upper(x):
        first = 1/positive_exp(x)[0]
        return first/(1-first**3)
    confined = 200*theta_upper(F(98, 100)*pi_lo**2/F(67, 100)**2)
    total = confined+F(1, 10**8)+theta_upper(4*pi_lo**2)
    check(confined < F(879, 10**10) and total < F(980, 10**10), "upper margins")
    print("Cubic constants: resolvent, spatial modulus and grid margins verified.")
    print("Cubic profile: critical > 5.09e-6, postcritical < 9.80e-8.")


def resonance_checks():
    # Reduced spacing D=1. Use a fixed range 5000, larger than 1000 log(131),
    # and compare the direct character columns with the carry equation.
    C, K, W, p, bound = 3, 203, 406, 131, 5000
    chi = [0]+[-1]*(p-1)
    for i in range(1, p):
        chi[i*i % p] = 1
    offsets = [103+j for j in range(C)]
    shifts = [j*p//C for j in range(C)]
    cases = set()
    count = 0
    for r, r2 in product(range(C), repeat=2):
        delta = offsets[r2]-offsets[r]
        for d in range(-bound, bound+1):
            if (d+delta) % K:
                continue
            for u in range(W):
                carry, u2 = divmod(u+d+delta, W)
                shift = (carry+shifts[r2]-shifts[r]) % p
                check((u2 == u and shift == 0) == (r == r2 and d == 0),
                      "no self resonance")
                cases.add((r, r2, carry))
                count += 1
    for r, r2, carry in sorted(cases):
        i = 17
        column = [chi[(i-s-shifts[r]) % p] for s in range(p)]
        shift = (carry+shifts[r2]-shifts[r]) % p
        for error in (0, 1):
            other = [(i+shift+error-s-carry-shifts[r2]) % p for s in range(p)]
            check(dot(column, [chi[t] for t in other]) == (p-1 if not error else -1),
                  "predicted resonant and off-resonant correlations")
    print(f"Cubic resonance: {count} index configurations, {len(cases)} distinct carries with offsets.")


if __name__ == "__main__":
    pure_switches()
    second_moment()
    constants()
    resonance_checks()
