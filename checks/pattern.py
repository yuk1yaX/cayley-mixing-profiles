"""Elementary checks of the pattern, small modes and numerical margins.

The asymptotic assertions in fixed-degree.pdf are proved analytically.
"""
from fractions import Fraction as F
from itertools import product
from math import factorial


def check(ok, name):
    if not ok:
        raise AssertionError(name)


def centered(x, p):
    return (x+p//2) % p-p//2


def dot(a, b):
    return sum(x*y for x, y in zip(a,b))


def mv(rows, u):
    return tuple(dot(row,u) for row in rows)


def rank_mod_p(H, p):
    """Row rank of the character pattern over its prime field."""
    rows = [list(row) for row in H]
    rank = 0
    for j in range(p):
        pivot = next((i for i in range(rank,p) if rows[i][j] % p), None)
        if pivot is None:
            continue
        rows[rank], rows[pivot] = rows[pivot], rows[rank]
        inv = pow(rows[rank][j], -1, p)
        for i in range(rank+1,p):
            m = rows[i][j]*inv
            rows[i] = [(a-m*b) % p for a,b in zip(rows[i],rows[rank])]
        rank += 1
    return rank


def pattern(p):
    chi = [-1]*p
    chi[0] = 0
    for j in range(1,p):
        chi[j*j % p] = 1
    H = [tuple(chi[(i-s) % p] for i in range(p)) for s in range(p)]
    check(all(sum(row) == 0 for row in H), "zero row sums")
    check(rank_mod_p(H,p) == (p+1)//2, "rank of pattern")
    for A in (H,list(zip(*H))):
        for i,row in enumerate(A):
            for j,other in enumerate(A):
                check(dot(row,other) == p*(i == j)-1, "Gram identity")
    return H


def integer_lift(H, y):
    p = len(y)
    check(sum(y) % p == 0, "integral mean")
    a = sum(y)//p
    v = mv(zip(*H), y)
    r = centered(v[0], p)
    check(all((x-r) % p == 0 for x in v), "common fractional part")
    u = tuple((x-r)//p for x in v)
    check(tuple(a+x for x in mv(H,u)) == y, "lift equality")
    Q = a*a+dot(u,u)
    check(dot(y,y) == p*Q-sum(u)**2, "energy equality")
    check(p*Q <= 4*dot(y,y), "energy inequality")
    return a,u


def all_modes(p):
    H = pattern(p)
    images, codes = set(), set()
    min_support = p+1
    for h in product(range(p), repeat=p):
        y = tuple(centered(t,p) for t in mv(H,h))
        if not any(y) and any(h):
            min_support = min(min_support, sum(v != 0 for v in h))
        if y not in images:
            images.add(y)
            codes.add(integer_lift(H,y))
    check(min_support >= (p+3)//2, "kernel support")
    check(len(codes) == len(images), "injectivity")
    print(f"p={p}: {p**p} frequencies, {len(images)} images, support >= {(p+3)//2}")


def atan_bounds(q):
    s = sum(F((-1)**j, (2*j+1)*q**(2*j+1)) for j in range(16))
    return s, s+F(1,33*q**33)


def positive_exp(x, n=96):
    # Taylor sum and a geometric bound on the tail.
    check(0 < x < n, "Taylor range")
    s = sum(x**k/factorial(k) for k in range(n+1))
    return s, s+x**(n+1)/factorial(n+1)/(1-x/(n+2))


def constants():
    a,b = atan_bounds(5)
    c,d = atan_bounds(239)
    pi_lo, pi_hi = 16*a-4*d, 16*b-4*c
    check(3 < pi_lo < pi_hi < 4, "Machin enclosure")
    eps, theta, gamma = F(1,10**5), F(1,10**5), F(1,200)
    mid = (1-eps)*(1-4*theta)*(1-(8*pi_hi*theta)**2/12)
    check(mid >= 1-gamma/4 and gamma < F(1,80), "intermediate energies")
    lower = 1/positive_exp(pi_hi**2/F(9,10)**2)[1]-F(1,10**8)
    check(lower > F(4,10**6), "critical lower bound")
    # j^2 >= 1+3(j-1) for all j>=1.
    def theta_upper(x):
        t = 1/positive_exp(x)[0]
        return t/(1-t**3)
    short_range = 200*theta_upper(F(98,100)*pi_lo**2/F(67,100)**2)
    cursor = theta_upper(4*pi_lo**2)
    check(short_range < F(1,10**7) and cursor < F(1,10**15), "upper sums")
    check(short_range+cursor+F(1,10**8) < F(1,10**6), "postcritical upper bound")
    print("Rational bounds verified: critical > 4e-6, postcritical < 1e-6.")


if __name__ == "__main__":
    for p in (3,5,7,11,13,17,19,23,29,31):
        H = pattern(p)
        for shift in range(p):
            h = [(s*s+shift*s+1) % p for s in range(p)]
            integer_lift(H,tuple(centered(t,p) for t in mv(H,h)))
    print("Checked the rank and both Gram identities for ten odd primes through 31.")
    for p in (3,5):
        all_modes(p)
    constants()
