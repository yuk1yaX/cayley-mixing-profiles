"""Finite diagnostics and analytic error brackets for the reset example.

The finite calculation exploits the binomial counts of the number of plus
signs. Displayed diagnostics are floating-point approximations only.
"""
from math import comb, exp, expm1, log, log1p, sqrt, fsum, isclose


def need(ok, label):
    if not ok:
        raise ArithmeticError(label)


def bias(m, t):
    return exp(-t*(log(m)-sqrt(log(m)))/2)


def cube_distance(m, t):
    u = bias(m,t)
    # Conditional on no reset, the first bit is zero. On that half, the
    # unconditional stationary masses are half of a fair binomial distribution.
    def overlaps():
        for k in range(m+1):
            uniform = comb(m,k)/(2**m)
            lr = k*log1p(u)+(m-k)*log1p(-u)
            yield uniform*exp(min(lr,-log(2)))
    return exp(-t)*(1-fsum(overlaps()))


def curve(t):
    return exp(-t)*(1 if t <= 1 else .5)


def error(m_log, t):
    # For t<=1 the two Chebyshev tails have sum <=8/(m*u*u).
    # For t>1 use (1+u*u)^m <= exp(m*u*u).
    z = exp((1-t)*m_log+t*sqrt(m_log))
    if t <= 1:
        return exp(-t)*min(.5,8/z)
    return .5*exp(-t)*min(1,sqrt(expm1(min(1,z))))


def direct(m,t):
    p = (1+bias(m,t))/2
    overlap = 0.
    for i in range(1 << m):
        k = bin(i).count('1')
        overlap += min(1/2**(m+1),p**k*(1-p)**(m-k))
    return exp(-t)*(1-overlap)


if __name__ == "__main__":
    for m in range(3,11):
        for t in (.2,.8,1.,1.4,3.):
            need(isclose(cube_distance(m,t), direct(m,t), abs_tol=5e-13), "enumeration")
    print("Direct cube enumeration and binomial formula agree on 40 cases.")
    print("m     d(0.75)       d(1)          d(1.5)")
    times = (.75,1.,1.5)
    for m in (4,16,64,256,1024):
        values = [cube_distance(m,t) for t in times]
        for t,v in zip(times,values):
            need(abs(v-curve(t)) <= error(log(m),t)+1e-11, "profile bound")
        print(f"{m:<5}", "  ".join(f"{v:.10f}" for v in values))
    print("limit", "  ".join(f"{curve(t):.10f}" for t in times))
    print("Right limit at t=1:", f"{.5/exp(1):.10f}")
    for t in times:
        need(error(400,t)<1e-7, "large-m bracket")
    print("At log(m)>=400 the three analytic error bounds are below 1e-7.")
