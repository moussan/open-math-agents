"""Two-sided bounds for the 3D Lieb-Oxford constant, in atomic units.

The lower calculation encloses a crystal energy with integer intervals.
The upper calculation checks the constants in the analytic argument in
README.md, which uses Palsson, arXiv:2612.12980v1, as an input.
"""

import json
from fractions import Fraction as Q
from math import isqrt


def lower():
    """Enclose the BCC trial on both sides and return its 100-place floor.

    The floating crystal was also used in Left to Solve #264041.
    Here the cell volume is four and both Ewald sums use one exponential.
    """
    scale = 1 << 1000
    limit = 400

    def up(n, d):
        return -(-n // d)

    # pi = 6 arcsin(1/2). The ratio between terms is below 1/4.
    term = Q(1, 2)
    partial = Q(0)
    for j in range(250):
        partial += term
        term *= Q((2*j + 1)**2, 8*(j + 1)*(2*j + 3))
    p = (6 * scale * partial) // 1
    P = up(6 * scale * (partial + 4*term/3), 1)
    assert 3 * scale < p < P < 4 * scale

    # The exponentials are bounded by two binomial limits, with
    # outward rounding at each of the 420 squarings.
    n = 1 << 420
    a = scale - up(P, 4*n)
    b = up(4*n*scale**2, 4*n*scale + p)
    for _ in range(420):
        a = a*a // scale
        b = up(b*b, scale)
    assert 0 < a <= b < scale // 2

    direct = [0] * (limit + 1)
    dual = [0] * (limit + 1)
    side = isqrt(limit)
    for i in range(-side, side + 1):
        for j in range(-side, side + 1):
            for k in range(-side, side + 1):
                d = i*i + j*j + k*k
                if 0 < d <= limit and i % 2 == j % 2 == k % 2:
                    direct[d] += 1
                if 0 < 4*d <= limit and (i + j + k) % 2 == 0:
                    dual[4*d] += 1
    assert direct[3] == 8 and direct[4] == 6 and dual[8] == 12

    # Enclose the sum of the direct and reciprocal terms in 2e.
    lo = hi = 0
    e = E = scale
    for q in range(1, limit + 1):
        e, E = e*a // scale, up(E*b, scale)
        if direct[q]:
            # The integral of exp(-x t^2) from 0 to 1, x = pi q / 4,
            # equals exp(-x) times a positive series.
            t = T = g = G = scale
            for j in range(1, 1201):
                den = 2 * (2*j + 1) * scale
                t = t*q*p // den
                T = up(T*q*P, den)
                g += t
                G += T
            G += up(T, 2)  # all subsequent term ratios are < 1/3
            inv = isqrt(scale**2 // q)
            lo += direct[q] * (inv - up(E*G, scale))
            hi += direct[q] * (inv + 1 - e*g // scale)
        if dual[q]:
            d = q // 4
            lo += dual[q] * (e*scale // (d*P))
            hi += dual[q] * up(E*scale, d*p)
    hi += up(54 * (limit**2 + 4*limit + 6) * scale, 1 << limit)
    assert 0 < lo < hi < 2*scale

    # The BCC value is 4**(1/3) times the energy magnitude.
    # Compare cubed rational endpoints exactly at the decimal cutoff.
    digits = 10**100
    left, right = 0, 2 * digits
    while right - left > 1:
        mid = (left + right) // 2
        if (2*scale*mid)**3 <= 4 * (digits * (2*scale - hi))**3:
            left = mid
        else:
            right = mid
    assert (2*scale*left)**3 <= 4 * (digits * (2*scale - hi))**3
    assert (2*scale*right)**3 > 4 * (digits * (2*scale - lo))**3
    return Q(left, digits)


def _lo_pi_upper():
    """Alternating sums in Machin's identity with the indicated parities."""
    def partial(d, n):
        return sum(Q((-1)**j, (2*j+1)*d**(2*j+1)) for j in range(n))
    return 16*partial(5, 61) - 4*partial(239, 60)


def root_up(x):
    """Rational upper square root for the oscillation estimate."""
    scale = 10**6
    k = isqrt((x * scale**2) // 1) + 1
    assert Q(k, scale)**2 >= x
    return Q(k, scale)


def loss(t):
    # The good set uses the full oscillation on a ball of radius 2.42 R.
    # The two endpoints may be as far apart as 4.84 R.
    b = Q(292, 100)
    lo, hi = 1-t, 1+t
    long = 2 + root_up(8 * Q(484, 100) * t)
    short = root_up(Q(8)) + root_up(8*t)
    c = 1/hi - 1/(3*lo**2)
    assert c > 0 and 0 < t <= Q(1, 10)
    f = (b*hi/lo)**3 * max(long, short)**2 / (c**2 * t**3)
    return f // 1 + 1


def _lo_gap():
    z = Q(987, 1000)
    u = z**3
    assert Q(39, 40)**3 <= u <= Q(993, 1000)**3
    a, lo = Q(9994, 10000), Q(9, 10)
    D2, D = 2*a*a, Q(1414, 1000)
    k0, k1 = Q(11293, 10000), Q(113, 100)
    assert D2 < D**2 and D2*lo**2 > 1
    assert 1+D < Q(242, 100) and 1 + (2-lo)/lo < Q(242, 100)
    assert k0**2 < Q(4, 25)*D2**3 < k1**2
    flux = Q(1, 5)
    assert (1-k0*lo**3)/3 < flux
    assert (k1-1)/3 + 1/(5*lo**2*D2) < flux
    transport = 4*flux*(1 + D/lo)**3 / (lo*k0)

    # Use both site radii in the pair distance threshold.
    cut1, cut2 = Q(3, 4), Q(92, 100)
    ball1, shift, ball2 = Q(16, 100), Q(8, 100), Q(79, 1000)
    assert 0 < cut1 < cut2 < a < 1
    assert cut1 + shift + ball1 < 1 and D-shift+ball1 < Q(3, 2)
    assert cut2 + ball2 < 1 and D+ball2 < Q(3, 2)
    assert D2-cut2**2 < Q(108, 100)**2
    assert 1-cut2**2 < Q(40, 100)**2
    assert Q(108, 100)+Q(40, 100) < Q(3, 2)
    assert max(1/ball1**3, (1-cut1**2/a**2)/ball2**3, 1/(2*a*(1-a))) < 900
    g = (1-z)**2*(2+z)/2
    overlap = 6*Q(3, 2)**3*900/(lo**10*g*g*k0*u)

    # Charge the loss of packing weight at each oscillation level.
    levels = [Q(j, 2000) for j in range(28, 201)]
    assert levels[-1] == 1-lo
    variation = lo**3 * loss(levels[-1])
    for t, v in zip(levels, levels[1:]):
        variation += ((1-t)**3-(1-v)**3)*loss(t)

    # Single-charge comparison from S4--S6 and a second difference of B.
    M = Q(9, 20)*(Q(8, 6)*z**6 - Q(15, 7)*z**7 +
                  Q(10, 9)*z**9 - Q(3, 11)*z**11)
    assert M > 0
    grad = 6*z*z/M
    h = Q(3, 1000)
    s = u+h
    assert u > 0 and s+h < 1
    curvature = 1+Q(4, 3)*(1-s)
    penalty = 36/(h*h*(1-s)**2)
    tau = Q(1, 1000)
    p = (1-levels[0])**3-1/(k0*u)-tau
    assert p > 0
    j_cost = (variation + transport**2/(4*tau))*grad + p*penalty
    delta = p*curvature / max(200*j_cost, overlap)
    assert Q(48, 10**15) < delta < Q(9, 10)
    return delta


def upper():
    """Return an exact rational upper endpoint in atomic units."""
    value = (Q(9, 10)-_lo_gap())**3 * 4 * _lo_pi_upper()/3
    scale = 10**40
    low, high = 0, 2*scale
    assert 0 < value < 8
    while high-low > 1:
        mid = (low+high)//2
        if Q(mid, scale)**3 >= value:
            high = mid
        else:
            low = mid
    result = Q(high, scale)
    assert result**3 >= value
    assert result < Q('1.4507927586148196725599718483680000768869')
    return result


def decimal(q, places):
    value, remainder = divmod(q * 10**places, 1)
    assert remainder == 0 and value >= 0
    integer, digits = divmod(value, 10**places)
    return f"{integer}.{digits:0{places}d}"


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    lo, hi = lower(), upper()
    assert Q("1.444230751526970063601369256780") < lo < hi
    print(json.dumps({"interval": [decimal(lo, 100), decimal(hi, 40)]}))
