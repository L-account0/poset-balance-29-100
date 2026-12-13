"""Independent arithmetic audit of the legacy helpers used at 29/100.

Run with python3 -B audit_poset_029_helpers.py. The legacy routines are
subjects of comparisons. Their results never supply a reference bound.
"""

from bisect import bisect_left
from fractions import Fraction as F
from functools import cache
from math import factorial

import verify_poset_0278 as old
import verify_poset_02784 as steps
import verify_poset_peak_ratio as ratio
import verify_poset_peak_path as path

P, G0, TAU, RHO = map(F, (".29", ".905", ".237", "26.5"))
START, STOP = F("1.237"), F("2.7")
M0, END = F("1.2"), F("2.75")


def packed_mean(t, p=P):
    # BFT packed masses, not the closed form or its branch selection.
    mass = p * t
    positive = [mass]
    rest = 1 - p - mass
    while rest >= mass * (1 + 2*t):
        mass *= 1 + t
        positive.append(mass)
        rest -= mass
    if rest <= mass:
        positive.append(rest)
    else:
        positive.extend(((rest + mass)/2, (rest - mass)/2))
    assert min(positive) >= 0 and sum(positive) == 1 - p
    return sum(i * x for i, x in enumerate(positive, 1)) - p/t


def heights():
    values = []
    for i in range(250, 10001):
        t = F(i, 10000)
        value = packed_mean(t)
        assert old.packed_height(t, P) == value, i
        values.append(-value)
    assert all(x < y for x, y in zip(values, values[1:]))
    assert -values[-1] == G0 and -values[6400-250] == F("1.001291")
    assert len(path.THRESHOLDS) == 10
    for (i, j), n in path.THRESHOLDS.items():
        assert -values[n*100-250] > j - G0*i
    # Both joins, exactly and on either side, at additional admissible caps.
    for t in (F(1, 3), F(3, 5), F(1)):
        for k in (5, 9):
            for x in (1 + 2*t, 1 + 2*t + 2*t*t):
                for shift in (-1, 0, 1):
                    p = 1/((1+t)**(k-1)*x + F(shift, 10**9))
                    assert 0 < p <= P
                    assert old.packed_height(t, p) == packed_mean(t, p)
    print(f"{len(values)} packed heights, 10 thresholds, 36 join tests")
    return values


def series(x, degree, offset=0):
    # Horner evaluation of sum x^j/(j+offset)!.
    a = F(1, factorial(degree + offset))
    for j in reversed(range(degree)):
        a = a*x + F(1, factorial(j + offset))
    return a


@cache
def survival(x):
    # Reciprocal of a positive series, with omitted terms bounded geometrically.
    assert 0 <= x < 26
    lo = series(x, 24)
    hi = lo + x**25 / factorial(25) / (1 - x/26)
    assert old.exp_bounds(x) == (series(-x, 31), series(-x, 32))
    return 1/hi, 1/lo


def mixtures(g, b, lam=None):
    # Return the exponential comparison and the first-atom comparison.
    # z is the positive mass, m the conditional mean on that half.
    z = 1-P
    m = (g+P*b)/z
    atom = P/b
    h = z-atom
    excess = z*(m-1)/h
    assert h > 0 and excess > 0 and b >= 1
    if lam is None:
        neg = 2*P*b*b - g*g
        # For K = 1 + Geo(excess), E[K(K+1)] = 2(1+excess+excess^2).
        return (neg + 2*z*m*m, neg + 2*atom + 2*h*(1+excess+excess**2))
    assert 0 < lam*b < 1
    neg = P/(1-lam*b)
    u = 1/(1+lam)
    geo = u/(excess - (excess-1)*u)
    return neg + z/(1+lam*m), neg + u*(atom + h*geo)


def upper(g, b, lam=None):
    basic, refined = mixtures(g, b, lam)
    return min(basic, max(refined, mixtures(g, F(1), lam)[1]))


def slope(g):
    return ((g/TAU)**2 - F(7, 2))/(g-G0)


def cells(values):
    grid = []
    for i in range(2798):
        l = G0 + F(i, 500)
        r = l + F(1, 500)
        # Largest strict witness by insertion in the *full* mass table.
        j = bisect_left(values, -r) - 1
        assert 0 <= j < len(values)-1 and -values[j] > r >= -values[j+1]
        b = F(10000, 250+j)
        assert ratio.negative_mean(r) == b
        grid.append((l, r, b))
    assert grid[-1][0] < 1+2*END <= grid[-1][1]
    return grid


def tail_grid(k):
    worst = 0
    for i in range(1237, 2700):
        l, r = F(i, 1000), F(i+1, 1000)
        # Only monotonicity of N and d is needed for the endpoint choices.
        pl, ph = survival(l)
        ql, qh = survival(r)
        n0, n1 = l-1+pl, r-1+qh
        d = 1-ph*(2*l+ph)
        extra = ql*(1-ph)*(n0 + (1-ph)*(4-3*ph)/12)
        assert min(n0, d, extra) > 0
        fraction = (k*n1/RHO)**2 / (d*(d+extra))
        assert fraction < 1, i
        worst = max(fraction, worst)
    print(f"1463 tail cells, squared ratio / rho^2 < {int(worst*10**8)+1}/10^8")


def tail(rate, ell):
    assert rate*RHO > 1
    x = STOP - rate*RHO*(STOP-1)
    assert x >= 0
    # Check the helper on the exact arguments used by the original code.
    arg = ell*RHO*(1-series(-STOP, 32))
    assert old.mean_exp_lower(arg) == series(arg, 16, 1)
    # Independent comparison via F(u)=(exp(u)-1)/u.
    u = ell*RHO*(1-survival(STOP)[1])
    assert u > 0 and (series(u, 20)-1)*survival(x)[0] > u


def main():
    assert (ratio.CAP, ratio.G0, ratio.TAU, ratio.RHO, ratio.B0, ratio.STOP,
            ratio.M0, ratio.END) == (P, G0, TAU, RHO, START, STOP, M0, END)
    assert path.CAP == P and path.FLOOR == G0
    assert survival(START)[0] > P > survival(1+P)[1]
    grid = cells(heights())
    g = 1+2*M0
    count = 0
    for left, right, b in grid:
        if left >= g:
            break
        v = upper(right, b)
        assert steps.variance_bound(right, b, P) == v
        assert max(right**2, v) <= F(7, 2)+slope(g)*(left-G0)
        count += 1
    k = (F(7, 2)+F(".107")*slope(g))/M0
    tail_grid(k)
    low, checks = M0, 0
    assert len(ratio.BANDS) == 10
    for row in ratio.BANDS:
        high, lam, intercept, coeff = map(F, row)
        assert high > low and min(lam, intercept, coeff) > 0
        for left, right, b in grid:
            if left >= 1+2*high:
                break
            q = upper(left, b, lam)
            assert steps.transform_bound(left, b, lam, P) == q
            x = coeff*(left-G0)-intercept
            assert old.exp_lower(x) == series(x, 16 if x > 0 else 31)
            # A separate degree-19 odd truncation is a lower bound for either sign.
            assert max(q, 1/(1+lam*max(1, left))) <= series(x, 19)
            checks += 1
        rate, ell = low*(intercept-F(".098")*coeff), low*lam
        if low == M0:
            old.tail_certificate(k, rate, ell, STOP, P, RHO, START)
        tail(rate, ell)
        low = high
    assert low == END
    u = F(".68")
    assert survival(u+u*u)[1] < 1-u
    g = 1+2*END
    ell = u*TAU*END/g
    tail(ell*(1-u*TAU*(F(7, 2)+F(".098")*slope(g))/g), ell)
    print(f"{len(grid)} gap cells, {count} variance and {checks} transform checks")
    print("All seven imported helpers passed at 29/100, including 11 tail comparisons.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    main()
