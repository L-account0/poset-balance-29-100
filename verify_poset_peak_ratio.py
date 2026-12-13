"""Rational checks for a reversal bound from the second label at maximum displacement."""

from fractions import Fraction as F
from verify_poset_0278 import (
    exp_bounds, exp_lower, mean_exp_lower, packed_height, tail_certificate,
)
from verify_poset_02784 import transform_bound, variance_bound


CAP = F(".29")
G0 = F(".905")
TAU = F(".237")
A = F("3.5")
M0 = F("1.2")
END = F("2.75")
RHO = F("26.5")
B0 = F("1.237")
STOP = F("2.7")
ETA_VAR = F(".107")
ETA_LOG = F(".098")
BANDS = [
    # upper M, transform parameter, intercept magnitude, slope
    ("1.24", ".0572", ".0463",  ".1431"),
    ("1.29", ".0554", ".0450",  ".1400"),
    ("1.35", ".0526", ".04295", ".1263"),
    ("1.43", ".0500", ".0410",  ".1190"),
    ("1.53", ".0470", ".0388",  ".1103"),
    ("1.65", ".0434", ".0360",  ".0978"),
    ("1.82", ".0402", ".03355", ".0923"),
    ("2.05", ".0364", ".0306",  ".0848"),
    ("2.35", ".0322", ".02725", ".0748"),
    ("2.75", ".0280", ".02385", ".0651"),
]


def negative_mean(gap):
    lo, hi = 250, 10000
    while hi - lo > 1:
        mid = (hi + lo) // 2
        if packed_height(F(mid, 10000), CAP) > gap:
            lo = mid
        else:
            hi = mid
    assert packed_height(F(lo, 10000), CAP) > gap
    return F(10000, lo)


def slope(g):
    return (g*g / TAU**2 - A) / (g - G0)


def verify_tail(rate, ell):
    assert RHO * rate > 1
    u = RHO * ell * (1 - exp_bounds(STOP)[1])
    exponent = STOP - RHO * rate * (STOP - 1)
    assert exponent >= 0
    assert exp_bounds(exponent)[0] * mean_exp_lower(u) > 1


def main():
    assert (1 - CAP)**2 > F(1, 2)
    assert packed_height(F(1), CAP) == G0
    assert G0 + 2*CAP - 1 > 0
    assert B0 == 1 + TAU and exp_bounds(B0)[0] > CAP
    assert exp_bounds(1 + CAP)[1] < CAP
    for b, eta in ((B0, ETA_VAR), (STOP, ETA_LOG)):
        assert 1 - G0 + G0 * (1 - G0) / (RHO * M0 * (b - 1)) <= eta
        assert 1 <= G0 + eta < F("1.02")
    first_g = 1 + 2*M0
    assert first_g > 2*G0 and slope(first_g) * G0 > A
    k = (A + ETA_VAR * slope(first_g)) / M0

    # One grid covering every allowed step for the bounded-M bands.
    grid = []
    left = G0
    while left < 1 + 2*END:
        right = left + F(".002")
        b = negative_mean(right)
        if left < first_g:
            v = max(variance_bound(right, b, CAP), right**2)
            assert v <= A + slope(first_g) * (left - G0)
        grid.append((left, b))
        left = right

    lower_m = M0
    for row in BANDS:
        upper_m, lam, intercept, coefficient = map(F, row)
        assert lower_m < upper_m and min(lam, intercept, coefficient) > 0
        for left, b in grid:
            if left >= 1 + 2*upper_m:
                break
            q = max(transform_bound(left, b, lam, CAP), 1/(1 + lam*max(1, left)))
            assert q <= exp_lower(-intercept + coefficient*(left - G0)), (row, left)
        correction = (G0 + intercept/coefficient) * (1-G0)/(RHO*M0*(STOP-1))
        assert 1-G0 + correction <= ETA_LOG
        rate = lower_m * (intercept - ETA_LOG * coefficient)
        ell = lower_m * lam
        if lower_m == M0:
            tail_certificate(k, rate, ell, STOP, CAP, RHO, B0)
        verify_tail(rate, ell)
        lower_m = upper_m
    assert lower_m == END

    # Large-M centered cumulant bound with phi = 1.
    g = 1 + 2*END
    u = F(".68")
    assert exp_bounds(u + u*u)[1] < 1 - u
    ell = u * TAU * END / g
    rate = ell * (1 - u * TAU * (A + ETA_LOG*slope(g)) / g)
    verify_tail(rate, ell)
    print(f"Verified ratio {RHO}, {len(BANDS)} finite bands and the infinite tail.")


if __name__ == "__main__":
    main()
