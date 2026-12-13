"""Packed heights and rational enclosures used by the 29/100 verifier."""

from fractions import Fraction as F
from functools import cache


CAP = F(139, 500)
A0_LOWER = F("0.2763932")
M_FLOOR = F(3, 11)
RATIO = 43


@cache
def exp_bounds(x: F) -> tuple[F, F]:
    """Enclose exp(-x) by consecutive Taylor polynomials."""
    assert x >= 0
    term = total = F(1)
    for k in range(1, 32):
        term *= -x / k
        total += term
    return total, total - term * x / 32


def mean_exp_lower(x: F) -> F:
    """Lower bound the uniform mean of exp on [0, x]."""
    assert x >= 0
    term = total = F(1)
    for k in range(1, 17):
        term *= x / (k + 1)
        total += term
    return total


def exp_lower(x: F) -> F:
    if x <= 0:
        return exp_bounds(-x)[0]
    term = total = F(1)
    for k in range(1, 17):
        term *= x / k
        total += term
    return total


def packed_height(t: F, cap: F = CAP) -> F:
    growth = 1 + t
    inverse = 1 / cap
    power = F(1)
    k = 1
    while inverse > power * growth * (1 + 2 * t):
        power *= growth
        k += 1
    if inverse <= power * (1 + 2 * t + 2 * t * t):
        return k + F(3, 2) - cap * power * (4 * t * t + 5 * t + 2) / (2 * t)
    return k + 2 - cap * power * growth**3 / t


def negative_mean_bound(gap: F, cap: F = CAP) -> F:
    left, right = 1000, 10000
    assert packed_height(F(left, 10000), cap) > gap
    while right - left > 1:
        middle = (left + right) // 2
        if packed_height(F(middle, 10000), cap) > gap:
            left = middle
        else:
            right = middle
    t = F(left, 10000)
    assert packed_height(t, cap) > gap
    return 1 / t


def step_certificate() -> tuple[F, F, F]:
    g0 = (5 - 11 * CAP) / 2
    assert packed_height(F(1)) == g0
    count = 1000
    shift = (2 - g0) / count
    lam = F("0.17")
    slope = F("0.803")
    for index in range(count):
        left = g0 + index * shift
        right = left + shift
        b = negative_mean_bound(right)
        variance = ((1 + CAP) * right**2 + 4 * CAP * right * b + 2 * CAP * b**2) / (1 - CAP)
        assert variance <= 4 + 36 * (left - g0), (index, "variance")
        assert lam * b < 1
        transform = (1 - CAP)**2 / (1 - CAP + lam * (left + CAP * b)) + CAP / (1 - lam * b)
        exponent = -F("0.112") + slope * (left - g0)
        assert transform <= exp_lower(exponent), (index, "transform")
    assert 4 - 36 * g0 < 0
    assert -F("0.112") - slope * g0 < 0
    variance_per_m = (4 + 36 * (1 - g0)) / M_FLOOR
    decay_per_m = (F("0.112") - slope * (1 - g0)) * M_FLOOR
    return variance_per_m, decay_per_m, lam * M_FLOOR


def large_step_certificate() -> tuple[F, F, F]:
    tau = F("0.28")
    assert exp_bounds(1 + tau)[0] > CAP
    g0 = (5 - 11 * CAP) / 2
    eta = 1 - g0
    assert (4 / tau**2 - 4) / (2 - g0) > 36
    variance_at_half = (4 + 4 * eta / tau**2) / (2 - g0)
    u = F("0.61")
    phi = F("0.90")
    assert exp_bounds(u + phi * u**2)[1] < 1 - u
    lambda_per_m = u * tau / 4
    rate = lambda_per_m * (1 - phi * u * tau * variance_at_half / 2)
    return 2 * variance_at_half, rate, lambda_per_m


def tail_certificate(variance: F, decay: F, lam: F, stop: F,
                     cap: F = CAP, ratio: F = F(RATIO), lower: F = F("1.28")) -> None:
    assert exp_bounds(lower)[0] > cap
    # Below stop use the quantile and density-variance comparisons.
    cells = (stop - lower) * 1000
    assert cells.denominator == 1
    for index in range(cells.numerator):
        left = lower + F(index, 1000)
        right = left + F(1, 1000)
        pl_lo, pl_hi = exp_bounds(left)
        pr_lo, pr_hi = exp_bounds(right)
        n_lower = left - 1 + pl_lo
        n_upper = right - 1 + pr_hi
        d_lower = 1 - 2 * left * pl_hi - pl_hi**2
        strengthened = (d_lower + n_lower * pr_lo * (1 - pl_hi)
                        + (1 - pl_hi)**2 * pr_lo * (4 - 3 * pl_hi) / 12)
        assert n_lower > 0 and d_lower > 0
        assert (variance * n_upper)**2 < ratio**2 * d_lower * strengthened, left
    # Above stop the logarithmic comparison only improves.
    assert decay * ratio > 1
    u_lower = lam * ratio * (1 - exp_bounds(stop)[1])
    exponent = stop - decay * ratio * (stop - 1)
    assert exponent > 0
    assert exp_bounds(exponent)[0] * mean_exp_lower(u_lower) > 1


def final_budget(cap: F = CAP, ratio: F = F(RATIO), l_charge: F = F(3, 4),
                 u_charge: F = F(1, 2), limit: F = F(97, 100)) -> F:
    assert 5 * A0_LOWER**2 - 5 * A0_LOWER + 1 > 0
    assert A0_LOWER < cap < F(1, 2)
    s_lo, s_hi = 2 * A0_LOWER, 2 * cap
    d_hi = 1 - 5 * (1 - s_hi)**2
    r_hi = d_hi / s_lo
    l_hi = 2 * s_hi / 7
    for _ in range(4):
        assert 2 * s_lo - r_hi > 0
        r_hi = d_hi / (2 * s_lo - r_hi)
    for _ in range(7):
        assert 3 * s_lo - 1 - 3 * l_hi > 0
        l_hi = d_hi / (3 * s_lo - 1 - 3 * l_hi)
    p_lo = s_lo - cap
    assert r_hi < p_lo
    c_r = 2 * s_lo - r_hi
    c_l = 3 * s_lo - 1 - 3 * l_hi
    c_u = 2 * (1 - s_hi - l_hi)
    beta = 1 / (1 - r_hi / p_lo)
    assert min(c_r, c_l, c_u) > 0
    assert beta < 3
    assert ratio * M_FLOOR > 3 - beta
    ratio_r = (F(3, 2) * ratio + (3 + beta) / (2 * M_FLOOR)) / c_r
    ratio_l = (l_charge * ratio + F(7, 4) / M_FLOOR) / c_l
    ratio_u = (u_charge * ratio + F(1, 2) / M_FLOOR) / c_u
    value = 3 * (cap - A0_LOWER) / M_FLOOR + d_hi * max(ratio_r, ratio_l, ratio_u)
    assert value < limit
    return value


if __name__ == "__main__":
    tail_certificate(*step_certificate(), F("2.1"))
    tail_certificate(*large_step_certificate(), F(4))
    final_budget()
    print("Exact rational checks passed for 139/500, with contradiction budget below 97/100.")
