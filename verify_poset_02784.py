"""One-step variance and transform bounds used by the 29/100 verifier."""

from fractions import Fraction as F

from verify_poset_0278 import (
    M_FLOOR,
    exp_bounds,
    exp_lower,
    final_budget,
    negative_mean_bound,
    packed_height,
    tail_certificate,
)


CAP = F(174, 625)
RATIO = F(69, 2)
VAR_INTERCEPT = F("3.45")
G0 = (5 - 11 * CAP) / 2
ETA = 1 - G0


def variance_bound(gap: F, upper_mean: F, p: F = CAP) -> F:
    exponential = ((1 + p) * gap**2 + 4 * p * gap * upper_mean
                   + 2 * p * upper_mean**2) / (1 - p)
    endpoints = []
    for b in (F(1), upper_mean):
        h = 1 - p - p / b
        c = gap + p * b + p - 1
        endpoints.append(2 * gap + 2 * p * b + 2 * c**2 / h + 2 * p * b**2 - gap**2)
    return min(exponential, max(endpoints))


def transform_bound(gap: F, upper_mean: F, lam: F, p: F = CAP) -> F:
    assert lam * upper_mean < 1
    exponential = (1 - p)**2 / (1 - p + lam * (gap + p * upper_mean)) + p / (1 - lam * upper_mean)
    endpoints = []
    for b in (F(1), upper_mean):
        h = 1 - p - p / b
        c = gap + p * b + p - 1
        endpoints.append((p / b + h**2 / (h + lam * c)) / (1 + lam) + p / (1 - lam * b))
    return min(exponential, max(endpoints))


def check_band(m_left: F, m_right: F, slope_var: F, lam: F,
               intercept: F, slope: F, tail_start: F) -> None:
    intervals = 2000
    width = (1 + 2 * m_right - G0) / intervals
    assert VAR_INTERCEPT - slope_var * G0 < 0
    assert -intercept - slope * G0 < 0
    for index in range(intervals):
        left = G0 + index * width
        right = left + width
        negative_mean = negative_mean_bound(right, CAP)
        v = variance_bound(right, negative_mean)
        q = transform_bound(left, negative_mean, lam)
        if right >= 1:
            v = max(v, right**2)
            q = max(q, 1 / (1 + lam * max(left, 1)))
        assert v <= VAR_INTERCEPT + slope_var * (left - G0), (m_left, index, "variance")
        assert q <= exp_lower(-intercept + slope * (left - G0)), (m_left, index, "transform")
    tail_certificate((VAR_INTERCEPT + slope_var * ETA) / m_left,
                     (intercept - slope * ETA) * m_left, lam * m_left, tail_start,
                     CAP, RATIO, F("1.277"))


def check_large_m() -> None:
    tau = F("0.278")
    m = F("0.70")
    g = 1 + 2 * m
    assert exp_bounds(1 + tau)[0] > CAP
    assert F("0.276") <= CAP and exp_bounds(F("1.288"))[1] < CAP
    assert 2 * F("0.288") * (F("0.288") / F("0.276") - 1) < F("0.03")
    assert g > 2 * G0
    slope = (g**2 / tau**2 - VAR_INTERCEPT) / (g - G0)
    assert slope > 40
    variance = VAR_INTERCEPT + ETA * slope
    u, phi = F("0.66"), F("0.97")
    assert exp_bounds(u + phi * u**2)[1] < 1 - u
    lam_per_m = u * tau * m / g
    rate = lam_per_m * (1 - phi * u * tau * variance / g)
    tail_certificate(variance / m, rate, lam_per_m, F(4), CAP, RATIO, F("1.277"))


if __name__ == "__main__":
    assert (1 - CAP)**2 > F(1, 2)
    assert packed_height(F(1), CAP) == G0
    assert G0 + 2 * CAP - 1 > 0
    bands = (
        (M_FLOOR, ".29", "26.4", ".22", ".1353", ".866", "1.9"),
        (".29", ".33", "27.5", ".21", ".1320", ".872", "2"),
        (".33", ".40", "30", ".19", ".1255", ".824", "2.3"),
        (".40", ".52", "34", ".17", ".1178", ".911", "2.6"),
        (".52", ".70", "40", ".14", ".1035", ".799", "3"),
    )
    for band in bands:
        check_band(*map(F, band))
    check_large_m()
    final_budget(CAP, RATIO, F(5, 8), F(3, 4), F("0.994"))
    print("Exact rational step, tail and budget certificates passed for 174/625.")
