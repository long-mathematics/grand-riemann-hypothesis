#!/usr/bin/env python3
"""Certify the second Riesz sum and the inverse-square integral on 7 < X <= 65536.

The companion analytic bound applies for X >= 65536. All computations
below are integer or rational operations, including the logarithm bounds.
"""

from fractions import Fraction
from math import isqrt


CUTOFF = 65536
SCALE = 10**16
TERMS = 20


def chi12(n: int) -> int:
    return (0, 1, 0, 0, 0, -1, 0, -1, 0, 0, 0, 1)[n % 12]


def eta_coefficients(limit: int) -> list[int]:
    """Use the signed theta expansion of eta(6z) eta(18z)."""
    coeffs = [0] * (limit + 1)
    for m in range(1, isqrt(4 * limit) + 1, 2):
        sign = chi12(m)
        if sign:
            for v in range(1, isqrt((4 * limit - m * m) // 3) + 1, 2):
                coeffs[(m * m + 3 * v * v) // 4] += sign * chi12(v)
    return coeffs


def log_ratio_bounds(p: int, q: int) -> tuple[int, int]:
    """Enclose SCALE * log(p/q) for q <= p <= 2q via 2*atanh(z)."""
    assert 0 < q <= p <= 2 * q
    a, b = p - q, p + q
    power_num, power_den = a, b
    lower = 0
    for j in range(TERMS):
        lower += (2 * SCALE * power_num) // ((2 * j + 1) * power_den)
        power_num *= a * a
        power_den *= b * b
    # Each floor loses less than one unit. The scaled series tail is
    # at most 3*SCALE*(1/3)^(2*TERMS+1) < 1, since z=a/b <= 1/3.
    assert 3 * SCALE < 3 ** (2 * TERMS + 1)
    return lower, lower + TERMS + 1


def verify() -> None:
    coeffs = eta_coefficients(CUTOFF)
    assert coeffs[1] == 1 and not any(coeffs[2:7]) and coeffs[7] == -1
    low_two, high_two = log_ratio_bounds(2, 1)
    moment0 = moment1 = moment2 = 0
    inverse_moment = 0
    minimum, location = None, None
    integral_minimum, integral_location = None, None
    for h in range(2, CUTOFF):
        a = coeffs[h]
        if a:
            k = h.bit_length() - 1
            low, high = log_ratio_bounds(h, 2**k)
            # Signed lower bound for SCALE * b_h, b_h = -a(h) log(h).
            weight = -a * (k * high_two + high if a > 0 else k * low_two + low)
            inverse_moment += weight // h
            moment0 += weight
            moment1 += weight * h
            moment2 += weight * h * h
        if h < 8:  # On (7,8], b_7=log(7) is the sole contributing atom.
            continue
        # Quadratic Bernstein coefficients on X=h+u, 0<=u<=1. Replacing
        # each b_m by its lower bound decreases its term b_m*(X-m)^2.
        left = h * h * moment0 - 2 * h * moment1 + moment2
        middle = h * (h + 1) * moment0 - (2 * h + 1) * moment1 + moment2
        right = (h + 1) ** 2 * moment0 - 2 * (h + 1) * moment1 + moment2
        smallest = min(left, middle, right)
        if smallest <= 0:
            raise ArithmeticError(f"Nonpositive Bernstein coefficient on [{h},{h+1}]")
        lower_bound = Fraction(smallest, SCALE * (h + 1) ** 2)
        if minimum is None or lower_bound < minimum:
            minimum, location = lower_bound, h
        # I(T) = sum b_n (1/n - 1/T) is monotone on each unit interval.
        # Include both endpoints; the atom at h+1 has weight zero there.
        for endpoint in (h, h + 1):
            value = Fraction(inverse_moment * endpoint - moment0, SCALE * endpoint)
            if endpoint >= 9:
                assert value > Fraction(1, 28)
            if integral_minimum is None or value < integral_minimum:
                integral_minimum, integral_location = value, endpoint
    assert integral_minimum > Fraction(1, 30)
    print(f"I(T) >= {integral_minimum} for 8 <= T <= {CUTOFF}"
          f" (smallest endpoint certificate at {integral_location}).")
    print(f"R_2(X) > 0 on (7, {CUTOFF}].")
    print(f"Uniform lower bound on [8, {CUTOFF}]: {minimum} (interval at {location}).")


if __name__ == "__main__":
    verify()
