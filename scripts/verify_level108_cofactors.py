"""Check the reciprocal Euler factors and the sharp cofactor endpoints."""

from itertools import accumulate
from math import isqrt


def eta_coefficients(limit):
    # The leading q accounts for both eta multipliers.
    a = [0, 1] + [0] * (limit - 1)
    for level in (6, 18):
        for exponent in range(level, limit, level):
            for n in range(limit, exponent, -1):
                a[n] -= a[n - exponent]
    return a


def check():
    limit = 1024
    a = eta_coefficients(limit)
    c = [0, 1] + [0] * (limit - 1)
    for d in range(1, limit + 1):
        for n in range(2, limit // d + 1):
            c[d * n] -= c[d] * a[n]

    for p in range(2, limit + 1):
        if any(p % r == 0 for r in range(2, isqrt(p) + 1)):
            continue
        if p in (2, 3):
            expected = (0, 0)
        else:
            roots = sum(pow(u, 3, p) == 2 for u in range(p))
            expected = (1 - roots, 1 if p % 3 == 1 else -1)
        power = p
        for coefficient in expected:
            if power <= limit:
                assert c[power] == coefficient, (p, power, c[power], coefficient)
            power *= p
        while power <= limit:
            assert c[power] == 0, (p, power)
            power *= p

    assert [(n, a[n]) for n in range(2, 13) if a[n]] == [(7, -1)]
    partial = list(accumulate(c))
    for twice_y in range(2, 2 * limit + 1):
        # On d > y/13 the sole logarithmic weight is log 7.
        coefficient = 0
        for d in range(twice_y // 26 + 1, twice_y // 2 + 1):
            coefficient += c[d] * sum(a[2 : twice_y // (2 * d) + 1])
        assert coefficient == partial[twice_y // 26] - partial[twice_y // 14]
    print(f"Verified local factors through {limit} and integral and half-integral endpoints.")


if __name__ == "__main__":
    check()
