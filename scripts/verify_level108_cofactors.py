"""Check local cofactor signs, ideal parity, and sharp endpoints."""

from fractions import Fraction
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

    ideal_parity = [0, 1] + [0] * (limit - 1)
    squarefree_sign = [0, 1] + [0] * (limit - 1)
    prime_divisors = [0] * (limit + 1)
    for p in range(2, limit + 1):
        if any(p % r == 0 for r in range(2, isqrt(p) + 1)):
            continue
        for n in range(p, limit + 1, p):
            prime_divisors[n] += 1
        if p in (2, 3):
            expected = (0, 0)
        else:
            roots = sum(pow(u, 3, p) == 2 for u in range(p))
            expected = (1 - roots, 1 if p % 3 == 1 else -1)
        if p > 3:
            # The ideal-parity local polynomial is 1 + a(p)t + t².
            # Descending order keeps this multiplication local to one prime.
            local_sign = 0
            if p % 3 == 1:
                local_sign = -2 if pow(2, (p - 1) // 3, p) == 1 else 1
            for n in range(limit // p, 0, -1):
                ideal_parity[n * p] += a[p] * ideal_parity[n]
                if n * p * p <= limit:
                    ideal_parity[n * p * p] += ideal_parity[n]
                squarefree_sign[n * p] += local_sign * squarefree_sign[n]
        power = p
        for coefficient in expected:
            if power <= limit:
                assert c[power] == coefficient, (p, power, c[power], coefficient)
            power *= p
        while power <= limit:
            assert c[power] == 0, (p, power)
            power *= p

    square_convolution = [0] * (limit + 1)
    for u in range(1, isqrt(limit) + 1):
        for n in range(1, limit // (u * u) + 1):
            square_convolution[n * u * u] += c[u] * a[n]
    assert square_convolution == ideal_parity
    for d in range(1, limit + 1):
        squarefree = all(d % (k * k) for k in range(2, isqrt(d) + 1))
        assert squarefree_sign[d] == (c[d] if squarefree else 0), d
        if squarefree:
            assert c[d] * (-1) ** prime_divisors[d] == a[d], d

    # exp(B(t)) is rational at every endpoint of the comparable-prime ranges.
    profile = Fraction(1)
    first_level = Fraction(24025, 1729)
    mixed_level = first_level / 37
    second_level = mixed_level * 43**2
    for n in range(2, 49):
        profile *= Fraction(n) ** a[n]
        if 31 <= n < 37:
            assert profile == first_level
        elif 37 <= n < 43:
            assert profile == mixed_level
        elif 43 <= n < 49:
            assert profile == second_level
    assert first_level > 8 and Fraction(1, 4) < mixed_level < 1 and second_level > 256

    assert [(n, a[n]) for n in range(2, 13) if a[n]] == [(7, -1)]
    partial = list(accumulate(c))
    for twice_y in range(2, 2 * limit + 1):
        # On d > y/13 the sole logarithmic weight is log 7.
        coefficient = 0
        for d in range(twice_y // 26 + 1, twice_y // 2 + 1):
            coefficient += c[d] * sum(a[2 : twice_y // (2 * d) + 1])
        assert coefficient == partial[twice_y // 26] - partial[twice_y // 14]
    print(f"Verified local factors and both parity identities through {limit}, plus sharp endpoints.")


if __name__ == "__main__":
    check()
