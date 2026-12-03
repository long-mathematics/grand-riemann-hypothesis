"""Verify the nine ideal-pair identities and the two rational endpoint bounds."""

from argparse import ArgumentParser
from fractions import Fraction
from math import isqrt, prod


def class_counts(a, b, c, limit):
    """Count ideals via half the representations by the reduced form [a,b,c]."""
    assert 4 * a * c - b * b == 23
    counts = [0] * (limit + 1)
    radius = isqrt(4 * a * limit // 23)
    for y in range(-radius, radius + 1):
        # 4aQ=(2ax+by)^2+23y^2 gives both endpoints without rounding.
        width = isqrt(4 * a * limit - 23 * y * y)
        lower = -((width + b * y) // (2 * a))
        upper = (width - b * y) // (2 * a)
        for x in range(lower, upper + 1):
            n = a * x * x + b * x * y + c * y * y
            if n:
                counts[n] += 1
    assert all(count % 2 == 0 for count in counts)
    return [count // 2 for count in counts]


def dirichlet_product(left, right, limit):
    coefficients = [0] * (limit + 1)
    for m in range(1, limit + 1):
        if left[m]:
            for n in range(1, limit // m + 1):
                coefficients[m * n] += left[m] * right[n]
    return coefficients


def equal_norm_product(left, right, limit):
    coefficients = [0] * (limit + 1)
    for ramified_norm in (1, 23):
        for content in range(1, isqrt(limit // ramified_norm) + 1):
            scale = content * content * ramified_norm
            for n in range(1, limit // scale + 1):
                coefficients[scale * n] += left[n] * right[n]
    return coefficients


def check_classes(limit):
    classes = [class_counts(*form, limit) for form in
               ((1, 1, 6), (2, 1, 3), (2, -1, 3))]
    assert classes[1] == classes[2]
    for c in range(3):
        for d in range(3):
            paired = equal_norm_product(classes[(c - d) % 3],
                                        classes[(c + d) % 3], limit)
            ordinary = dirichlet_product(classes[c], classes[d], limit)
            if paired != ordinary:
                n = next(n for n in range(1, limit + 1) if paired[n] != ordinary[n])
                raise AssertionError(f"Class pair {(c, d)} disagrees at norm {n}")
    print(f"All nine ordered ideal-class identities verified through norm {limit:,}.")


def check_strip():
    def has_root(prime):
        return any((x**3 - x - 1) % prime == 0 for x in range(prime))

    def local(t):
        return (1 + t + t * t) / (1 - t)**2

    cycle_primes = [3, 13, 29, 31, 41]
    assert not any(has_root(p) for p in [2, *cycle_primes])
    assert all(has_root(p) for p in (5, 7, 11))
    denominators = [4, 22, 57, 62, 87]
    assert all(p**6 < d**5 for p, d in zip(cycle_primes, denominators))
    lower_product = prod(local(Fraction(1, d)) for d in denominators)
    assert lower_product == Fraction(16719487380817, 5437173305088)
    assert local(-Fraction(1, 2)) * lower_product > 1
    leading = local(-Fraction(1, 4)) * local(Fraction(1, 9))
    log_tail = 3 / (1 - Fraction(1, 169)) / 12
    assert leading == Fraction(1183, 1600) and log_tail == Fraction(169, 672)
    assert leading / (1 - log_tail) < 1
    print("The twisted Euler product exceeds 1 at 6/5 and is below 1 at 2.")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--limit", type=int, default=10_000)
    args = parser.parse_args()
    if args.limit < 1:
        parser.error("--limit must be positive")
    check_classes(args.limit)
    check_strip()
