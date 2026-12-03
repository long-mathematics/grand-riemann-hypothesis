#!/usr/bin/env python3
"""Check the endpoint inequalities and the sharp tail coefficient by coefficient."""
from fractions import Fraction
from math import factorial, gcd, isqrt, prod


def quadratic_counts(a, b, c, limit):
    points = [0] * (limit + 1)
    radius = isqrt(2 * limit)  # Both Q(x,y) are at least (x*x+y*y)/2.
    for y in range(-radius, radius + 1):
        for x in range(-radius, radius + 1):
            norm = a * x * x + b * x * y + c * y * y
            if 0 < norm <= limit:
                points[norm] += 1
    return points


def verify_constants():
    lower = sum(Fraction(1, factorial(k)) for k in range(10))
    upper = lower + Fraction(11, 10 * factorial(10))
    assert Fraction(2718, 1000) < lower < upper < Fraction(2719, 1000)
    sqrt2_lower = Fraction(1414, 1000)
    sqrt29_lower = Fraction(538, 100)
    assert sqrt2_lower ** 2 < 2 and sqrt29_lower ** 2 < 29
    b_lower = 2 * (1 - 1 / sqrt2_lower) / upper
    assert b_lower > Fraction(21, 100)
    for m, shift, divisor, threshold in [
        (13, 1, 1, Fraction(51, 1000)),
        (29, 13, sqrt29_lower, Fraction(2, 1000)),
    ]:
        q = Fraction(m + 1, m) ** 3 / lower
        bound = 2 * m ** 3 / (lower ** (m - shift) * (1 - q) * divisor)
        assert 0 < q < 1 and bound < threshold
    assert Fraction(2, 1000) < Fraction(12, 169)


def prime_factors(limit):
    factors = [[] for _ in range(limit + 1)]
    for p in range(2, limit + 1):
        if not factors[p]:
            for m in range(p, limit + 1, p):
                factors[m].append(p)
    return factors


def good_primes(pmax):
    return [p for p in range(5, pmax + 1) if gcd(p, 138) == 1
            and all(p % j for j in range(2, isqrt(p) + 1))]


def field_traces(primes):
    return {p: sum((x * x * x - x - 1) % p == 0 for x in range(p)) - 1
            for p in primes}


def verify_tail():
    limit = 100_000
    principal = quadratic_counts(1, 1, 6, limit)
    other = quadratic_counts(2, 1, 3, limit)
    # Each ideal-class count divides by the two units. The class character
    # sums of the two nonprincipal conjugate classes add to -1.
    assert all((r0 - r1) % 2 == 0 for r0, r1 in zip(principal, other))
    a = [(r0 - r1) // 2 if gcd(n, 138) == 1 else 0
         for n, (r0, r1) in enumerate(zip(principal, other))]
    factors = prime_factors(isqrt(limit))
    traces = field_traces(good_primes(isqrt(limit)))
    assert [n for n in range(2, 29) if a[n]] == [13, 25]
    assert min(p for p in traces if traces[p] == 2) == 59
    assert [p for p in traces if p <= 29 and traces[p]] == [13, 29]
    squarefree = [d for d in range(1, len(factors)) if gcd(d, 138) == 1
                  and all(d % (p * p) for p in factors[d])]
    for x in (100, 529, 1000):
        original = [0] * (limit + 1)
        grouped = [0] * (limit + 1)
        with_cube = [0] * (limit + 1)
        for d in squarefree:
            square = d * d
            if square <= x:
                continue
            sign = (-1) ** len(factors[d])
            for m in range(square, limit + 1, square):
                original[m] += sign * a[m]
        for e in squarefree:
            ae = prod(traces[p] for p in factors[e])
            if ae == 0 or e ** 3 > limit:
                continue
            for v in squarefree:
                index = v * v * e ** 3
                if index > limit:
                    break
                if (v * e) ** 2 <= x or gcd(v, e) != 1:
                    continue
                gv = prod(-(1 + traces[p]) for p in factors[v])
                for n in range(1, limit // index + 1):
                    term = gv * ae * a[n]
                    grouped[n * index] += term
                    if e > 1:
                        with_cube[n * index] += term
        assert original == grouped, x
        assert any(with_cube), x
        nonzero = sum(v != 0 for v in original)
        print(f"X={x}: {limit} sharp-tail coefficients agree, including {nonzero} nonzero.")


if __name__ == "__main__":
    verify_constants()
    verify_tail()
    print("Both uniform endpoint bounds passed exact rational checks.")
