"""Exact full-level Hecke trace checks for the October zero-detection note."""
from fractions import Fraction
from functools import cache
from math import comb, isqrt


@cache
def hurwitz(discriminant):
    """Count reduced positive forms [a,b,c], including imprimitive ones."""
    result = Fraction(0)
    for a in range(1, isqrt(discriminant // 3) + 1):
        for b in range(-a, a+1):
            c, remainder = divmod(b*b + discriminant, 4*a)
            if remainder or c < a or (b < 0 and (abs(b) == a or a == c)):
                continue
            if a == c and b == 0:
                result += Fraction(1, 2)
            elif a == b == c:
                result += Fraction(1, 3)
            else:
                result += 1
    return result


def trace(weight, prime):
    bound = isqrt(4*prime - 1)
    result = Fraction(-1)
    for t in range(-bound, bound+1):
        previous, current = 0, 1
        for _ in range(weight-2):
            previous, current = current, t*current - prime*previous
        result -= current*hurwitz(4*prime-t*t)/2
    return result


def product(left, right, limit):
    return [sum(left[j]*right[i-j] for j in range(i+1)) for i in range(limit+1)]


def delta_coefficients(limit):
    # q times the product (1-q^m)^24, truncated through q^limit.
    coefficients = [0, 1] + [0]*(limit-1)
    for m in range(1, limit):
        factor = [0]*(limit+1)
        for k in range(min(24, limit//m)+1):
            factor[m*k] = (-1)**k * comb(24, k)
        coefficients = product(coefficients, factor, limit)
    return coefficients


if __name__ == "__main__":
    limit = 47
    delta = delta_coefficients(limit)
    e4 = [1] + [240*sum(d**3 for d in range(1, n+1) if n % d == 0)
                for n in range(1, limit+1)]
    weight16 = product(delta, e4, limit)
    count = 0
    for p in range(2, limit+1):
        if any(p % d == 0 for d in range(2, isqrt(p)+1)):
            continue
        for k in (4, 6, 8, 10, 12, 16):
            expected = delta[p] if k == 12 else weight16[p] if k == 16 else 0
            assert trace(k, p) == expected, (k, p, expected)
            count += 1
    print(f"{count} exact Hecke traces agreed through prime {limit}")
