"""Verify factorial identities, rational leading-coefficient jumps and sign changes."""

from fractions import Fraction
from math import gcd, isqrt


LIMIT = 5000


def primes(limit):
    return [p for p in range(2, limit+1)
            if all(p % d for d in range(2, isqrt(p)+1))]


def frobenius_orders(p):
    roots = sum((x**3-x-1) % p == 0 for x in range(p))
    if p == 23:
        assert roots == 2
        return (1, 1), 0, 0
    epsilon = 1 if pow(p, 11, 23) == 1 else -1
    assert (roots, epsilon) in ((0, 1), (1, -1), (3, 1))
    degrees = {0: (3,), 1: (1, 2), 3: (1, 1, 1)}[roots]
    return degrees, max(degrees), (1 if epsilon == 1 else 2)


def jumps(limit):
    # Entry n is the ratio of consecutive factorials, not the factorial itself.
    cubic_norm = [1] * (limit+1)
    quadratic_norm = [1] * (limit+1)
    cubic_rational = [1] * (limit+1)
    quadratic_rational = [1] * (limit+1)
    for p in primes(limit):
        degrees, cubic_order, quadratic_order = frobenius_orders(p)
        quadratic_degrees = (1,) if p == 23 else ((1, 1) if quadratic_order == 1 else (2,))
        power = p
        k = 1
        while power <= limit:
            norm_step = p**sum(f for f in degrees if k % f == 0)
            quadratic_step = p**sum(f for f in quadratic_degrees if k % f == 0)
            for n in range(power, limit+1, power):
                cubic_norm[n] *= norm_step
                quadratic_norm[n] *= quadratic_step
                if p != 23 and k % cubic_order == 0:
                    cubic_rational[n] *= p
                if p != 23 and k % quadratic_order == 0:
                    quadratic_rational[n] *= p
            power *= p
            k += 1

    ramified_parity = [0] * (limit+1)
    valuation = 0
    for n in range(1, limit+1):
        prev = valuation
        m = n
        while m % 23 == 0:
            valuation += 1
            m //= 23
        step = 23**(valuation//2-prev//2)
        cubic_rational[n] *= step
        quadratic_rational[n] *= step
        ramified_parity[n] = valuation % 2
    return cubic_norm, quadratic_norm, cubic_rational, quadratic_rational, ramified_parity


def exact_quotient(a, b):
    quotient, remainder = divmod(a, b)
    assert remainder == 0
    return quotient


def main():
    norm, quadratic_norm, cubic, quadratic, parity = jumps(2*LIMIT)
    for n in range(1, 2*LIMIT+1):
        # Comparing consecutive values checks the factorial identity at every n.
        assert (norm[n]*quadratic[n]*23**parity[n-1]
                == n*cubic[n]**3*23**parity[n])
        assert quadratic[n] % cubic[n] == 0

    # All comparisons use positive integers, including the sign of each logarithm.
    positives = negatives = equalities = 0
    ordinary = field_binomial = quadratic_binomial = 1
    cube_primes = [p for p in primes(isqrt(2*LIMIT))
                   if p**3 <= 2*LIMIT and frobenius_orders(p)[1] == 3]
    examples = {}
    first_up = first_down = None
    for n in range(1, LIMIT+1):
        ordinary = exact_quotient(ordinary*2*n*(2*n-1), n*n)
        field_binomial = exact_quotient(field_binomial*norm[2*n]*norm[2*n-1], norm[n]**2)
        quadratic_binomial = exact_quotient(
            quadratic_binomial*quadratic_norm[2*n]*quadratic_norm[2*n-1], quadratic_norm[n]**2
        )
        common = gcd(field_binomial, ordinary)
        numerator, denominator = field_binomial//common, ordinary//common
        correction = 1
        for p in cube_primes:
            c1 = c3 = 0
            power = p
            k = 1
            while power <= 2*n:
                carry = 2*n//power - 2*(n//power)
                c1 += carry
                if k % 3 == 0:
                    c3 += carry
                k += 1
                power *= p
            correction *= p**min(2*c3, c1-c3)
        assert quadratic_binomial == numerator * denominator**2 * correction**3
        if field_binomial > ordinary:
            positives += 1
            if first_up is None:
                first_up = n
        elif field_binomial < ordinary:
            negatives += 1
            if first_down is None:
                first_down = n
        else:
            equalities += 1
        if n in (1, 2, 5, 12, 23, 59, first_up, first_down):
            examples[n] = Fraction(field_binomial, ordinary)

    # CRT primary components for the sparse integer test at X=60, r=5/3,
    # already include both signs: compare the Frobenius classification to
    # the corresponding rational leading-coefficient jumps at each prime.
    test_point = 60
    eligible = [p for p in primes(5*test_point//3) if p != 23]
    for p in eligible:
        degrees, _, _ = frobenius_orders(p)
        roots = degrees.count(1)
        assert cubic[p] == (p if roots == 3 else 1)
        assert quadratic[p]//cubic[p] == (p if roots == 0 else 1)
    for p in (23, 23*23):
        assert parity[p] == (sum(p//(23**k) for k in range(1, 4)) % 2)
    print(f"Exact factorial identities passed through n={2*LIMIT}.")
    print(f"Dyadic norm ratio through n={LIMIT}: {positives} above one,"
          f" {negatives} below, {equalities} equal.")
    print(f"Reduced numerator, denominator and cubic correction verified through n={LIMIT}.")
    for n, ratio in sorted(examples.items()):
        print(f"n={n}: ratio {ratio}")


if __name__ == "__main__":
    main()
