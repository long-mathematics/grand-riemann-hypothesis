#!/usr/bin/env python3
"""Certify the small-order exceptions for irreducible primes of X^3-X-1."""

from math import gcd, isqrt


def smallest_prime_factors(limit):
    factors = list(range(limit+1))
    for prime in range(2, isqrt(limit)+1):
        if factors[prime] == prime:
            for n in range(prime*prime, limit+1, prime):
                if factors[n] == n:
                    factors[n] = prime
    return factors


def prime_divisors(n, factors):
    while n > 1:
        prime = factors[n]
        yield prime
        while n % prime == 0:
            n //= prime


def primitive_order_candidates(limit):
    # If an irreducible prime has order m, it divides the gcd of the three
    # coefficients of x^m-1 mod f, but divides none of the gcds at m/q.
    factors = smallest_prime_factors(limit)
    coefficients = (1, 0, 0)
    gcds = [0]
    candidates_5_2 = []
    candidates_10 = []
    full_algebra_candidates = []
    for m in range(1, limit+1):
        u, v, w = coefficients
        coefficients = w, u+w, v
        u, v, w = coefficients
        common = gcd(u-1, v, w)
        assert common > 0
        gcds.append(common)
        divisors = list(prime_divisors(m, factors))
        remaining = common
        for q in divisors:
            earlier = gcds[m//q]
            shared = gcd(remaining, earlier)
            while shared > 1:
                remaining //= shared
                shared = gcd(remaining, earlier)
        if remaining > 1 and 512*remaining >= 125*m**3:
            full_algebra_candidates.append((m, remaining))
        if m % 9 == 0 or any(q % 3 == 2 for q in divisors):
            continue
        if remaining > 1 and 125*remaining >= 8*m**3:
            candidates_5_2.append((m, remaining))
        if remaining > 1 and 1000*remaining >= m**3:
            candidates_10.append((m, remaining))
    return candidates_5_2, candidates_10, full_algebra_candidates


def check_small_prime(prime, order):
    # Absence of a linear factor is equivalent to irreducibility for a cubic.
    assert all((i**3-i-1) % prime for i in range(prime))
    u, v, w = 1, 0, 0
    for k in range(1, order+1):
        u, v, w = w, (u+w) % prime, v
        assert ((u, v, w) == (1, 0, 0)) == (k == order)


def main():
    limit = 40000
    first, second, full = primitive_order_candidates(limit)
    assert first == [] and second == [(7, 2), (13, 3)] and full == []
    for order, p in second:
        check_small_prime(p, order)
    assert (2*limit//5)**3 == 4096000000000
    assert (limit//10)**3 == 64000000000
    assert (5*limit//8)**3 == 15625000000000
    print('Orders up to 40000 checked exactly.')
    print('No irreducible p <= 4,096,000,000,000 has m_p <= (5/2)*p^(1/3).')
    print('For p <= 64,000,000,000 with m_p <= 10*p^(1/3), (order, p) =', second)
    print('No p <= 15,625,000,000,000 has full algebra order <= (8/5)*p^(1/3).')


if __name__ == '__main__':
    main()
