"""Check the cubic jet index and gcd against independent prime factorization."""

from itertools import combinations
from math import comb, gcd, isqrt, prod


def primes_through(limit):
    prime = bytearray([1]) * (limit + 1)
    prime[0:2] = bytes(2)
    for p in range(2, isqrt(limit) + 1):
        if prime[p]:
            prime[p*p::p] = bytes((limit - p*p) // p + 1)
    return [p for p in range(2, limit + 1) if prime[p]]


def factorial_valuation(n, p):
    value = 0
    while n:
        n //= p
        value += n
    return value


def determinant(a, b, c):
    return (a[0] * (b[1]*c[2] - b[2]*c[1])
            - b[0] * (a[1]*c[2] - a[2]*c[1])
            + c[0] * (a[1]*b[2] - a[2]*b[1]))


def from_remainder(n):
    central = comb(2*n, n)
    modulus = central
    while modulus % 23 == 0:
        modulus //= 23
    u, v, w = 1, 0, 0
    for j in range(2*n):
        u, v, w = (w-j*u) % modulus, (u+w-j*v) % modulus, (v-j*w) % modulus

    # First three columns multiply 1, alpha, alpha^2 by the remainder.
    columns = [(u, v, w), (w, u+w, v), (v, w+v, u+w),
               (modulus, 0, 0), (0, modulus, 0), (0, 0, modulus)]
    cokernel = gcd(*(determinant(*triple) for triple in combinations(columns, 3)))
    return gcd(modulus, u, v, w), modulus**3 // cokernel, central


def main():
    indices = [*range(1, 257), 512, 1000, 2048]
    roots = {p: sum((x**3 - x - 1) % p == 0 for x in range(p))
             for p in primes_through(2*max(indices)) if p != 23}
    first_positive = None
    for n in indices:
        carries = [(count, p**(factorial_valuation(2*n, p) - 2*factorial_valuation(n, p)))
                   for p, count in roots.items() if p <= 2*n]
        expected_gcd = prod(power for count, power in carries if count == 3)
        expected_index = prod(power**(3-count) for count, power in carries)
        split_gcd, index, central = from_remainder(n)
        if (split_gcd, index) != (expected_gcd, expected_index):
            raise ArithmeticError(f"Prime factors disagree with the matrix at n={n}.")
        if split_gcd**6 > central and first_positive is None:
            first_positive = n
    if first_positive != 152:
        raise ArithmeticError(f"Unexpected first positive discrepancy: n={first_positive}.")
    print(f"Both identities verified at {len(indices)} indices.")
    print("The first n with D_n^6 > binom(2n,n) is 152.")


if __name__ == "__main__":
    main()
