"""Construct an indefinite Hankel matrix from seven actual pairs of cubic primes."""

from math import isqrt

from check_level23_marked_transfer import prime_sieve
from check_level23_pell_ranks import cubic_root_count


def is_prime(value, trial_primes):
    for p in trial_primes:
        if p*p > value:
            return True
        if value % p == 0:
            return value == p
    raise ValueError("Trial prime bound is insufficient")


def main():
    x, m = 10**12, 1024
    sieve = prime_sieve(55_000)
    trial_primes = [p for p in range(2, len(sieve)) if sieve[p]]
    rows = [p for p in trial_primes if 3*m < 5*p < 4*m and cubic_root_count(p) == 0]
    columns = []
    for p in reversed(rows):
        # These integer bounds straddle the prescribed interval below sqrt(2)*x/p.
        lower = isqrt(2*x*x*(3*m-1)**2) // (3*m*p) + 1
        upper = isqrt(2*x*x*(4*m-1)**2) // (4*m*p)
        q = next(q for q in range(lower, upper+1)
                 if is_prime(q, trial_primes) and cubic_root_count(q) == 0)
        columns.append(q)

    assert rows == [647, 653, 673, 683, 739, 761, 811]
    assert columns == sorted(set(columns)) and len(columns) == len(rows)
    n = len(rows)
    for i, p in enumerate(rows):
        for j, q in enumerate(columns):
            square = (p*q)**2
            if i+j == n-1:
                assert x*x < 2*square < 4*x*x
            elif i+j > n-1:
                assert square > 2*x*x
    print("Irreducible cofactor primes:", rows)
    print("Irreducible large primes:", columns)
    print("Seven positive antidiagonal entries, all entries below it zero.")
    print("Symmetric part has four positive and three negative eigenvalues.")


if __name__ == "__main__":
    main()
