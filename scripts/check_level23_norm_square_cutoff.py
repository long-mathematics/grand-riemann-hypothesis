#!/usr/bin/env python3
"""Check the class projection, ideal-lattice local densities, and sharp sieve.

Default: exact standard-library computations through n=10000.
With --pari, independently count several discriminants using PARI/GP nflist.
"""
import argparse
from ast import literal_eval
from itertools import product
from math import gcd, isqrt, prod
from shutil import which
import subprocess


def quadratic_counts(a, b, c, limit):
    # Both forms used here satisfy Q(x,y) >= (x^2+y^2)/2.
    # Use separate scans of their full disks, counting signed vectors.
    counts = [0] * (limit + 1)
    radius = isqrt(2 * limit)
    for x in range(-radius, radius + 1):
        for y in range(-radius, radius + 1):
            n = a * x * x + b * x * y + c * y * y
            if 1 <= n <= limit:
                counts[n] += 1
    return counts


def prime_divisors(limit):
    factors = [[] for _ in range(limit + 1)]
    for p in range(2, limit + 1):
        if not factors[p]:
            for n in range(p, limit + 1, p):
                factors[n].append(p)
    return factors


def cubic_roots(p):
    return sum((x * x * x - x - 1) % p == 0 for x in range(p))


def check_local_density():
    for p in [5, 7, 11, 13, 17, 29]:
        m = p * p
        count = sum((x * x + x * y + 6 * y * y) % m == 0
                    for x, y in product(range(m), repeat=2))
        split = pow(p, 11, 23) == 1
        expected = 3 * p * p - 2 * p if split else p * p
        assert count == expected, (p, count, expected)
    for p in [2, 3, 23]:
        allowed = sum((x * x + x * y + 6 * y * y) % p != 0
                      for x, y in product(range(p), repeat=2))
        assert allowed == ((p - 1) ** 2 if p != 23 else p * (p - 1))


def check_pari(conductors, principal):
    if which("gp") is None:
        raise SystemExit("--pari requires PARI/GP")
    program = "\n".join(
        f'print([{f},#nflist("S3",69*{f}^2,0)])' for f in conductors
    )
    process = subprocess.run(["gp", "-fq"], input=program + "\n", text=True,
                             capture_output=True, check=True)
    rows = [literal_eval(row) for row in process.stdout.splitlines()]
    assert len(rows) == len(conductors), process.stderr
    for f, fields in rows:
        assert 4 * fields == principal[f] - (2 if f == 1 else 0)
    print(f"PARI field counts (conductor, number of fields): {rows}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pari", action="store_true")
    args = parser.parse_args()
    limit = 10_000
    principal = quadratic_counts(1, 1, 6, limit)
    other = quadratic_counts(2, 1, 3, limit)
    a = []
    for u, v in zip(principal, other):
        assert u % 2 == v % 2 == 0
        a.append((u - v) // 2)
    factors = prime_divisors(limit)
    good = [n for n in range(1, limit + 1) if gcd(n, 138) == 1]
    traces = {p: cubic_roots(p) - 1 for p in good if factors[p] == [p]}

    squarefree = [n for n in good if all(n % (p * p) for p in factors[n])]
    for n in squarefree:
        local_trace = prod(traces[p] for p in factors[n])
        all_ideals = prod(2 if pow(p, 11, 23) == 1 else 0 for p in factors[n])
        assert local_trace == a[n]
        assert all_ideals == (principal[n] + 2 * other[n]) // 2
        assert 3 * principal[n] == 2 * (all_ideals + 2 * local_trace)
        assert n == 1 or principal[n] % 4 == 0

    # For EACH eligible d and n, compare the indicator d^2|n in the
    # original lattice sieve with the grouped contributions at v^2 e^3.
    divisors = [d for d in squarefree if d * d <= limit]
    for d in divisors:
        coefficients = {1: 1}
        for p in factors[d]:
            trace = traces[p]
            coefficients = {
                old_m * m: old_coefficient * coefficient
                for old_m, old_coefficient in coefficients.items()
                for m, coefficient in [(p * p, 1 + trace), (p ** 3, -trace)]
            }
        for n in good:
            expansion = sum(c * a[n // m] for m, c in coefficients.items() if n % m == 0)
            assert expansion == (a[n] if n % (d * d) == 0 else 0), (d, n, expansion)
    print(f"Class projection checked for {len(squarefree)} squarefree conductors <= {limit}.")
    print(f"All {len(divisors) * len(good)} exact divisor/coefficient comparisons passed.")
    check_local_density()
    print("Ideal-lattice densities checked at 6 good primes and all 3 omitted primes.")
    if args.pari:
        check_pari([1, 5, 13, 59, 101, 13 * 29, 13 * 59, 59 * 101], principal)


if __name__ == "__main__":
    main()
