#!/usr/bin/env python3
"""Check the exact Euler, logarithmic-derivative and prime-layer identities."""

from itertools import combinations
from math import comb, factorial, prod


def prime_trace(p):
    return sum((u**3 - u - 1) % p == 0 for u in range(p)) - 1


def stirling_table(max_power):
    table = [[0] * (max_power + 1) for _ in range(max_power + 1)]
    table[0][0] = 1
    for n in range(1, max_power + 1):
        for k in range(1, n + 1):
            table[n][k] = table[n - 1][k - 1] + k * table[n - 1][k]
    return table


def squarefree_coefficients(primes, traces, mark):
    """Expand a finite Euler product by multiplying its local polynomials."""
    coefficients = {1: 1}
    for r in primes:
        added = {n * r: value * mark * traces[r]
                 for n, value in coefficients.items()}
        assert coefficients.keys().isdisjoint(added)
        coefficients.update(added)
    return coefficients


def check_local_factors():
    # Multiply (1+b*a*y)F(y)^b to degree two. The first nonconstant
    # coefficient of the three reciprocal factors at 2s is independent.
    representatives = (59, 5, 13)
    observed = set()
    count = 0
    for p in representatives:
        trace = prime_trace(p)
        determinant = pow(-23, (p - 1) // 2, p)
        determinant = -1 if determinant == p - 1 else determinant
        observed.add((trace, determinant))
        for b in range(1, 33):
            linear = 0
            quadratic = 0
            for _ in range(b):
                quadratic += determinant - trace * linear
                linear -= trace
            quadratic += b * trace * linear
            linear += b * trace
            u, v = b * (b + 1) // 2, b * (b - 1) // 2
            assert linear == 0
            assert quadratic == -u - v * determinant - u * trace
            count += 1
    assert observed == {(2, 1), (0, -1), (-1, 1)}
    return count


def check_euler_and_derivative():
    # The marked prime takes values on both sides of the roughness threshold.
    primes = (29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71)
    traces = {p: prime_trace(p) for p in primes}
    assert set(traces.values()) == {-1, 0, 2}
    coefficient_checks = logarithm_checks = 0
    for z in (30, 42):
        for p in (29, 41, 59):
            allowed = [r for r in primes if r > z and r != p]
            for b in range(1, 9):
                values = squarefree_coefficients(allowed, traces, b)
                # Formal coefficient of log(r) in -W': differentiate
                # the r factor, then multiply all the undifferentiated ones.
                derivative = {}
                for r in allowed:
                    others = [q for q in allowed if q != r]
                    partial = squarefree_coefficients(others, traces, b)
                    derivative[r] = {r * n: b * traces[r] * value
                                     for n, value in partial.items()}
                for j in range(len(allowed) + 1):
                    for factors in combinations(allowed, j):
                        n = prod(factors)
                        expected = prod(traces[q] for q in factors) * b**j
                        assert values[n] == expected
                        coefficient_checks += 1
                        for r in allowed:
                            assert derivative[r].get(n, 0) == (
                                expected if r in factors else 0
                            )
                            logarithm_checks += 1
    return coefficient_checks, logarithm_checks


def check_extraction():
    table = stirling_table(48)
    count = 0
    for k in range(1, 17):
        for j in range(1, 49):
            exact = sum((-1)**(b + 1) * comb(k, b) * b**(j - 1)
                        for b in range(1, k + 1))
            # Compare with C_1 minus the right-hand term in equation (3).
            target = int(j == 1) - (-1)**k * factorial(k) * table[j - 1][k]
            assert exact == target
            count += 1
    return count


if __name__ == "__main__":
    print(f"Local quadratic Euler identities: {check_local_factors()}")
    coefficients, logarithms = check_euler_and_derivative()
    print(f"Squarefree coefficients: {coefficients}")
    print(f"Formal log-prime derivative coefficients: {logarithms}")
    print(f"Prime extraction signs and Stirling weights: {check_extraction()}")
