# /// script
# requires-python = ">=3.10"
# dependencies = ["numpy==2.5.5", "python-flint==0.9.0"]
# ///
"""Count positive norms with P+(n)<=2N/27 in the two level-23 ellipses."""

import argparse
from math import comb, isqrt

import numpy as np

from check_level23_eta_prime_sign import eta_coefficients
from check_level23_marked_transfer import prime_sieve


DEFAULT_LIMIT = 10**6


def all_prefixes(limit, eta, primes):
    largest = np.zeros(limit+1, dtype=np.int64)
    for p in primes:
        largest[p::p] = p
    # For n=1 the prime-factor condition is vacuous even when 2N/27<1.
    n = np.flatnonzero(eta)
    start = np.maximum(n, (27*largest[n]+1)//2)
    keep = start <= limit
    n = n[keep]
    start = start[keep]
    a = eta[n].astype(np.int64)
    # Protect the signed moments and their cumulative sums from int64 overflow.
    assert limit**2 * int(np.abs(a).sum()) < 2**63
    moments = []
    for values in (a, a*n, a*n*n):
        events = np.zeros(limit+1, dtype=np.int64)
        np.add.at(events, start, values)
        moments.append(np.cumsum(events))
    for N, (mass, first, second) in enumerate(zip(*moments)):
        # Evaluate the final polynomial with unlimited Python integer precision.
        numerator = (N+2)*(N+1)*int(mass) - (2*N+3)*int(first) + int(second)
        value, remainder = divmod(numerator, 2)
        assert remainder == 0
        yield value


def lattice_coefficients(limit):
    """Count every vector in both ellipses via 4aQ=(2au+v)^2+23v^2."""
    counts = np.zeros(limit+1, dtype=np.int64)
    for a, c, sign in ((1, 6, 1), (2, 3, -1)):
        bound = isqrt(4*a*limit//23)
        for v in range(-bound, bound+1):
            span = isqrt(4*a*limit-23*v*v)
            left, right = -((span+v)//(2*a)), (span-v)//(2*a)
            u = np.arange(left, right+1, dtype=np.int64)
            norms = a*u*u + u*v + c*v*v
            np.add.at(counts, norms, sign)
    assert not np.any(counts % 2)
    return counts//2


def direct_lattice_sum(N, lattice):
    # Strike large-prime multiples independently of the largest-factor sieve.
    prime = prime_sieve(N)
    allowed = bytearray(b'\x01')*(N+1)
    for p in range(max(2, 2*N//27+1), N+1):
        if prime[p]:
            allowed[p::p] = bytes(N//p)
    return sum(int(lattice[n])*comb(N-n+2, 2)
               for n in range(1, N+1) if allowed[n] and lattice[n])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--limit", type=int, default=DEFAULT_LIMIT)
    args = parser.parse_args()
    if not 1 <= args.limit <= DEFAULT_LIMIT:
        parser.error(f"require 1 <= limit <= {DEFAULT_LIMIT}")
    limit = args.limit
    prime = np.frombuffer(prime_sieve(limit), dtype=np.uint8)
    eta = eta_coefficients(max(2, limit))[:limit+1]
    lattice = lattice_coefficients(limit)
    assert np.array_equal(eta, lattice)
    results = list(all_prefixes(limit, eta, np.flatnonzero(prime)))
    bad = [n for n in range(1, limit+1) if results[n] <= 0]
    zeros = [n for n in bad if results[n] == 0]
    reversals = [n for n in range(2, limit+1) if results[n]*results[n-1] < 0]
    last = bad[-1] if bad else 0
    endpoints = {n for n in (1, 2419, 2420, 3376, 3377, limit) if n <= limit}
    checks = endpoints | set(range(1, min(100, limit)+1))
    for n in sorted(checks):
        assert results[n] == direct_lattice_sum(n, lattice), n
    assert not zeros
    assert bad == list(range(2420, min(3376, limit)+1))
    assert reversals == [n for n in (2420, 3377) if n <= limit]
    print(f"Nonpositive counts through {limit}: {len(bad)}; last {last}.")
    print("Zeros:", zeros)
    print("Last strict sign changes (first cutoff of new sign):", reversals[-10:])
    for n in sorted(endpoints):
        print(f"E({n}) = {results[n]}")
    if last < limit:
        minimum = min(results[last+1:])
        print(f"Minimum on [{last+1}, {limit}]: {minimum} at {results.index(minimum, last+1)}.")
        if limit >= 3377:
            assert [i for i in range(3377, limit+1) if results[i] == minimum] == [3377]
            assert (results[3376], minimum) == (-297, 1376)
    if limit == DEFAULT_LIMIT:
        assert results[-1] == 3807612838040


if __name__ == "__main__":
    main()
