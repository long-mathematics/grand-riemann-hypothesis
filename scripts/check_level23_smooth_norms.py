# /// script
# requires-python = ">=3.10"
# dependencies = ["numpy==2.5.5", "python-flint==0.9.0"]
# ///
"""Count j-smooth positive norms on the two discriminant -23 forms, for every j."""

import argparse
from itertools import accumulate
from math import comb, isqrt

import numpy as np

from check_level23_eta_prime_sign import eta_coefficients
from check_level23_marked_transfer import prime_sieve


def capped_largest_primes(limit, maximum):
    """Return min(P+(n), maximum+1), with P+(1)=1."""
    largest = np.ones(limit+1, dtype=np.uint16)
    prime = np.frombuffer(prime_sieve(limit), dtype=np.uint8)
    for p in np.flatnonzero(prime[:limit//2+1]):
        largest[p::p] = min(int(p), maximum+1)
    # Each prime greater than limit/2 has only one multiple in the array.
    start = limit//2+1
    for left in range(start, limit+1, 10**6):
        right = min(left+10**6, limit+1)
        primes = left+np.flatnonzero(prime[left:right])
        largest[primes] = np.minimum(primes, maximum+1)
    return largest


def smooth_counts(maximum):
    limit = maximum**2
    largest = capped_largest_primes(limit, maximum)
    eta = eta_coefficients(limit)
    squares = np.arange(maximum+1, dtype=np.int64)**2
    mass = np.zeros(maximum+2, dtype=np.int64)
    moment = np.zeros_like(mass)
    second = [0]*(maximum+1)
    third = [0]*(maximum+1)
    # |a_n| <= d(n), sum_{n<=N} d(n) <= N(1+log N). This bounds
    # all signed partial sums and index-weighted terms in absolute value
    # for our allowed range. For higher moments use Python integers.
    assert (limit+1)*limit*(1+limit.bit_length()) < 2**63
    for left in range(1, limit+1, 10**6):
        right = min(left+10**6, limit+1)
        n = left+np.flatnonzero(eta[left:right])
        entry = np.maximum(np.searchsorted(squares, n), largest[n])
        np.add.at(mass, entry, eta[n])
        np.add.at(moment, entry, n*eta[n])
        keep = entry <= maximum
        smooth = n[keep]
        for index, value, coefficient in zip(entry[keep].tolist(), smooth.tolist(),
                                             eta[smooth].tolist()):
            term = coefficient*value*value
            second[index] += term
            third[index] += term*value
    linear, cubic = [], []
    for j, (a, b, c, d) in enumerate(zip(np.cumsum(mass[:-1]), np.cumsum(moment[:-1]),
                                          accumulate(second), accumulate(third))):
        x, a, b = j*j, int(a), int(b)
        linear.append((x+1)*a-b)
        # 6 binom(x-n+3,3) = (x-n+1)(x-n+2)(x-n+3).
        numerator = (x+1)*(x+2)*(x+3)*a - (3*x*x+12*x+11)*b + (3*x+6)*c-d
        value, remainder = divmod(numerator, 6)
        assert remainder == 0
        cubic.append(value)
    return linear, cubic


def largest_by_trial(n):
    largest = 1
    d = 2
    while d*d <= n:
        while n % d == 0:
            n //= d
            largest = d
        d += 1
    return max(n, largest)


def lattice_counts(maximum):
    """Count vectors directly and factor their norms independently."""
    differences = [[0]*(maximum+1), [0]*(maximum+1)]
    for a, c, sign in [(1, 6, 1), (2, 3, -1)]:
        # Completing either square gives |u|,|v| <= 2*maximum.
        for u in range(-2*maximum, 2*maximum+1):
            for v in range(-2*maximum, 2*maximum+1):
                n = a*u*u+u*v+c*v*v
                if not 1 <= n <= maximum**2:
                    continue
                start = max(1+isqrt(n-1), largest_by_trial(n))
                for j in range(start, maximum+1):
                    differences[0][j] += sign*(j*j+1-n)
                    differences[1][j] += sign*comb(j*j+3-n, 3)
    assert all(value % 2 == 0 for diff in differences for value in diff)
    return tuple([value//2 for value in diff] for diff in differences)


def report(result, order):
    maximum = len(result)-1
    bad = [(j, result[j]) for j in range(1, maximum+1) if result[j] <= 0]
    print(f'Order {order}: {len(bad)} nonpositive half-differences (j, value): {bad}')
    last = bad[-1][0] if bad else 0
    if last < maximum:
        minimum = min(result[last+1:])
        locations = [j for j in range(last+1, maximum+1) if result[j] == minimum]
        print(f'All positive on [{last+1},{maximum}]; minimum {minimum} at {locations}.')
    print(f'Half-difference at {maximum}: {result[-1]}.')
    if order == 2:
        expected = [3, *range(13, 18), *range(45, 58), 59]
        assert [j for j, _ in bad] == [j for j in expected if j <= maximum]
        assert [j for j, value in bad if value == 0] == ([3] if maximum >= 3 else [])
        if maximum >= 60:
            assert result[59] == -297 and minimum == 724 and locations == [60]
        if maximum == 10000:
            assert result[-1] == 8884323202
    else:
        assert bad == ([(3, -15)] if maximum >= 3 else [])
        if maximum >= 4:
            assert minimum == 26 and locations == [4]
        if maximum == 10000:
            assert result[-1] == 7717984123506538266886270


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--maximum', type=int, default=10000)
    args = parser.parse_args()
    if not 2 <= args.maximum <= 10000:
        parser.error('require 2 <= maximum <= 10000')
    linear, cubic = smooth_counts(args.maximum)
    check_to = min(args.maximum, 50)
    assert (linear[:check_to+1], cubic[:check_to+1]) == lattice_counts(check_to)
    report(linear, 2)
    report(cubic, 4)


if __name__ == '__main__':
    main()
