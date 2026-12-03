# /// script
# requires-python = ">=3.10"
# dependencies = ["numpy==2.5.5", "python-flint==0.9.0"]
# ///
"""Check the level-23 unlogged eta prime sum on a continuous range 0 < X <= xmax."""

import argparse
from math import isqrt

import numpy as np
from flint import arb, ctx

from check_level23_marked_transfer import cubic_splits, prime_sieve, principal_primes


def eta_coefficients(limit):
    """Euler's pentagonal theorem for q*prod(1-q^j)(1-q^(23j))."""
    entries = sorted((j*(3*j-1)//2, 1 if j % 2 == 0 else -1)
                     for j in range(-isqrt(limit), isqrt(limit)+1)
                     if j*(3*j-1)//2 < limit)
    pentagonal = np.array([n for n, _ in entries], dtype=np.int64)
    signs = np.array([a for _, a in entries], dtype=np.int32)
    coefficients = np.zeros(limit+1, dtype=np.int32)
    for n, sign in entries:
        shift = 1+23*n
        if shift > limit:
            break
        end = np.searchsorted(pentagonal, limit-shift, side="right")
        # Generalized pentagonal numbers are distinct. Each outer pass
        # contributes at most one unit to any coefficient.
        coefficients[shift+pentagonal[:end]] += sign*signs[:end]
    assert coefficients[1] == 1 and coefficients[2] == -1
    return coefficients


def prime_convolution(limit):
    prime = prime_sieve(limit)
    split = principal_primes(limit, prime)
    residues = {a*a % 23 for a in range(1, 23)}
    eta = eta_coefficients(limit)
    coefficients = np.zeros(limit+1, dtype=np.int32)
    for p in range(2, limit+1):
        if not prime[p] or p == 23:
            continue
        if p <= 10000:
            assert bool(split[p]) == cubic_splits(p)
        if p % 23 not in residues:
            continue
        trace = 2 if split[p] else -1
        assert eta[p] == trace
        coefficients[p::p] += trace*eta[1:limit//p+1]
    return coefficients


def omega_coefficients(limit):
    """Multiply each eta coefficient by the number of distinct prime divisors, including 23."""
    prime = np.frombuffer(prime_sieve(limit), dtype=np.uint8)
    omega = np.zeros(limit+1, dtype=np.uint8)
    half = limit//2
    for p in np.flatnonzero(prime[:half+1]):
        omega[p::p] += 1
    # For p>N/2 only n=p can carry that prime divisor.
    omega[half+1:] += prime[half+1:]
    # The range guard in main implies omega(n) <= log_2(n) < 32.
    coefficients = eta_coefficients(limit)
    coefficients *= omega
    return coefficients


def fourth_prefix(coefficients, omega=False):
    # |a_n|*omega(n) <= d(n)^2. Also |c_n| <= 2*d(n)^2 <= 8n, including partial sums.
    # The first cumulative array thus has absolute entries <= 4N(N+1).
    limit = len(coefficients)-1
    assert 4*limit*(limit+1) <= np.iinfo(np.int64).max
    first = np.cumsum(coefficients, dtype=np.int64)
    second = third = fourth = 0  # Python arbitrary-precision integers
    maximum = None
    maximum_at = None
    ties = 0
    best_value, best_cube, best_n, best_ties = None, None, None, 0
    for n in range(2, limit+1):
        second += int(first[n])
        third += second
        fourth += third
        if maximum is None or fourth > maximum:
            maximum, maximum_at, ties = fourth, n, 1
        elif fourth == maximum:
            ties += 1
        if omega:
            # Determine the strongest uniform bound -fourth(n) >= c*n^3
            # by exact cross multiplication, including the location of equality.
            value, cube = -fourth, n**3
            if best_value is None or value*best_cube < best_value*cube:
                best_value, best_cube, best_n, best_ties = value, cube, n, 1
            elif value*best_cube == best_value*cube:
                best_ties += 1
    assert coefficients[0] == coefficients[1] == 0
    assert maximum == -1 and maximum_at == 2 and ties == 1
    if omega:
        reference = {
            10**6: -968920466817820866,
            10**8: -7191683086938121124459382,
        }
        if 366 <= limit <= 10**8:
            assert (best_value, best_cube, best_n, best_ties) == (71253, 366**3, 366, 1)
        print(f"Minimum of -fourth(n)/n^3: {best_value}/{best_cube}, at {best_n}.")
    else:
        reference = {
            10**7: -3091857031901502611869,
            10**8: -7718023679888273794613971,
        }
    if limit in reference:
        assert fourth == reference[limit]
    print(f"Fourth prefix maximum on [2,{limit}]: {maximum} at {maximum_at}.")
    print(f"Fourth prefix at {limit}: {fourth}.")


def tail_bound(limit, xmax):
    """Divide the omitted tail by q²; all its majorant terms increase with X."""
    ctx.prec = 128
    t = 2*arb.pi()/(arb(23).sqrt()*xmax)
    # |fourth(n)| <= 8n*binom(n+3,4) <= 8n^5.
    # Consecutive n^5 exp(-t(n-2)) terms have ratio <= exp(5/(N+1)-t).
    ratio = (arb(5)/(limit+1)-t).exp()
    assert ratio < 1
    tail = 8*(limit+1)**5*(-t*(limit-1)).exp()/(1-ratio)
    assert tail < 1
    if limit == 10**8 and xmax == 10**6:
        assert tail < arb("8.022e-11")
    print(f"Absolute tail divided by q² for 0 < X <= {xmax}: {tail}.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--limit", type=int, default=10**8)
    parser.add_argument("--xmax", type=int, default=10**6)
    parser.add_argument("--omega-only", action="store_true",
                        help="instead check the fourth prefix of a_n*omega(n), including the prime 23")
    args = parser.parse_args()
    if args.limit < 3 or args.xmax < 1:
        parser.error("require limit >= 3 and xmax >= 1")
    # The pentagonal loop has at most 2*sqrt(N)+1 outer terms. Partial prime
    # convolutions are bounded by 8N. Both arrays are signed 32-bit integers.
    if 8*args.limit > np.iinfo(np.int32).max:
        parser.error("limit exceeds the proven 32-bit coefficient range")
    if args.omega_only:
        fourth_prefix(omega_coefficients(args.limit), omega=True)
        return
    tail_bound(args.limit, args.xmax)
    fourth_prefix(prime_convolution(args.limit))
    print(f"E_0(X) is strictly negative for every real 0 < X <= {args.xmax}.")


if __name__ == "__main__":
    main()
