# /// script
# requires-python = ">=3.10"
# dependencies = ["python-flint==0.9.0"]
# ///
"""Certify Alkan's prime-ideal product for the cubic field of discriminant -23.

Run with uv run scripts/check_level23_prime_product.py [--limit N].
The sieve counts distinct prime ideals, even at ramified rational primes.
"""

import argparse
from fractions import Fraction

from flint import arb, ctx

from check_level23_marked_transfer import prime_sieve, verified_principal_primes


DEFAULT_LIMIT = 10**7
FIRST_NORM = 5


def residue():
    """Compute the analytic class-number residue 2π log(α)/sqrt(23)."""
    # LMFDB 3.1.23.1 has class number 1, roots of unity ±1 and regulator
    # log(α); in its coordinates a=-1/α the fundamental unit is a²-a=α.
    low, high = Fraction(1), Fraction(2)
    for _ in range(ctx.prec + 8):
        mid = (low + high) / 2
        if mid**3 - mid > 1:
            high = mid
        else:
            low = mid
    assert low**3 - low < 1 < high**3 - high
    # t³-t increases on [1,2]. Both dyadic endpoints are converted outwards.
    low_ball = arb(low.numerator) / low.denominator
    high_ball = arb(high.numerator) / high.denominator
    alpha = low_ball.union(high_ball)
    return 2 * arb.pi() * alpha.log() / arb(23).sqrt()


def prime_ideal_multiplicities(limit):
    """Map each norm <= limit to the number of prime ideals of that norm."""
    prime = prime_sieve(limit)
    split_completely = verified_principal_primes(limit, prime)
    squares_mod_23 = {n*n % 23 for n in range(1, 23)}
    counts = bytearray(limit + 1)
    for p in range(2, limit + 1):
        if not prime[p]:
            continue
        if p == 23:
            # x³-x-1 ≡ (x-10)²(x-3) mod 23, and Z[α] is maximal.
            counts[p] = 2
        elif split_completely[p]:
            counts[p] = 3
        elif p % 23 not in squares_mod_23:
            # An odd Frobenius permutation has residual degrees 1 and 2.
            counts[p] = 1
            if p*p <= limit:
                counts[p*p] = 1
        elif p**3 <= limit:
            counts[p**3] = 1
    return counts


def check(limit):
    if limit < FIRST_NORM:
        print(f"No prime ideal has norm below {FIRST_NORM}; f_E is undefined here.")
        return

    counts = prime_ideal_multiplicities(limit)
    assert not any(counts[:FIRST_NORM]) and counts[FIRST_NORM] == 1
    constant = arb.const_euler() + residue().log()
    theta = arb(0)
    log_product = arb(0)
    maximum = None
    maximum_start = maximum_stop = None
    levels = 0

    for norm, multiplicity in enumerate(counts):
        if not multiplicity:
            continue
        n = arb(norm)
        theta += multiplicity * n.log()
        log_product += multiplicity * (-1/n).log1p()
        value = constant + theta.log().log() + log_product
        if not value < 0:
            raise ArithmeticError(f"Could not certify log f_E < 0 at {norm}: {value}")
        levels += 1
        if maximum is None or value > maximum:
            maximum = value
            maximum_start = norm
            maximum_stop = None
        elif value < maximum:
            if maximum_stop is None:
                maximum_stop = norm
        else:
            raise ArithmeticError(f"Maximum comparison unresolved at {norm}: {value}")

    if limit == DEFAULT_LIMIT:
        assert levels == 443_275 and maximum_start == 9_999_991 and maximum_stop is None
        assert arb("-0.00003992665203956406") < maximum < arb("-0.00003992665203956404")
    plateau = (f"[{maximum_start}, {limit}]" if maximum_stop is None
               else f"[{maximum_start}, {maximum_stop})")
    print(f"Certified log f_E < 0 on [{FIRST_NORM}, {limit}] at {levels} occupied levels")
    print(f"Unique maximizing plateau in the tested range: {plateau}")
    print(f"Maximum log f_E: {maximum}")
    n = arb(limit)
    scaled = n.sqrt() * n.log() * (constant + theta.log().log() + log_product)
    print(f"sqrt(x) log(x) log f_E(x) at x={limit}: {scaled}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--limit", type=int, default=DEFAULT_LIMIT,
                        help="largest real cutoff tested, given as an integer")
    args = parser.parse_args()
    if args.limit < 1:
        parser.error("--limit must be positive")
    ctx.prec = 160
    check(args.limit)


if __name__ == "__main__":
    main()
