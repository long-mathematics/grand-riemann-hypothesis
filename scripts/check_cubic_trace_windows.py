# /// script
# requires-python = ">=3.10"
# dependencies = ["numpy==2.5.5", "python-flint==0.9.0"]
# ///
"""Certify the seventeen local trace margins and the two log-free prime windows."""
import argparse
from bisect import bisect_right
from fractions import Fraction
from heapq import merge
from math import isqrt

import numpy as np

from flint import arb, ctx

from check_class_three_zero_height import DISCRIMINANTS, reduced_forms, theta_coefficients
from check_level23_marked_transfer import prime_sieve
from check_pure_cubic_local_deficit import eta_coefficients


RATIOS = {23: 4, 31: 4, 59: 5, 83: 6, 107: 8, 108: 7, 139: 8, 211: 11,
          283: 12, 307: 14, 331: 16, 379: 18, 499: 24, 547: 27, 643: 29,
          883: 57, 907: 59}


def prime_power_terms(d, cutoff):
    coeff = (eta_coefficients(cutoff) if d == 108
             else theta_coefficients(reduced_forms(d), cutoff))
    primes = prime_sieve(cutoff)
    for p in range(2, cutoff + 1):
        if not primes[p]:
            continue
        logp = arb(p).log()
        n, trace, previous = p, coeff[p], 2
        while n <= cutoff:
            yield n, trace * logp
            if d % p == 0:
                # One invariant line at p=d in the unramified class-field family,
                # and no inertia invariants at 2 and 3 for the pure cubic.
                trace *= coeff[p]
            else:
                determinant = -1 if coeff[p] == 0 else 1
                previous, trace = trace, coeff[p] * trace - determinant * previous
            n *= p


def margin(d, ratio, terms):
    r = arb(ratio)
    total = sum((r/n - 1) * v for n, v in terms if n <= ratio)
    c = arb(d).sqrt() / (2 * arb.pi())
    return 2 / r.sqrt() * ((r.sqrt() - 1)**2 + total
                           - (c.log() - arb.const_euler()) * (r - 1)
                           - r.log() + (r - 1) * (-1/r).log1p())


def certify_margins():
    assert set(RATIOS) == {*DISCRIMINANTS, 108}
    totals = {r: arb(0) for r in range(2, 14)}
    for d, ratio in RATIOS.items():
        terms = list(prime_power_terms(d, 59))
        for r in totals:
            totals[r] += margin(d, r, terms)
        bound = margin(d, ratio, terms)
        common = margin(d, 59, terms)
        assert bound > arb("0.0139") and common > arb("0.0139")
        assert all(margin(d, r, terms) < 0 for r in range(2, ratio))
        if d == 23:
            assert bound > arb("0.23334")
        if d == 108:
            assert bound > arb("0.21305")
        print(f"conductor {d}, first positive integer ratio {ratio}, margin {bound.str(8)}")
    assert all(totals[r] < 0 for r in range(2, 13))
    assert totals[13] > arb("0.63035")
    at_four = margin(23, 4, list(prime_power_terms(23, 4)))
    assert totals[4] + 156*at_four < 0
    assert totals[4] + 157*at_four > arb("0.12134")
    print(f"combined ratio 13 margin {totals[13].str(9)}")


def signed_primes(d, limit):
    primes = prime_sieve(limit)
    if d in DISCRIMINANTS:
        # The principal norm form represents p iff 4p=m²+d v² with m=v mod 2.
        maximum = 4*limit
        represented = np.zeros(limit + 1, dtype=np.bool_)
        for v in range(isqrt(maximum//d) + 1):
            shift = d*v*v
            m = np.arange(v % 2, isqrt(maximum-shift) + 1, 2, dtype=np.int64)
            represented[(m*m + shift)//4] = True
        residues = {i*i % d for i in range(1, d)}
        for p in range(2, limit + 1):
            if primes[p] and p % d in residues:
                yield p, 2 if represented[p] else -1
    elif d == 108:
        for p in range(7, limit + 1, 6):
            if primes[p]:
                yield p, 2 if pow(2, (p-1)//3, p) == 1 else -1
    else:
        raise ValueError(f"unsupported conductor {d}")


def check_interval(d, start, end):
    r = RATIOS[d]
    den, scale = r*r, 1 << 64
    ps, sums, reciprocal = [], [0], [0]
    for p, a in signed_primes(d, den * end):
        ps.append(p)
        sums.append(sums[-1] + a)
        reciprocal.append(reciprocal[-1] + (scale * a)//p)
    knots = merge((p for p in ps if start*den < p < end*den),
                  (r*p for p in ps if start*den < r*p < end*den),
                  (den*p for p in ps if start < p < end), (start*den, end*den))
    last, count = None, 0
    for n in knots:
        if n == last:
            continue
        last = n
        i, j, k = (bisect_right(ps, n//den), bisect_right(ps, n//r),
                   bisect_right(ps, n))
        integer_part = -r*(sums[j] - sums[i]) + sums[k] - sums[j]
        lower = (den*scale*integer_part + r*n*(reciprocal[j] - reciprocal[i])
                 - den*n*(reciprocal[k] - reciprocal[j] + k-j))
        if lower <= 0:
            raise ArithmeticError(f"nonpositive lower enclosure at {Fraction(n, den)}")
        count += 1
    print(f"conductor {d}: positive on [{start},{end}], checked {count} distinct corners and endpoints")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--end", type=int, default=1_000_000, help="cutoff for conductors 23 and 108")
    parser.add_argument("--family-end", type=int, default=10_000, help="cutoff for the other fifteen")
    args = parser.parse_args()
    ctx.prec = 128
    certify_margins()
    if min(args.end, args.family_end) < 1:
        parser.error("both cutoffs must be positive")
    for d in RATIOS:
        coefficients = (eta_coefficients(2000) if d == 108
                        else theta_coefficients(reduced_forms(d), 2000))
        prime = prime_sieve(2000)
        expected = [(p, coefficients[p]) for p in range(2, 2001)
                    if prime[p] and d % p and coefficients[p]]
        assert expected == list(signed_primes(d, 2000))
        check_interval(d, 1, args.end if d in (23, 108) else args.family_end)


if __name__ == "__main__":
    main()
