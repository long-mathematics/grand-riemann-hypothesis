# /// script
# requires-python = ">=3.10"
# dependencies = ["numpy==2.5.5", "python-flint==0.9.0"]
# ///
"""Certify a Nicolas product and all upward crossings for p=x²+23y²."""
import argparse
from math import isqrt, prod

import numpy as np
from flint import arb, ctx

from check_level23_marked_transfer import prime_sieve, verified_principal_primes
from check_level23_prime_product import residue


def log_normalization(limit):
    """Bound the infinite omitted Euler product by a finite product and its tail."""
    primes = prime_sieve(limit)
    split = verified_principal_primes(limit, primes)
    residues = {j*j % 23 for j in range(1, 23)}
    value = (arb.const_euler() + (3*arb.pi()/arb(23).sqrt()).log()
             + 2*residue().log() + 3*(arb(22)/23).log())
    for degree, multiplicity in [(2, 3), (3, 2)]:
        powers = []
        for p in range(2, limit+1):
            if not primes[p] or p == 23 or split[p]:
                continue
            if (degree == 2) == (p % 23 not in residues):
                powers.append(p**degree)
        for i in range(0, len(powers), 64):
            block = powers[i:i+64]
            value += multiplicity*(arb(prod(n-1 for n in block))/prod(block)).log()
    # At each omitted p only one degree occurs. -m log(1-p^-f) <= 4/p².
    return value.union(value-arb(4)/limit)


def represented_primes(limit, width=2**22):
    """Use a segmented prime sieve, and mark all x²+23y² in the same segment."""
    base_limit = isqrt(limit)
    prime = prime_sieve(base_limit)
    small = [p for p in range(2, base_limit+1) if prime[p]]
    for low in range(0, limit+1, width):
        high = min(low+width-1, limit)
        is_prime = np.ones(high-low+1, dtype=np.bool_)
        for p in small:
            if p*p > high:
                break
            start = max(p*p, ((low+p-1)//p)*p)
            is_prime[start-low::p] = False
        represented = np.zeros(high-low+1, dtype=np.bool_)
        for y in range(1, isqrt(high//23)+1):
            constant = 23*y*y
            start = isqrt(low-constant-1)+1 if low > constant else 0
            start += (start+y) % 2 == 0
            xs = np.arange(start, isqrt(high-constant)+1, 2, dtype=np.int64)
            represented[xs*xs+constant-low] = True
        ps = np.flatnonzero(is_prime & represented) + low
        yield ps[ps > 23].tolist()


class Certificate:
    def __init__(self, normalization):
        self.normalization = normalization
        self.theta = arb(0)
        self.log_product = arb(0)
        self.count = 0
        self.crossings = []

    def certify(self, block):
        if not block:
            return
        denominator = prod(block)
        theta_end = self.theta + 6*arb(denominator).log()
        product_end = self.log_product + 6*(arb(prod(p-1 for p in block))/denominator).log()
        # The log-log factor is increasing; the product factor is decreasing.
        sign_bound = self.normalization + theta_end.log().log() + self.log_product
        no_crossing = theta_end < block[0] or self.theta > block[-1]
        if len(block) > 1 and (not no_crossing or not sign_bound < 0):
            mid = len(block)//2
            self.certify(block[:mid])
            self.certify(block[mid:])
            return
        if len(block) == 1:
            q = block[0]
            value = self.normalization + theta_end.log().log() + product_end
            if not value < 0:
                raise ArithmeticError(f"Product sign unresolved at {q}: {value}")
            if not no_crossing:
                if not self.theta < q or not theta_end > q:
                    raise ArithmeticError(f"Crossing unresolved at {q}")
                # Interpolate the last multiplicity so that the new theta equals q.
                log_q = arb(q).log()
                fraction = (q-self.theta)/log_q
                partial = self.normalization + log_q.log() + self.log_product
                partial += fraction*(-1/arb(q)).log1p()
                if not partial < 0:
                    raise ArithmeticError(f"Interpolated sign unresolved at {q}")
                self.crossings.append((q, value, partial))
        self.theta, self.log_product = theta_end, product_end
        self.count += len(block)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--limit", type=int, default=10**9)
    args = parser.parse_args()
    if not 59 <= args.limit <= np.iinfo(np.int64).max:
        parser.error("use a cutoff of at least 59 that fits in a signed 64-bit integer")
    ctx.prec = 128
    normalization = log_normalization(2_000_000)
    cert = Certificate(normalization)
    check_bound = min(10000, args.limit)
    primes = prime_sieve(check_bound)
    expected = verified_principal_primes(check_bound, primes)
    assert [p for block in represented_primes(check_bound, 511) for p in block] == [
        p for p in range(check_bound+1) if expected[p]]
    for segment in represented_primes(args.limit):
        for i in range(0, len(segment), 128):
            cert.certify(segment[i:i+128])
    print(f"log normalization {normalization}")
    print(f"All {cert.count} represented primes in [59, {args.limit}] have negative normalized log product.")
    print(f"Upward crossings ({len(cert.crossings)}): {[r[0] for r in cert.crossings]}")
    if cert.crossings:
        raw = max(value.upper() for _, value, _ in cert.crossings)
        interpolated = max(value.upper() for _, _, value in cert.crossings)
        print(f"Upper bounds on crossing log products: ordinary {raw}, interpolated {interpolated}")
    if args.limit == 10**9:
        assert cert.count == 8_474_030 and len(cert.crossings) == 14
        assert cert.crossings[0][0] == 249_708_961 and cert.crossings[-1][0] == 249_754_543


if __name__ == "__main__":
    main()
