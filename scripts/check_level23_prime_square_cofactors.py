# /// script
# requires-python = ">=3.10"
# dependencies = ["numpy==2.5.5", "python-flint==0.9.0"]
# ///
"""Certified exponentially smoothed square-cofactor sum over split primes.

Run with uv in the repository scripts directory, or add that directory to
PYTHONPATH. Optional --centers takes a list of positive integer scales X.
"""

import argparse
from math import gcd, isqrt

import numpy as np
from flint import arb, arb_poly, ctx

from check_level23_eta_prime_sign import eta_coefficients
from check_level23_marked_transfer import cubic_splits, prime_sieve, principal_primes


FIRST = 59
BLOCK = 1024
CROSSING = (48227426, 48227427)


def cutoff(x):
    # Keeping the first possible term even for tiny scales also gives a
    # relative sign check when exp(-59^2/X) itself is extremely small.
    return FIRST**2 + 80*x


def data(largest):
    whole_limit = cutoff(largest)
    factor_limit = whole_limit//FIRST**2
    prime_limit = max(factor_limit, isqrt(whole_limit))
    prime = prime_sieve(prime_limit)
    identity = principal_primes(prime_limit, prime)
    residues = {j*j % 23 for j in range(1, 23)}
    eta = eta_coefficients(max(2, factor_limit))
    v = np.ones(factor_limit+1, dtype=np.int32)
    assert factor_limit < np.iinfo(np.int32).max
    # The first factor uses the Frobenius type, and V agrees with the eta
    # coefficient on squarefree good integers by multiplicativity.
    for pi in np.flatnonzero(prime[:factor_limit+1]):
        p = int(pi)
        if 138 % p == 0:
            v[p::p] = 0
        else:
            trace = 2 if identity[p] else (-1 if p % 23 in residues else 0)
            assert trace == int(eta[p])
        if p*p <= factor_limit:
            v[p*p::p*p] = 0
    v *= eta[:factor_limit+1]
    v[0] = 0
    primes = []
    for p in range(2, isqrt(whole_limit)+1):
        if prime[p] and 138 % p:
            # Independent polynomial Frobenius and principal norm-form checks.
            assert bool(identity[p]) == cubic_splits(p)
            if identity[p]:
                primes.append(p)
    assert primes[0] == FIRST
    blocks = [arb_poly(v[i:i+BLOCK].tolist()) for i in range(0, len(v), BLOCK)]
    return v, primes, blocks


def sum_at(x, v, primes, blocks):
    limit = cutoff(x)
    result = arb(0)
    for p in primes:
        square = p*p
        if square > limit:
            break
        degree = limit//square
        ratio = (-arb(square)/x).exp()
        start = degree//BLOCK*BLOCK
        # The top block generally ends before the cached polynomial does.
        local = arb_poly(v[start:degree+1].tolist())(ratio)
        stride = ratio**BLOCK
        for i in range(start//BLOCK-1, -1, -1):
            local = local*stride + blocks[i](ratio)
        result += local
    # An n with nonzero coefficient has a unique n=p^2*f with f squarefree.
    # Its absolute coefficient is <= f <= n, so the tail has a closed bound.
    r = (-arb(1)/x).exp()
    tail = r**(limit+1)*(limit/(1-r)+1/(1-r)**2)
    return result + arb(0, tail.upper())


def independent_small_check(x, certified):
    """Use explicit modular roots and trial factorization at a small scale."""
    limit = cutoff(x)
    traces = {}
    for p in range(2, isqrt(limit)+1):
        if all(p%d for d in range(2, isqrt(p)+1)):
            traces[p] = sum((a**3-a-1) % p == 0 for a in range(p))-1
    total = arb(0)
    for p, trace in traces.items():
        if trace != 2 or 138 % p == 0:
            continue
        for f in range(1, limit//(p*p)+1):
            if gcd(f, 138) > 1:
                continue
            weight = 1
            for q, aq in traces.items():
                if f % q == 0:
                    if f % (q*q) == 0:
                        weight = 0
                        break
                    weight *= aq
            total += weight*(-arb(p*p*f)/x).exp()
    # At x=1000, every prime factor encountered above is within the table.
    assert limit//FIRST**2 <= isqrt(limit) and certified.contains(total)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--centers", nargs="+", type=int,
                        default=sorted([10**j for j in range(1, 9)] + list(CROSSING)))
    args = parser.parse_args()
    if any(x <= 0 for x in args.centers):
        parser.error("the scales must be positive")
    ctx.prec = 160
    v, primes, blocks = data(max(1000, *args.centers))
    independent_small_check(1000, sum_at(1000, v, primes, blocks))
    answers = {}
    for x in args.centers:
        result = sum_at(x, v, primes, blocks)
        assert result > 0 or result < 0
        answers[x] = result
        print(f"{x}: {result.str(19)}", flush=True)
    if all(x in answers for x in CROSSING):
        left, right = CROSSING
        assert answers[left] > 0 > answers[right]
        # The secant and a uniform curvature bound also prove strict decrease
        # on the certified unit interval. Set z=p^2*f/X and use
        # |z^2-2z|*exp(-z/2) <= max(16/e^2,4/e) < 3.
        # For a>0, sum_f tau(f)*exp(-f/a) <= a*(3+log^+a): integrate
        # sum_(f<=t) tau(f) <= t*(1+log^+t), using log^+(t/a) <= t/a.
        # Finally sum_(p>=59) 1/p^2 <= 1/58.  This bounds the actual,
        # untruncated |P''(X)| by 6*(3+log(2X))/(58X).
        curvature = 6*(3+arb(2*right).log())/(58*left)
        slope = (answers[right]-answers[left])/(right-left)
        assert slope+(right-left)*curvature < 0
        print("Exactly one zero in the indicated unit interval.")


if __name__ == "__main__":
    main()
