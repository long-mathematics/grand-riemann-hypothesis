# /// script
# requires-python = ">=3.10"
# dependencies = ["numpy==2.5.5", "python-flint==0.9.0"]
# ///
"""Enclose the limiting mean and RMS of the cofactor sum over quadratic fields."""
import argparse
from fractions import Fraction
from itertools import product
from math import gcd, isqrt, prod

from flint import arb, arb_poly, ctx

from check_level23_eta_prime_sign import eta_coefficients
from check_level23_marked_transfer import prime_sieve
from check_level23_norm_square_cutoff import cubic_roots, prime_divisors


def check_local_average():
    # Exhaust all valuations and signs with their exact local probabilities.
    primes = [5, 13, 29, 59, 101]
    traces = [cubic_roots(p) - 1 for p in primes]
    subsets = list(product([False, True], repeat=len(primes)))
    # A deterministic nonconstant coefficient on every squarefree cofactor.
    kernel = [prod(p for p, choose in zip(primes, subset) if choose) % 19 - 8
              for subset in subsets]
    total_mean = Fraction(0)
    total_second = Fraction(0)
    for signs in product([-1, 0, 1], repeat=len(primes)):
        probability = prod(Fraction(p if sign else 2, 2*(p+1))
                           for p, sign in zip(primes, signs))
        weights = [a*a + a*z for a, z in zip(traces, signs)]
        value = sum(k * prod(w for w, take in zip(weights, subset) if take)
                    for k, subset in zip(kernel, subsets))
        total_mean += probability * value
        total_second += probability * value**2
    diagonal = Fraction(0)
    for support in subsets:
        coefficient = 0
        for k, subset in zip(kernel, subsets):
            if all(not bit or take for bit, take in zip(support, subset)):
                coefficient += k * prod(a if bit else a*a
                                        for a, take, bit in zip(traces, subset, support)
                                        if take)
        if not any(support):
            assert coefficient == total_mean
        diagonal += coefficient**2 * prod(Fraction(p, p+1)
                                          for p, take in zip(primes, support) if take)
    assert diagonal == total_second


def check_cofactor_inversion():
    primes = [p for p in [5, 13, 29, 59, 101] if cubic_roots(p) != 1]
    traces = [cubic_roots(p) - 1 for p in primes]
    subsets = [tuple(i for i, take in enumerate(bits) if take)
               for bits in product([False, True], repeat=len(primes))]
    subsets = [s for s in subsets if prod(primes[i] for i in s) <= 3000]
    variances = {s: prod(Fraction(primes[i], primes[i]+1) for i in s) for s in subsets}
    moments = {s: prod(-traces[i] for i in s) for s in subsets}
    weights = {s: Fraction(moments[s], variances[s]) for s in subsets}
    cofactor_means = dict.fromkeys(subsets, 0)
    norm_squared = 0
    for signs in product([-1, 0, 1], repeat=len(primes)):
        prob = prod(Fraction(p if z else 2, 2*(p+1)) for p, z in zip(primes, signs))
        conditioner = sum(weights[s] * prod(signs[i] for i in s) for s in subsets)
        norm_squared += prob * conditioner**2
        for s in subsets:
            local = prod(traces[i] * (traces[i]+signs[i]) for i in s)
            cofactor_means[s] += prob * conditioner * local
    assert cofactor_means == {s: int(not s) for s in subsets}
    assert norm_squared == sum(weights[s] * moments[s] for s in subsets)


def moments(x):
    limit = 64*x
    eta = eta_coefficients(limit)
    for p in (2, 3, 23):
        eta[p::p] = 0
    cutoff = isqrt(limit)
    primes = prime_sieve(cutoff)
    for p in range(2, cutoff+1):
        if primes[p]:
            eta[p*p::p*p] = 0
    factors = prime_divisors(cutoff)
    nonzero = [i for i in range(1, cutoff+1) if eta[i]]
    block = 512
    polynomials = [arb_poly(eta[j:j+block].tolist()) for j in range(0, limit+1, block)]
    kernel = {}
    for n in nonzero:
        square = n*n
        degree = limit//square
        ratio = (-arb(square)/x).exp()
        top = degree//block
        value = arb_poly(eta[top*block:degree+1].tolist())(ratio)
        stride = ratio**block
        for j in range(top-1, -1, -1):
            value = stride*value + polynomials[j](ratio)
        kernel[n] = value
    mean = arb(0)
    second = arb(0)
    for r in nonzero:
        inner = arb(0)
        for m in nonzero:
            if r*m > cutoff:
                break
            if gcd(r, m) == 1:
                inner += int(eta[m])**2*kernel[r*m]
        if r == 1:
            mean = inner
        coefficient = int(eta[r])*inner
        variance = prod(arb(p)/(p+1) for p in factors[r])
        second += variance*coefficient**2
    # j=k*n^2 with squarefree k determines k and n uniquely. Each coefficient
    # in every sign configuration has modulus at most k*n <= j, including
    # the ramified choices. Minkowski gives the same tail for the L2 norm.
    ratio = (-arb(1)/x).exp()
    tail = ratio**(limit+1)*(limit/(1-ratio)+1/(1-ratio)**2)
    error = arb(0, tail.upper())
    return mean+error, second.sqrt()+error


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("scales", nargs="*", type=int, default=[100, 1000, 10000])
    args = parser.parse_args()
    if not args.scales or min(args.scales) < 2:
        parser.error("scales must be integers at least 2")
    ctx.prec = 160
    check_local_average()
    check_cofactor_inversion()
    for scale in args.scales:
        mean, rms = moments(scale)
        print(f"X={scale}  mean {mean}  RMS {rms}  RMS/X^(1/4) {rms/arb(scale).sqrt().sqrt()}")
