# /// script
# requires-python = ">=3.10"
# dependencies = ["numpy==2.5.5", "python-flint==0.9.0"]
# ///
"""Certify the positive deficit of the splitting primes of x^3-2 on ratio-five shells."""
import argparse
from math import isqrt

from flint import arb, ctx

from check_class_three_prime_products import cubic_invariants, quadratic_mass
from check_level23_marked_transfer import prime_sieve
from check_level23_local_deficit import certify_centers


def eta_coefficients(limit):
    """Compute the eta(6z)eta(18z) coefficients from the two pentagonal series."""
    chi = {1: 1, 5: -1, 7: -1, 11: 1}
    coefficients = [0] * (limit + 1)
    for m in range(1, isqrt(4*limit) + 1):
        if m % 12 not in chi:
            continue
        for n in range(1, isqrt((4*limit - m*m)//3) + 1):
            if n % 12 in chi:
                exponent, remainder = divmod(m*m + 3*n*n, 4)
                assert remainder == 0
                coefficients[exponent] += chi[m % 12] * chi[n % 12]
    return coefficients


def shell_margin():
    """Certify the mass and kernel with the actual ramified Euler factors."""
    _, cubic_mass = cubic_invariants(108, eta_coefficients(230))
    mass = 2 + arb.const_euler() - (4 * arb.pi()).log() + quadratic_mass(3) + 2*cubic_mass
    assert arb("1.5900637701962") < mass < arb("1.5900637701964")
    kronecker = (mass - 2 - arb(34992).log() + 6*(arb.const_euler() + (2*arb.pi()).log()))/2

    # At 2 there is one prime of norm 4, and at 3 one prime of norm 3.
    # 5 has residue degree 2. These are all the contributions through 5.
    ratio = arb(5)
    prime_terms = 2*arb(2).log()*(ratio/4 - 1) + arb(3).log()*(ratio/3 - 1)
    kernel = (prime_terms - ratio*ratio.log() + (1 + kronecker)*(ratio-1)
              - 2*ratio.log() + mass + 3*(ratio-1)*(-1/ratio).log1p()) / ratio.sqrt()
    t = 6/ratio.sqrt()
    margin = 8*(t-2) - t*mass + 2*kernel
    assert arb("1.1645560536769") < margin < arb("1.1645560536771")
    return mass, kernel, margin


def split_primes(limit):
    prime = prime_sieve(limit)
    return [p for p in range(7, limit + 1, 6)
            if prime[p] and pow(2, (p-1)//3, p) == 1]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--limit", type=int, default=10**7)
    limit = parser.parse_args().limit
    if limit < 1:
        parser.error("require a positive cutoff")
    ctx.prec = 160
    mass, kernel, margin = shell_margin()
    print(f"Splitting-field zero mass {mass}; kernel at log 5 {kernel}")
    print(f"RH lower margin for B/sqrt(x) {margin}", flush=True)
    count = certify_centers(split_primes(5*limit), 5, limit)
    if limit == 10**7:
        assert count == 110587


if __name__ == "__main__":
    main()
