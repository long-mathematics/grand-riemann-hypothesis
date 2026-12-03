# /// script
# requires-python = ">=3.10"
# dependencies = ["numpy==2.5.5", "python-flint==0.9.0"]
# ///
"""Enclose five exponentially smoothed level-23 conductor sums.

Run with uv in the repository's scripts directory. The first three columns are
the even/odd prime-power sum, the squarefree trace sum, and the squarefree
cubic-field count of discriminant 69*n^2 (with zero count at n=1). The last
two weight the squarefree sums by square norms of ideals of Q[x]/(x^3-x-1).
All indices are coprime to 138.
"""

from math import gcd, isqrt

import numpy as np
from flint import arb, arb_poly, ctx

from check_level23_eta_prime_sign import eta_coefficients
from check_level23_marked_transfer import prime_sieve, principal_primes


CENTERS = (10, 100, 1000, 10000, 100000)
DECIMALS = 12
TAIL_LENGTH = 80


def coefficients(limit):
    """Construct V and the principal density product on squarefree indices."""
    assert 3*limit < np.iinfo(np.int32).max
    prime = prime_sieve(limit)
    principal = principal_primes(limit, prime)
    eta = eta_coefficients(limit)
    residues = {j*j % 23 for j in range(1, 23)}
    v = np.ones(limit+1, dtype=np.int32)
    main = np.ones(limit+1, dtype=np.int32)
    for prime_index in np.flatnonzero(prime):
        p = int(prime_index)
        if 138 % p == 0:
            v[p::p] = 0
            main[p::p] = 0
            continue
        # The norm form and the eta product independently give the prime trace.
        epsilon = 1 if p % 23 in residues else -1
        trace = 2 if principal[p] else (-1 if epsilon == 1 else 0)
        assert trace == int(eta[p])
        v[p::p] *= trace
        main[p::p] *= 1+epsilon
        if p*p <= limit:
            v[p*p::p*p] = 0
            main[p*p::p*p] = 0
    v[0] = main[0] = 0
    # All Euler products above are bounded by 2^omega(n) <= n at intermediate
    # stages. The cubic-field count for squarefree n>1 is (main(n)+2*V(n))/6.
    numerator = main+2*v
    numerator[1] = 0
    assert np.all(numerator >= 0) and np.all(numerator % 6 == 0)
    cubic_fields = numerator//6
    # From zeta_F=zeta*A, the number i(d) of ideals of norm d is sum_{e|d} a_e.
    # Restrict the completed divisor sum to d coprime to 138. Even the absolute
    # divisor sum is <= sum_{e|d} tau(e) = tau_3(d) <= d^2: an ordered triple
    # of factors of d is determined by its first two entries, both <= d.
    root = isqrt(limit)
    ideals = np.zeros(root+1, dtype=np.int32)
    for e in range(1, root+1):
        ideals[e::e] += eta[e]
    for bad in (2, 3, 23):
        ideals[bad::bad] = 0
    assert ideals[1] == 1 and np.all(ideals >= 0)
    for p in range(2, root+1):
        if prime[p]:
            count = 0 if 138 % p == 0 else (
                3 if principal[p] else (0 if p % 23 in residues else 1))
            assert ideals[p] == count

    # For n=m^2*u with u squarefree there is exactly one possible m.
    # The coefficients of J_V and J_C are i(m)*V(u) and i(m)*N(u).
    # They and all intermediate products fit int32: |V(u)|, N(u) <= u,
    # i(m) <= m^2, hence |i(m)*V(u)|, i(m)*N(u) <= m^2*u <= limit.
    # Distinct square strides can overlap only at zero summands.
    b = np.zeros(limit+1, dtype=np.int32)
    ideal_trace = np.zeros_like(b)
    ideal_fields = np.zeros_like(b)
    for m in range(1, root+1):
        if gcd(m, 138) == 1:
            square = m*m
            trace = v[1:limit//square+1]
            b[square::square] += trace
            if ideals[m]:
                ideal_trace[square::square] += ideals[m]*trace
                ideal_fields[square::square] += ideals[m]*cubic_fields[1:limit//square+1]
    assert np.all(ideal_fields >= 0)
    return b, v, cubic_fields, ideal_trace, ideal_fields


def exponential_sum(values, center):
    """Evaluate the polynomial by blocks at exp(-1/X), with an absolute tail."""
    limit = TAIL_LENGTH*center
    ratio = (-arb(1)/center).exp()
    size = 4096
    stride = ratio**size
    value = arb(0)
    for start in reversed(range(0, limit+1, size)):
        block = values[start:min(start+size, limit+1)].tolist()
        value = value*stride + arb_poly(block)(ratio)
    # Each of the five coefficients has absolute value <= n, also beyond the cutoff.
    tail = ratio**(limit+1)*(1/(1-ratio)**2 + limit/(1-ratio))
    return value+arb(0, tail.upper())


def format_scaled(integer):
    units = 10**DECIMALS
    return ("-" if integer < 0 else "") + f"{abs(integer)//units}.{abs(integer)%units:0{DECIMALS}d}"


def enclose(value):
    units = 10**DECIMALS
    lower = int((units*value).lower().floor().unique_fmpz())
    upper = int((units*value).upper().ceil().unique_fmpz())
    assert upper-lower == 1
    return f"[{format_scaled(lower)}, {format_scaled(upper)}]"


def main():
    ctx.prec = 160
    arrays = coefficients(TAIL_LENGTH*max(CENTERS))
    print("X | S(X) | V(X) | C(X) | J_V(X) | J_C(X)")
    for center in CENTERS:
        print(center, *(enclose(exponential_sum(column, center)) for column in arrays),
              sep=" | ", flush=True)


if __name__ == "__main__":
    main()
