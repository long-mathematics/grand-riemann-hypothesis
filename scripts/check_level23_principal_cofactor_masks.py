# /// script
# requires-python = ">=3.10"
# dependencies = ["numpy==2.5.5", "python-flint==0.9.0"]
# ///
"""Enclose the short sum and long tail of the squarefree principal mask."""
from math import isqrt

from flint import arb, arb_poly, ctx, fmpq_series

from check_level23_eta_prime_sign import eta_coefficients
from check_level23_marked_transfer import prime_sieve, verified_principal_primes


CENTERS = (1000, 10000, 100000)
BLOCK = 4096


def euler_coefficients():
    """Check the three class rows used at the fourth and fifth degrees."""
    u = fmpq_series([0, 1], prec=6)
    j_rows = ((1+6*u)*(1-u)**6, (1-u**2)**3, (1-u**3)**2)
    assert [row[2] for row in j_rows] == [-21, -3, 0]
    h_rows = ((1+2*u)*(1-u)**2*(1-u**3)**2/(1-u**2)**3,
              (1-u**6)/(1-u**4), (1-u**9)/(1-u**6))
    assert [(row[4], row[5]) for row in h_rows] == [(-3, 6), (1, 0), (0, 0)]


def trace_coefficients(limit):
    """The eta coefficient gives the product of traces at squarefree indices."""
    trace = eta_coefficients(limit)
    for p in (2, 3, 23):
        trace[p::p] = 0
    primes = prime_sieve(isqrt(limit))
    for p in range(2, len(primes)):
        if primes[p]:
            trace[p*p::p*p] = 0
    return trace


def principal_weights(limit, split, excluded):
    weights = [0] * (limit+1)
    weights[1] = 1
    for p in range(2, limit+1):
        if split[p] and p not in excluded:
            # Descending order prevents using a split prime twice.
            for m in range(limit//p, 0, -1):
                weights[m*p] += 6*weights[m]
    return weights


def cofactor_term(trace, degree, n, x):
    """Evaluate the truncated inner Dirichlet sum by block Horner."""
    ratio = (-arb(n*n)/x).exp()
    stride = ratio**BLOCK
    value = arb(0)
    for start in range(degree//BLOCK*BLOCK, -1, -BLOCK):
        coeff = trace[start:min(start+BLOCK, degree+1)].tolist()
        value = value*stride + arb_poly(coeff)(ratio)
    return value


def components(x, trace, weights):
    limit = 80*x
    short, long = arb(0), arb(0)
    for n in range(1, isqrt(limit)+1):
        if weights[n]:
            value = weights[n]*cofactor_term(trace, limit//(n*n), n, x)
            if n*n <= x:
                short += value
            else:
                long += value
    # A contributing m=n² f has its unique squarefree part f. Since each
    # allowed p>=59, b(n)<=n and |trace(f)|<=f. Each sum's tail is <=
    # sum_{m>limit} m exp(-m/X), including the uncomputed cofactors.
    ratio = (-arb(1)/x).exp()
    tail = ratio**(limit+1)*(limit/(1-ratio)+1/(1-ratio)**2)
    radius = arb(0, tail.upper())
    return short+radius, long+radius


def main():
    ctx.prec = 160
    euler_coefficients()
    limit = 80*max(CENTERS)
    trace = trace_coefficients(limit)
    checks = max(59*101, isqrt(limit))
    split = verified_principal_primes(checks, prime_sieve(checks))
    unmasked_short = unmasked_full = None
    for excluded in ((), (59,)):
        weights = principal_weights(checks, split, excluded)
        assert weights[1] == 1 and weights[59*59] == 0
        assert weights[59*101] == (0 if excluded else 36)
        for x in CENTERS:
            short, long = components(x, trace, weights)
            assert long > 0
            assert (short > 0) if x == 100000 else (short < 0)
            print(f"X={x} excluded={excluded} short={short.str(15)} "
                  f"long={long.str(15)} full={(short+long).str(15)}", flush=True)
            if x == max(CENTERS) and not excluded:
                unmasked_short, unmasked_full = short, short+long
            if x == max(CENTERS) and excluded:
                assert short+long > unmasked_full

    x = max(CENTERS)
    excluded = {p for p in range(isqrt(x)+1, isqrt(4*x)+1) if split[p]}
    weights = principal_weights(checks, split, excluded)
    short, long = components(x, trace, weights)
    drop = unmasked_full - (short+long)
    assert short.overlaps(unmasked_short) and long > 0
    assert drop > 3*(-arb(4)).exp()*len(excluded)
    print(f"X={x} removed {len(excluded)} split primes in [sqrt(X),2sqrt(X)] "
          f"with full-sum decrease {drop.str(15)}", flush=True)


if __name__ == "__main__":
    main()
