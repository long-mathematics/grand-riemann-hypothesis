# /// script
# requires-python = ">=3.10"
# dependencies = ["numpy==2.5.5", "python-flint==0.9.0"]
# ///
"""Compare norm-one denominator counts, cubic splitting, and independent theta series."""
from math import gcd, isqrt

from check_class_three_zero_height import reduced_forms, theta_coefficients
from check_level23_marked_transfer import prime_sieve
from check_pure_cubic_local_deficit import eta_coefficients


def verify(d, limit=8192):
    bad = 23 if d == 23 else 6
    theta = (theta_coefficients(reduced_forms(23), limit) if d == 23
             else eta_coefficients(limit))
    prime = prime_sieve(limit)
    least = list(range(limit + 1))
    for p in range(2, isqrt(limit) + 1):
        if prime[p]:
            for n in range(p*p, limit + 1, p):
                if least[n] == n:
                    least[n] = p
    traces = {}
    for p in range(2, limit + 1):
        if prime[p] and gcd(p, bad) == 1:
            if d == 23:
                roots = sum((x*x*x - x - 1) % p == 0 for x in range(p))
            else:
                roots = sum((x*x*x - 2) % p == 0 for x in range(p))
            traces[p] = roots - 1
            assert traces[p] in (-1, 0, 2)
    assert traces[2 if d == 23 else 7] == -1
    fibre = [0] * (limit + 1)
    fibre[1] = 1
    for n in range(2, limit + 1):
        if gcd(n, bad) != 1:
            continue
        p, m, exponent = least[n], n, 0
        while m % p == 0:
            exponent += 1
            m //= p
        trace = traces[p]
        if trace == -1 and exponent % 3 == 0:
            trace = 2
        fibre[n] = fibre[m] * trace
    lifted = [0] * (limit + 1)
    for m in range(1, isqrt(limit) + 1):
        if gcd(m, bad) == 1:
            for n in range(1, limit//(m*m) + 1):
                lifted[m*m*n] += fibre[n]
    for n in range(1, limit + 1):
        assert lifted[n] == (theta[n] if gcd(n, bad) == 1 else 0)
    print(f"conductor {d}: all {limit} coefficients agree; witness trace -1")


if __name__ == "__main__":
    verify(23)
    verify(108)
