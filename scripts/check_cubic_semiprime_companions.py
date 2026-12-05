# /// script
# requires-python = ">=3.10"
# dependencies = ["numpy==2.5.5", "python-flint==0.9.0"]
# ///
"""Check triangular signs after deleting semiprimes and all proper prime powers."""
from math import factorial, isqrt, lcm, prod

import numpy as np

from check_class_three_zero_height import reduced_forms, theta_coefficients
from check_cubic_prime_covariance import endpoint
from check_level23_marked_transfer import prime_sieve
from check_pure_cubic_local_deficit import eta_coefficients


def hecke_coefficients(conductor, limit):
    if conductor == 23:
        a = np.array(theta_coefficients(reduced_forms(23), limit), dtype=np.int64)
        a[::23] = 0
    else:
        a = np.array(eta_coefficients(limit), dtype=np.int64)
        a[::2] = a[::3] = 0
    return a


def twice_coefficients(conductor, limit, primes):
    a = hecke_coefficients(conductor, limit)
    # 2h = 4a - a*a for n>1. Pair the two complementary divisors.
    maximum = int(np.abs(a).max())
    assert (4 + 2*isqrt(limit))*maximum**2 < 2**63
    twice = 4*a
    for d in range(1, isqrt(limit)+1):
        if a[d]:
            twice[d*d] -= a[d]**2
            twice[d*(d+1)::d] -= 2*a[d]*a[d+1:limit//d+1]
    twice[1] = 0
    assert np.array_equal(twice[primes], 2*a[primes])
    for i, p in enumerate(primes):
        p = int(p)
        if p*p > limit:
            break
        partners = primes[i+1:primes.searchsorted(limit//p, side="right")]
        assert not np.any(twice[p*partners])
        power = p*p
        while power <= limit:
            twice[power] = 0
            power *= p
    return twice


def signs(twice, first, last):
    size = len(twice)
    coefficient_bound = int(np.max(np.abs(twice)))
    assert size*max(coefficient_bound, coefficient_bound**2) < 2**63
    prefix = np.cumsum(twice)
    square_mass = np.cumsum(twice**2)
    largest_prefix = max(1, int(np.max(np.abs(prefix))))
    assert 8*size*largest_prefix**2 < 2**63
    assert 4*size*int(square_mass[-1]) < 2**63
    linear = np.cumsum(prefix)
    quadratic = np.cumsum(prefix**2)
    square_total = np.cumsum(square_mass)
    local = np.arange(first, last+1, dtype=np.int64)
    end = np.fromiter((endpoint(n) for n in range(first, last+1)), dtype=np.int64)
    energy = (quadratic[end]-quadratic[local]
              - 2*prefix[local]*(linear[end]-linear[local])
              + (end-local)*prefix[local]**2)
    diagonal = square_total[end]-square_total[local]-(end-local)*square_mass[local]
    assert np.all(energy >= 0) and np.all(diagonal > 0)
    for n in (first, first+1, (first+last)//2, last-1):
        z = endpoint(n)
        weights = range(z-n, 0, -1)
        previous = direct = 0
        for weight, value in zip(weights, twice[n+1:z+1].tolist()):
            direct += 2*weight*value*previous
            previous += value
        assert direct == int(energy[n-first])-int(diagonal[n-first])
    return tuple(int(np.count_nonzero(v)) for v in
                 (energy < diagonal, energy == diagonal, energy > diagonal))


def scaled_logarithms(a, divisors, degree):
    """Exact polynomial coefficients on a divisor-closed domain."""
    scale = lcm(*range(1, degree+1))
    power = {1: 1}
    total = dict.fromkeys(divisors, 0)
    for j in range(1, degree+1):
        power = {n: sum(a[d]*power.get(n//d, 0) for d in factors if d > 1)
                 for n, factors in divisors.items()}
        weight = (-1)**(j-1)*(scale//j)
        for n in total:
            total[n] += weight*power[n]
        yield scale, total


def check_truncated_logarithms(conductor, limit=4096, degree=6):
    a = hecke_coefficients(conductor, limit).tolist()
    primes = [p for p, flag in enumerate(prime_sieve(limit)) if flag]
    factorization = [{} for _ in range(limit+1)]
    for p in primes:
        for n in range(p, limit+1, p):
            m = n
            exponent = 0
            while m % p == 0:
                m //= p
                exponent += 1
            factorization[n][p] = exponent
    divisors = {n: [] for n in range(1, limit+1)}
    for d in range(1, limit+1):
        for n in range(d, limit+1, d):
            divisors[n].append(d)

    counts = []
    for j, (scale, coefficients) in enumerate(scaled_logarithms(a, divisors, degree), 1):
        vanished = 0
        signs = [0, 0, 0]
        for n, factors in enumerate(factorization):
            if len(factors) < 2:
                continue
            omega = sum(factors.values())
            if omega <= j:
                assert coefficients[n] == 0
                vanished += 1
            elif omega == j+1:
                multiplicity = prod(factorial(e) for e in factors.values())
                traces = prod(a[p]**e for p, e in factors.items())
                assert multiplicity*coefficients[n] == (-1)**(j+1)*scale*factorial(j)*traces
                signs[1+(coefficients[n] > 0)-(coefficients[n] < 0)] += 1
        counts.append((vanished, *signs))

    # Some first-layer signs occur beyond the complete small range. Check
    # q^j p for each degree with both splitting signs of the final prime.
    q = next(p for p in primes if a[p] == -1)
    negative = next(p for p in primes if p != q and a[p] == -1)
    positive = next(p for p in primes if a[p] == 2)
    qpower = [1, a[q]]
    for _ in range(2, degree+1):
        qpower.append(a[q]*qpower[-1]-qpower[-2])
    for p in (negative, positive):
        local = {q**j*p**e: qpower[j]*a[p]**e
                 for j in range(degree+1) for e in range(2)}
        local_divisors = {n: [d for d in local if n % d == 0] for n in local}
        for j, (scale, coefficients) in enumerate(scaled_logarithms(local, local_divisors, degree), 1):
            assert coefficients[q**j*p] == scale*(-1)**(j+1)*a[q]**j*a[p]
    print(f"conductor {conductor}, degrees 1 through {degree}, "
          f"(vanished, first-layer negative, zero, positive) through {limit}: {counts}; "
          f"{2*degree} additional prime-power-times-prime sign checks")


if __name__ == "__main__":
    first, last = 100_000, 1_000_000
    assert (first.bit_length()-1).bit_length() == (last.bit_length()-1).bit_length()
    limit = endpoint(last)
    primes = np.flatnonzero(np.frombuffer(prime_sieve(limit), dtype=np.uint8))
    for conductor in (23, 108):
        check_truncated_logarithms(conductor)
        result = signs(twice_coefficients(conductor, limit, primes), first, last)
        print(f"conductor {conductor}, N in [{first},{last}], "
              f"negative, zero, positive counts {result}")
        assert result == {23: (900_001, 0, 0), 108: (861_416, 0, 38_585)}[conductor]
