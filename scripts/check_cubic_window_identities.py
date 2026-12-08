"""Exact small models of the prime windows and the split Euler products."""
from fractions import Fraction
from itertools import combinations, product
from math import comb, isqrt, prod

from check_cubic_heavy_prime_masks import trace
from verify_level108_cofactors import eta_coefficients


def check_windows():
    # In (sqrt(y/12), sqrt(y/8)] compare the original sharp cofactor
    # weight, in units of log 7, with the diagonal-subtracted square.
    a = eta_coefficients(128)
    assert [(i, a[i]) for i in range(2, 13) if a[i]] == [(7, -1)]
    primes = [p for p in range(5, 128) if all(p % d for d in range(2, isqrt(p)+1))]
    assert all(a[p] == trace(108, p) for p in primes)
    # Every endpoint and both neighboring half-integers, without square roots.
    ys = {k*p*p + delta for p in primes for k in (16, 24) for delta in (-1, 0, 1)
          if k*p*p + delta < 16*128**2}
    signs = set()
    for twice_y in ys:
        band = [p for p in primes if twice_y//24 < p*p <= twice_y//16]
        total = 0
        for p, q in combinations(band, 2):
            t = twice_y // (2*p*q)
            assert 8 <= t <= 11
            total += a[p]*a[q]*sum(a[2:t+1])
        assert 2*total == sum(a[p]**2 for p in band) - sum(a[p] for p in band)**2
        signs.add((total > 0) - (total < 0))
    assert signs == {-1, 0, 1}
    print(len(ys), "sharp window samples, including both signs and zero")


def check_divisors(degree, order):
    # Formal variables correspond to two different split primes.
    # Logarithmic differentiation is checked separately in both coordinates.
    indices = list(product(range(8), repeat=2))
    unit = {(0, 0): 1}
    reduced = {(i, j): comb(degree+i-1, i)*comb(degree+j-1, j)
               for i, j in indices if i+j}
    power, poly = unit, dict.fromkeys(indices, 0)
    for k in range(1, order+1):
        power = {(i, j): sum(reduced.get((i-u, j-v), 0)*power.get((u, v), 0)
                             for u in range(i+1) for v in range(j+1))
                 for i, j in indices}
        for n in indices:
            poly[n] += Fraction((-1)**(k-1)*power[n], k)
    for i, j in indices:
        for u, v in ((i, j), (j, i)):
            remainder = degree*sum(power[k, v] for k in range(u))
            assert u*poly[i, j] == degree*(u > 0 and v == 0) - remainder
            assert remainder >= 0 and (not remainder or u+v >= order+1)


def check_packets():
    # An actual 2,-1,-1 triple for conductor 108. Integer shifts here
    # test the translation algebra independently of the analytic estimates.
    primes = (31, 7, 13)
    a = [trace(108, p) for p in primes]
    assert a == [2, -1, -1]
    for m in range(1, 7):
        for degree in range(m+2):
            direct = sum(prod(a[i] for i in slots)*sum(primes[i] for i in slots)**degree
                         for slots in product(range(3), repeat=m))
            grouped = sum(comb(m, i)*comb(m-i, j)*2**i*(-1)**(m-i)
                          * (31*i+7*j+13*(m-i-j))**degree
                          for i in range(m+1) for j in range(m-i+1))
            assert direct == grouped
            if degree < m:
                assert direct == 0
    # The pair identity is independent of the spline used for the weights.
    samples = [[a[i]*(p-j)**2 for i, p in enumerate(primes)] for j in range(9)]
    pairs = sum(u*v for row in samples for u, v in combinations(row, 2))
    assert 2*pairs + sum(v*v for row in samples for v in row) == sum(sum(row)**2 for row in samples)


if __name__ == "__main__":
    check_windows()
    for degree in (2, 6):
        for order in (2, 4, 6):
            check_divisors(degree, order)
    check_packets()
    print("Split-product derivatives, triple cancellation and pair diagonals verified.")
