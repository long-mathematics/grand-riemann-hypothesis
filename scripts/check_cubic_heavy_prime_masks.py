"""Check the valuation mask by two exact calculations on a divisor-closed domain."""
from fractions import Fraction
from itertools import combinations
from math import comb, isqrt, lcm, prod


def factor(n):
    result = {}
    d = 2
    while d*d <= n:
        while n % d == 0:
            result[d] = result.get(d, 0)+1
            n //= d
        d += 1
    if n > 1:
        result[n] = 1
    return result


def divisors(factors):
    result = [1]
    for p, e in factors.items():
        result = [d*p**j for d in result for j in range(e+1)]
    return result


def trace(conductor, p):
    return sum(((x**3-x-1 if conductor == 23 else x**3-2) % p == 0)
               for x in range(p))-1


def multiply(a, b):
    return [sum(a[j]*b[k-j] for j in range(k+1)) for k in range(len(a))]


def admissible_sets(primes, traces, cap):
    # alpha=1/2. Rational enclosures certify all square-root comparisons.
    scale = 10**12
    bounds = {}
    for p in primes:
        if traces[p] == 0:
            bounds[p] = (Fraction(1, p), Fraction(1, p))
        else:
            lo = Fraction(isqrt(scale**2//p), scale)
            bounds[p] = (lo, lo+Fraction(1, scale))
    result = []
    for size in range(len(primes)+1):
        for group in combinations(primes, size):
            lo, hi = (sum(bounds[p][j] for p in group) for j in (0, 1))
            if hi <= cap:
                result.append((frozenset(group), (-1)**size))
            else:
                assert lo > cap, (group, lo, cap, hi)
    return result


def verify(conductor, delete_transpositions):
    degree, cutoff, valuation = 4, 19, 2
    q, r, negative, positive, cap = ((2, 3, 13, 59, Fraction(9, 10)) if conductor == 23
                                    else (7, 13, 19, 31, Fraction(1, 2)))
    # Use complete divisors of larger target products as well as all small n.
    examples = [(q*r)**2*p for p in (negative, positive)]
    domain = set(range(1, 513))
    for n in examples+[(5*q*r)**2*positive]:
        domain.update(divisors(factor(n)))
    factors = {n: factor(n) for n in domain}
    divs = {n: divisors(group) for n, group in factors.items()}
    all_primes = sorted({p for group in factors.values() for p in group})
    traces = {p: trace(conductor, p) for p in all_primes if conductor % p}
    assert [traces[p] for p in (q, r, negative, positive)] == [-1, -1, -1, 2]
    retained = {p for p in traces if traces[p] or not delete_transpositions}
    sets = admissible_sets([p for p in all_primes if p <= cutoff and p in retained], traces, cap)

    ordinary, projected = {}, {}
    local_checks = 0
    for p in all_primes:
        maximum = max(group.get(p, 0) for group in factors.values())
        inverse = [1]+[0]*maximum
        if p in retained:
            inverse[1] = -traces[p]
            if maximum >= 2:
                inverse[2] = -1 if traces[p] == 0 else 1
        base = [1]
        for j in range(1, maximum+1):
            base.append(-sum(inverse[k]*base[j-k] for k in range(1, j+1)))
        power = inverse_power = [1]+[0]*maximum
        for i in range(1, degree+1):
            power, inverse_power = multiply(power, base), multiply(inverse_power, inverse)
            tail = [a if j >= valuation else 0 for j, a in enumerate(power)]
            ratio = multiply(inverse_power, tail)
            reconstructed = multiply(power, ratio)
            assert reconstructed == tail
            local_checks += len(tail)
            ordinary[i, p], projected[i, p] = power, reconstructed

    # First calculation: Dirichlet convolution powers of D-1, then a direct mask.
    hecke = {n: prod(ordinary[1, p][e] for p, e in group.items())
             for n, group in factors.items()}
    scale = lcm(*range(1, degree+1))
    power, polynomial = {1: 1}, dict.fromkeys(domain, 0)
    for j in range(1, degree+1):
        power = {n: sum(hecke[d]*power.get(n//d, 0) for d in divs[n] if d > 1)
                 for n in domain}
        for n in domain:
            polynomial[n] += (-1)**(j-1)*(scale//j)*power[n]

    # Second calculation: expand P_M(z) in ordinary powers of z and for
    # each admissible S insert the independently calculated local ratios.
    weights = [sum((-1)**(j-1+j-i)*comb(j, i)*(scale//j)
                   for j in range(max(1, i), degree+1)) for i in range(degree+1)]
    result = {}
    for n, group in factors.items():
        heavy = {p for p, e in group.items() if p in retained and p <= cutoff and e >= valuation}
        mask = sum(sign for subset, sign in sets if subset <= heavy)
        by_local_factors = weights[0] if n == 1 else 0
        for subset, sign in sets:
            if not subset <= group.keys():
                continue  # a missing prime has exponent zero and its ratio has constant term zero
            for i in range(1, degree+1):
                coeff = prod((projected if p in subset else ordinary)[i, p][e]
                             for p, e in group.items())
                by_local_factors += sign*weights[i]*coeff
        assert by_local_factors == mask*polynomial[n], n
        result[n] = Fraction(by_local_factors, scale), mask
    assert [result[n] for n in examples] == [(-6, -1), (12, -1)]
    return len(domain), len(sets), local_checks, [(n, result[n][0]) for n in examples]


if __name__ == "__main__":
    for conductor in (23, 108):
        for deleted in (False, True):
            indices, sets, local_checks, examples = verify(conductor, deleted)
            print(f"conductor {conductor}, delete transpositions {deleted}: "
                  f"{indices} coefficient checks, {sets} admissible subsets, "
                  f"{local_checks} local coefficient checks, "
                  f"surviving opposite signs {[(n, int(v)) for n, v in examples]}")
