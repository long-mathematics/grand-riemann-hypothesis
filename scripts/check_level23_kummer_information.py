"""Check the Kummer test cells for all good primes through one million."""
from collections import Counter
from math import gcd, isqrt

from check_level23_pell_ranks import cubic_root_count, pell_power, prime_sieve


LIMIT = 1_000_000
AUXILIARIES = (5, 7, 11, 13)


def principal_norms(limit):
    """Represented integers for Q0(u,v)=(u+v/2)^2+23v^2/4."""
    marks = bytearray(limit + 1)
    for v in range(isqrt(4*limit//23) + 1):
        radius = isqrt(4*limit - 23*v*v)
        for w in range(-radius + ((v+radius) % 2), radius + 1, 2):
            marks[(w*w + 23*v*v)//4] = 1
    return marks


def is_power(prime, torus_order, exponent):
    return pell_power(torus_order//gcd(exponent, torus_order), prime) == (1, 0)


def main():
    sieve = prime_sieve(LIMIT)
    principal = principal_norms(LIMIT)
    counts, mixed, examples = Counter(), Counter(), {}
    for prime, flag in enumerate(sieve):
        if not flag or prime in (2, 3, 23):
            continue
        counts['all'] += 1
        artin_trace = cubic_root_count(prime) - 1
        split = pow(prime, 11, 23) == 1
        norm_trace = (2 if principal[prime] else -1) if split else 0
        assert artin_trace == norm_trace
        if not split:
            continue
        counts['split'] += 1
        eta = 1 if prime % 3 == 1 else -1
        torus_order = prime - eta
        is_cube = is_power(prime, torus_order, 3)
        assert is_cube == (artin_trace == 2)
        for degree in (9, 27, 81):
            member = is_power(prime, torus_order, degree)
            if torus_order % degree == 0 and member:
                counts['index', degree] += 1
            if torus_order % 9 == 0 and not member:
                counts['ambiguous', degree, artin_trace] += 1
                examples.setdefault((eta, artin_trace), prime)
            if torus_order % 9:
                assert member == is_cube
        failures = []
        for aux in AUXILIARIES:
            observed = is_power(prime, torus_order, 3*aux)
            missing = is_cube and not observed
            assert observed == (is_cube and is_power(prime, torus_order, aux))
            assert missing == (is_cube and torus_order % aux == 0
                               and pell_power(torus_order//aux, prime) != (1, 0))
            if missing:
                mixed[aux] += 1
                failures.append(aux)
        for length in (2, 3, 4):
            if all(ell in failures for ell in AUXILIARIES[:length]):
                counts['mixed_intersection', length] += 1
        # A literal oracle for all degrees >=9 can use this explicit degree.
        assert gcd(torus_order+1, torus_order) == 1
        assert is_power(prime, torus_order, 3*(torus_order+1)) == is_cube
    assert counts['all'] == 78495
    assert [counts['index', e] for e in (9, 27, 81)] == [1447, 170, 17]
    assert [counts['ambiguous', 9, a] for a in (-1, 2)] == [8748, 2901]
    assert [counts['mixed_intersection', length] for length in (2, 3, 4)] == [371, 33, 2]
    assert counts['split'] == 39185
    assert [mixed[ell] for ell in AUXILIARIES] == [2613, 1851, 1219, 1019]
    assert examples == {(-1, -1): 71, (-1, 2): 449, (1, -1): 73, (1, 2): 271}
    print('Good primes, K-split primes:', counts['all'], counts['split'])
    print('Index divisible by 9, 27, 81:', [counts['index', e] for e in (9, 27, 81)])
    print('Ambiguous ninth-power cell by trace:', [counts['ambiguous', 9, a] for a in (-1, 2)])
    print('Examples by (torus sign, trace):', sorted(examples.items()))
    print('Mixed 3p test false negatives by p:', sorted(mixed.items()))
    print('False negatives for the first 2, 3, 4 tests:',
          [counts['mixed_intersection', j] for j in (2, 3, 4)])


if __name__ == '__main__':
    main()
