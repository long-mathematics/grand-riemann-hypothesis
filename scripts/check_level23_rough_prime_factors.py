"""Exact local products, singleton marks, and differences for the short-cofactor sum."""

from collections import Counter
from functools import cache
from itertools import combinations
from math import comb, factorial, isqrt, prod

from check_level23_marked_transfer import prime_sieve
from check_level23_pell_ranks import cubic_root_count, pell_power
from check_level23_primitive_parity import pentagonal_terms


# A tuple (a,b) represents 1+a*z+b*z^2 modulo z^3. Integer powers allow
# formal inverses without numerical evaluation of an Euler or L-function.
def power(pair, exponent):
    a, b = pair
    return exponent * a, exponent * b + exponent * (exponent - 1) // 2 * a * a


def multiply(*pairs):
    a = b = 0
    for u, v in pairs:
        a, b = a + u, b + v + a * u
    return a, b


def at_twice_s(pair):
    return 0, pair[0]


@cache
def local_data(p):
    if p == 23:
        return 1, 0
    a = cubic_root_count(p) - 1
    epsilon = 1 if pow(p, 11, 23) == 1 else -1
    assert a * a == 1 + epsilon + a
    if p < 200:
        assert a == sum((x**3 - x - 1) % p == 0 for x in range(p)) - 1
    return a, epsilon


def verify_local_products():
    # Representatives of every good type and the ramified factor.
    for p in (2, 3, 5, 13, 23, 59):
        a, e = local_data(p)
        inverse = -a, e
        zeta_inv, quad_inv = (-1, 0), (-e, 0)
        for j in range(10):
            # Small/omitted prime: A^j times F^(j+1) remains F, incl. at 23.
            assert multiply(power(inverse, -j), power(inverse, j + 1)) == inverse
            if p != 23:
                t = j * (j + 1) // 2
                second = multiply(power(zeta_inv, t), power(quad_inv, t - j - 1),
                                  power(inverse, t))
                assert multiply(power(inverse, -j), at_twice_s(second)) == (j * a, e)

            # 3-cycle-only mark, applied at every such prime in this test.
            mark = 1 - 3 * j if a == -1 else 1
            first = multiply(power(inverse, 1 - j), power(zeta_inv, j), power(quad_inv, j))
            t = 3 * j * (j - 1) // 2
            second = multiply(power(inverse, -t), power(zeta_inv, t), power(quad_inv, t))
            assert multiply(first, at_twice_s(second)) == (-a * mark, e)
            if j == 1:
                # Both sides here are actual polynomials of degree at most 2.
                assert (-a * mark, e) == multiply(zeta_inv, quad_inv)
            for i in range(7):
                # Independent multipliers 1-3i, 1-3j on identity, 3-cycles.
                alpha, beta = 2 * i + j - 1, i - j
                if p != 23:
                    actual = -a * (1 - 3 * (i if a == 2 else j))
                    assert actual == alpha * a + beta * (1 + e)


@cache
def weight(step, order, count):
    return sum((-1)**i * comb(order, i) * (1 - step * i)**count
               for i in range(order + 1))


def verify_differences():
    for step in (1, 3):
        for order in range(1, 14):
            for count in range(26):
                # Independent K-fold differencing, preserving the 0^0=1 convention.
                row = [(1 - step * i)**count for i in range(order + 1)]
                for _ in range(order):
                    row = [a - b for a, b in zip(row, row[1:])]
                assert row[0] == weight(step, order, count)
                if count < order:
                    assert row[0] == 0
                if step == 3 and count >= order:
                    assert row[0] * (-1)**(count - order) > 0
                if count == order:
                    assert row[0] == step**order * factorial(order)
                if count == order + 1:
                    assert 2 * row[0] == step**order * factorial(order + 1) * (2 - step * order)
                if step == 1 and order == 2:
                    assert row[0] == 2 * int(count > 0 and count % 2 == 0)


def inverse_eta(limit):
    """Invert the full eta coefficient series by Dirichlet convolution."""
    a = [0] * (limit + 1)
    terms = pentagonal_terms(limit - 1, 1)
    for d, sign in pentagonal_terms(limit - 1, 23):
        for k, other in terms:
            n = 1 + d + k
            if n > limit:
                break
            a[n] += sign * other
    assert a[1] == 1
    c = [0] * (limit + 1)
    c[1] = 1
    for m in range(1, limit + 1):
        if c[m]:
            for q in range(2, limit // m + 1):
                c[m * q] -= c[m] * a[q]
    return c


@cache
def selected(p, low):
    if p <= low or 138 % p == 0 or local_data(p)[0] == 0:
        return False
    # Direct scan is enough: a high prime is an exception iff some m^5<=p
    # has E^m=1. No torus order factorization or floating-point threshold.
    m = 1
    while m**5 <= p:
        if pell_power(m, p) == (1, 0):
            return False
        m += 1
    return True


def marked_coefficient(factors, low, identity, cycles):
    """Evaluate actual local factors. Marks affect only exponent one."""
    value = 1
    for p, exponent in factors:
        a, e = local_data(p)
        if exponent == 1:
            multiplier = (identity if a == 2 else cycles) if selected(p, low) else 1
            value *= -a * multiplier
        elif exponent == 2:
            value *= e
        else:
            return 0
    return value


def verify_sectors():
    limit, low = 50_000, 7
    c = inverse_eta(limit)
    sieve = prime_sieve(limit)
    primes = [p for p in range(2, limit + 1) if sieve[p]]
    assert {local_data(p) for p in primes[:30]} == {(2, 1), (-1, 1), (0, -1), (1, 0)}
    # Mark a concrete higher-order exception of each active class.
    exceptions = ((251_894_449, 13, 2), (958_052_701, 45, -1))
    for p, order_multiple, trace in exceptions:
        assert all(p % q for q in primes if q <= isqrt(p))
        assert local_data(p)[0] == trace and order_multiple**5 <= p
        assert pell_power(order_multiple, p) == (1, 0) and not selected(p, low)

    least = list(range(limit + 1))
    for p in primes:
        if p * p > limit:
            break
        for n in range(p * p, limit + 1, p):
            if least[n] == n:
                least[n] = p

    def factor(n):
        answer = []
        while n > 1:
            p, exponent = least[n], 0
            while n % p == 0:
                n //= p
                exponent += 1
            answer.append((p, exponent))
        return answer

    sectors = Counter()
    # Independent exact total for each selected pair of marks, with a bounded
    # nonconstant test weight. No numerical statement about the Gevrey sum.
    marks = ((0, 0), (-1, -1), (-2, -2), (1, -2), (1, -5), (-2, -5), (-5, -2))
    totals = Counter()
    large_cases = both_classes = squared = 0

    def check(factors, coeff):
        nonlocal large_cases, both_classes, squared
        n = prod(p**k for p, k in factors)
        assert marked_coefficient(factors, low, 1, 1) == coeff
        identity = sum(k == 1 and selected(p, low) and local_data(p)[0] == 2
                       for p, k in factors)
        cycles = sum(k == 1 and selected(p, low) and local_data(p)[0] == -1
                     for p, k in factors)
        test = n % 97 - 48
        sectors[identity, cycles] += test * coeff
        if coeff and identity + cycles >= 4:
            large_cases += 1
            both_classes += int(min(identity, cycles) >= 2)
            squared += int(any(k == 2 for _, k in factors))
        for u, v in marks:
            value = marked_coefficient(factors, low, u, v)
            assert value == coeff * u**identity * v**cycles
            totals[u, v] += test * value

    for n in range(1, limit + 1):
        check(factor(n), c[n])

    identities = [p for p in primes[:250] if selected(p, low) and local_data(p)[0] == 2][:6]
    cycles = [p for p in primes[:250] if selected(p, low) and local_data(p)[0] == -1][:6]
    # Every mixture of 4--8 distinct rough singletons from this pool, with
    # additional prime squares in all three good classes and both Pell exceptions.
    extras = [(q, 2) for q in (3, 5, 59, exceptions[0][0], exceptions[1][0])]
    extras += [(exceptions[0][0], 1), (exceptions[1][0], 1), (23, 1), (23, 2), (13, 3)]
    for r in range(4, 9):
        for subset in combinations(identities + cycles, r):
            base = [(q, 1) for q in subset]
            base_coeff = prod(-local_data(q)[0] for q in subset)
            for q, k in extras:
                if q not in subset:
                    a, e = local_data(q)
                    check(base + [(q, k)], base_coeff * (-a if k == 1 else e if k == 2 else 0))

    for u, v in marks:
        assert totals[u, v] == sum(value * u**i * v**j for (i, j), value in sectors.items())
    for step, class_only in ((1, False), (3, True)):
        for k in range(1, 8):
            tail = sum(value * weight(step, k, j if class_only else i + j)
                       for (i, j), value in sectors.items() if (j if class_only else i + j) >= k)
            moments = 0
            for h in range(k + 1):
                u, v = (1 if class_only else 1 - h), 1 - step * h
                moments += (-1)**h * comb(k, h) * sum(value * u**i * v**j
                                                      for (i, j), value in sectors.items())
            assert tail == moments
    # Rectangular differences for the joint identity / three-cycle criterion.
    # Test both prescribed degrees and unequal degrees without dropping any
    # sector during evaluation of the original moments.
    for ki, kc in ((1, 1), (2, 3), (3, 2), (4, 4)):
        tail = sum(value * weight(3, ki, i) * weight(3, kc, j)
                   for (i, j), value in sectors.items() if i >= ki and j >= kc)
        joint = 0
        for h in range(ki + 1):
            for l in range(kc + 1):
                moment = sum(value * (1 - 3 * h)**i * (1 - 3 * l)**j
                             for (i, j), value in sectors.items())
                joint += (-1)**(h + l) * comb(ki, h) * comb(kc, l) * moment
        assert joint == tail
    assert min(large_cases, both_classes, squared) > 500
    print(f"Verified inverse eta coefficients for 1 through {limit:,}.")
    print(f"Test cases with at least four counted singleton primes: {large_cases:,}.")
    print(f"Cases with at least two of each class: {both_classes:,}; containing squares: {squared:,}.")


if __name__ == "__main__":
    verify_local_products()
    verify_differences()
    verify_sectors()
