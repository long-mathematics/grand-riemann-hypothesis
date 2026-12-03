"""Check Pell ranks, cubic splitting, and a divisor of the level-23 common denominator."""

from collections import Counter
from math import isqrt, prod

from check_level23_cubic_twist import root_count
from check_level23_marked_transfer import prime_sieve


def prime_factors(value, small_primes):
    factors = []
    for p in small_primes:
        if p * p > value:
            break
        if value % p == 0:
            power = 0
            while value % p == 0:
                value //= p
                power += 1
            factors.append((p, power))
    if value > 1:
        factors.append((value, 1))
    return factors


def pell_power(exponent, p):
    """Compute E^exponent modulo (p,E^2-25E+1) as a coefficient pair."""
    base = (0, 1)
    result = (1, 0)

    def multiply(a, b):
        x, y = a
        v, w = b
        return ((x * v - y * w) % p, (x * w + y * v + 25 * y * w) % p)

    while exponent:
        if exponent % 2:
            result = multiply(result, base)
        base = multiply(base, base)
        exponent //= 2
    return result


def pell_rank(p, group_order, factors):
    rank = group_order
    for q, _ in factors:
        while rank % q == 0 and pell_power(rank // q, p) == (1, 0):
            rank //= q
    assert pell_power(rank, p) == (1, 0)
    return rank


def cubic_root_count(p):
    """Classify Frobenius by its first and second powers on X modulo X^3-X-1."""
    def multiply(left, right):
        a, b, c = left
        d, e, f = right
        third = b * f + c * e
        fourth = c * f
        return (
            (a * d + third) % p,
            (a * e + b * d + third + fourth) % p,
            (a * f + b * e + c * d + fourth) % p,
        )

    x = (0, 1, 0)
    y = x
    for bit in bin(p)[3:]:
        y = multiply(y, y)
        if bit == "1":
            y = multiply(y, x)
    if y == x:
        return 3
    # In characteristic p, (a+bX+cX²)^p = a+b X^p+c (X^p)^2.
    a, b, c = y
    y_squared = multiply(y, y)
    second = tuple(
        ((a if j == 0 else 0) + b * y[j] + c * y_squared[j]) % p
        for j in range(3)
    )
    return 1 if second == x else 0


def pell_cyclotomic(m, small_primes):
    """Return E^(-phi(m)/2) Phi_m(E), by computing its square exactly."""
    assert m >= 3
    trace = [2, 25]
    while len(trace) <= m:
        trace.append(25 * trace[-1] - trace[-2])
    signed_divisors = [(1, 1)]
    for p, _ in prime_factors(m, small_primes):
        signed_divisors += [(d * p, -sign) for d, sign in signed_divisors]
    numerator = prod(trace[m // d] - 2 for d, sign in signed_divisors if sign == 1)
    denominator = prod(trace[m // d] - 2 for d, sign in signed_divisors if sign == -1)
    square, remainder = divmod(numerator, denominator)
    root = isqrt(square)
    assert remainder == 0 and root * root == square
    return root


def main():
    n = 1_002_000
    limit = 2 * n
    threshold = isqrt(isqrt(n))
    assert threshold**4 <= n < (threshold + 1)**4
    sieve = prime_sieve(limit)
    small_primes = [p for p in range(2, isqrt(limit) + 1) if sieve[p]]
    # floor(log n) = 13 for this exact experiment.
    smoothness = 13
    cyclotomic = {m: pell_cyclotomic(m, small_primes) for m in range(3, threshold + 1, 3)}
    multiple = prod(cyclotomic.values())
    tested = carried = smooth_count = survivors = 0
    low_order = []
    primitive_survivor = None
    top_interval_primitive = None
    splitting = Counter()
    dyadic = Counter()
    dyadic_low_orders = []
    for p in range(5, limit + 1, 2):
        if not sieve[p] or p == 23:
            continue
        delta = 1 if p % 3 == 1 else -1
        eta = 1 if pow(69, (p - 1) // 2, p) == 1 else -1
        group_order = p - eta
        factors = prime_factors(group_order, small_primes)
        rank = pell_rank(p, group_order, factors)
        cofactor = group_order // rank
        assert (cofactor % 2 == 0) == (p % 12 in (1, 11))
        roots = cubic_root_count(p)
        if p <= 2000:
            assert roots == root_count(p)
        if delta == eta:
            assert group_order % 3 == 0
            assert roots == (3 if cofactor % 3 == 0 else 0)
            if n < p <= limit:
                dyadic[eta, "any"] += 1
                if rank <= threshold:
                    dyadic[eta, "low"] += 1
                    dyadic_low_orders.append((p, rank, roots))
                if all(q <= smoothness or rank % q for q, _ in factors):
                    dyadic[eta, "smooth"] += 1
        else:
            assert group_order % 3 and roots == 1
        splitting[delta, eta, roots] += 1
        if delta != 1 or eta != 1:
            continue
        tested += 1
        if p * p <= limit or cofactor % 3 == 0 or limit // p == 2 * (n // p):
            continue
        carried += 1
        if rank <= threshold:
            assert cyclotomic[rank] % p == 0
            low_order.append((p, rank))
        large_rank_factors = [q for q, _ in factors if rank % q == 0 and q > smoothness]
        if not large_rank_factors:
            smooth_count += 1
        smooth_part = prod(q**e for q, e in factors if q <= smoothness)
        if rank > threshold and large_rank_factors and smooth_part**2 < n:
            survivors += 1
            if cofactor == 1 and primitive_survivor is None:
                primitive_survivor = (p, rank, cofactor)
            if cofactor == 1 and p > n and top_interval_primitive is None:
                top_interval_primitive = (p, rank, cofactor)
    extracted = prod(p for p, _ in low_order)
    assert multiple % extracted == 0
    assert (tested, carried, smooth_count, survivors) == (37283, 16925, 175, 14710)
    assert low_order == [(4129, 24)]
    assert primitive_survivor == (2203, 2202, 1)
    assert multiple == 4781681206522889002915442783143769984996925305988672
    assert top_interval_primitive == (1002091, 1002090, 1)
    assert splitting == {
        (1, 1, 0): 24897, (1, 1, 3): 12386, (-1, -1, 0): 24833,
        (-1, -1, 3): 12472, (1, -1, 1): 37258, (-1, 1, 1): 37357,
    }
    assert dyadic == {
        (1, "any"): 17686, (1, "smooth"): 99,
        (-1, "any"): 17638, (-1, "smooth"): 98,
    }
    assert not dyadic_low_orders
    print("All retained primes grouped by (delta, eta, cubic root count):", sorted(splitting.items()))
    print("Dyadic split-K counts (eta, restriction):", sorted(dyadic.items()))
    print("All dyadic split-K primes with low order:", dyadic_low_orders)
    print("Split ordinary primes tested through 2n:", tested)
    print("Large primes in the undecided part of the denominator:", carried)
    print("Carried primes with rank at most 31, as (p, rank):", low_order)
    print("Their product:", extracted)
    print("Cyclotomic integer multiple:", multiple)
    print("Carried primes with 13-smooth rank:", smooth_count)
    print("Survivors after the low-rank and smoothness removals:", survivors)
    print("First survivor of cofactor one:", primitive_survivor)
    print("First such survivor above n:", top_interval_primitive)


if __name__ == "__main__":
    main()
