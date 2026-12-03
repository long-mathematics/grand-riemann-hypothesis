"""Check the marked squarefree coefficients for the cubic field of discriminant -23."""

import argparse
from math import isqrt


def prime_sieve(limit):
    prime = bytearray(b"\x01") * (limit + 1)
    prime[0:2] = b"\x00\x00"
    for p in range(2, isqrt(limit) + 1):
        if prime[p]:
            prime[p * p :: p] = bytes((limit - p * p) // p + 1)
    return prime


def principal_primes(limit, prime):
    """Mark primes represented by u²+uv+6v², excluding the ramified prime."""
    represented = bytearray(limit + 1)
    # On the row v=0 only squares occur. Negative v duplicates a positive row.
    for v in range(1, isqrt(4 * limit // 23) + 1):
        span = isqrt(4 * limit - 23 * v**2)
        lo, hi = -((v + span) // 2), (span - v) // 2
        norm = lo**2 + lo * v + 6 * v**2
        difference = 2 * lo + v + 1
        for _ in range(lo, hi + 1):
            if prime[norm] and norm != 23:
                represented[norm] = 1
            norm += difference
            difference += 2
    return represented


def cubic_splits(p):
    """Check X^p=X modulo (p, X³−X−1) by squaring in the cubic algebra."""
    a, b, c = 0, 1, 0
    for bit in bin(p)[3:]:
        twice_bc, c_squared = 2 * b * c, c * c
        a, b, c = (
            (a * a + twice_bc) % p,
            (2 * a * b + twice_bc + c_squared) % p,
            (b * b + 2 * a * c + c_squared) % p,
        )
        if bit == "1":
            a, b, c = c, (a + c) % p, b
    return (a, b, c) == (0, 1, 0)


def verified_principal_primes(limit, prime):
    represented = principal_primes(limit, prime)
    for p in range(2, limit + 1):
        if prime[p] and p != 23 and cubic_splits(p) != bool(represented[p]):
            raise ArithmeticError(f"Frobenius and norm form disagree at {p}")
    if limit >= 59 and represented.index(1) != 59:
        raise ArithmeticError("Unexpected least completely split prime")
    return represented


def product_counts(primes, limit):
    """Count unordered products of distinct primes separately at each length."""
    counts = [0]

    def visit(start, bound, length):
        if length == len(counts):
            counts.append(0)
        counts[length] += 1
        for index in range(start, len(primes)):
            p = primes[index]
            if p > bound:
                break
            visit(index + 1, bound // p, length + 1)

    visit(0, limit, 0)
    return counts


def sieve_counts(primes, limit):
    """Multiply the squarefree Euler factors in descending index order."""
    absent = 255
    omega = bytearray([absent]) * (limit + 1)
    omega[1] = 0
    for p in primes:
        for n in range(limit // p, 0, -1):
            if omega[n] != absent:
                if omega[p * n] != absent:
                    raise ArithmeticError(
                        f"Duplicate product in squarefree sieve: {p * n}"
                    )
                omega[p * n] = omega[n] + 1
    counts = []
    k = 0
    while (count := omega.count(k)) > 0:
        counts.append(count)
        k += 1
    if sum(counts) != len(omega) - omega.count(absent):
        raise ArithmeticError("A product length was skipped")
    return counts


def check_second_derivative():
    """Compare mark minus second log derivative with v²/(1+v)² through v^6."""
    order = 6
    inverse = [(-1) ** k for k in range(order + 1)]
    for k in range(1, order + 1):
        marked = inverse[k - 1]
        log_derivative = k * inverse[k - 1]
        double_inverse = sum(inverse[j] * inverse[k - 2 - j] for j in range(k - 1))
        if marked - log_derivative != double_inverse:
            raise ArithmeticError(f"Local series coefficients disagree at degree {k}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--limit", type=int, default=10_000_000)
    args = parser.parse_args()
    if args.limit < 1:
        parser.error("require a positive integer limit")

    prime = prime_sieve(args.limit)
    represented = verified_principal_primes(args.limit, prime)
    primes = [p for p, represented_here in enumerate(represented) if represented_here]
    counts = product_counts(primes, args.limit)
    if counts != sieve_counts(primes, args.limit):
        raise ArithmeticError(
            "Direct product enumeration disagrees with the Euler sieve"
        )
    check_second_derivative()
    if args.limit >= 59:
        # 13 and 59 have the same residue modulo 23 and split in the quadratic
        # field. The two cubic Frobenius classes are respectively C and I.
        if not (59 % 23 == 13 and pow(13, 11, 23) == 1):
            raise ArithmeticError("Quadratic residue check failed")
        if any((x**3 - x - 1) % 13 == 0 for x in range(13)) or not represented[59]:
            raise ArithmeticError("Cubic splitting comparison failed")

    mass = [count * 6**k for k, count in enumerate(counts)]
    signed = [(-1) ** k * value for k, value in enumerate(mass)]
    print(
        f"All {sum(prime) - (args.limit >= 23):,} good primes through {args.limit:,} agree."
    )
    print("Squarefree product counts by omega, beginning at zero:", counts)
    print("Sum of u:", sum(mass))
    print("Sum of omega*u:", sum(k * value for k, value in enumerate(mass)))
    print("Signed parity sum:", sum(signed))
    print(
        "Signed omega-weighted sum:", sum(k * value for k, value in enumerate(signed))
    )


if __name__ == "__main__":
    main()
