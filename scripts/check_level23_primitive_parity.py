"""Check the signed primitive norm-form sum against the level-23 eta product."""

import argparse
from array import array
from math import gcd, isqrt, sqrt


def parity_sieves(limit):
    """Compute Liouville up to limit and Möbius up to its square root."""
    mu_limit = isqrt(limit)
    liouville = array("b", [1]) * (limit + 1)
    moebius = array("b", [1]) * (mu_limit + 1)
    composite = bytearray(limit + 1)
    for prime in range(2, limit + 1):
        if composite[prime]:
            continue
        if prime * prime <= limit:
            composite[prime * prime :: prime] = b"\x01" * (
                (limit - prime * prime) // prime + 1
            )
        power = prime
        while power <= limit:
            for multiple in range(power, limit + 1, power):
                liouville[multiple] *= -1
            power *= prime
        for multiple in range(prime, mu_limit + 1, prime):
            moebius[multiple] *= -1
        for multiple in range(prime * prime, mu_limit + 1, prime * prime):
            moebius[multiple] = 0
    return liouville, moebius


def lattice_coefficients(limit, liouville):
    """Return 2 times the signed coefficient for each shell indexed by n."""
    twice = array("i", [0]) * (limit + 1)
    # Representatives modulo the units ±1 have v>0 or (u,v)=(1,0).
    twice[1] = 2
    for v in range(1, isqrt(8 * limit // 23) + 1):
        # 4Q(u,v)=(2u+v)^2+23v^2, with Q up to 2*limit.
        span = isqrt(8 * limit - 23 * v * v)
        for u in range(-((span + v) // 2), (span - v) // 2 + 1):
            if gcd(u, v) != 1:
                continue
            norm = u * u + u * v + 6 * v * v
            if norm % 2 and norm <= limit:
                twice[norm] += 2 * liouville[norm]
            elif norm % 4 == 2:
                twice[norm // 2] -= liouville[norm // 2]  # λ(2n)=-λ(n)
    return twice


def pentagonal_terms(limit, scale):
    """Nonzero monomials in the pentagonal expansion of ∏(1−q^(scale*j))."""
    terms = [(0, 1)]
    k = 1
    while scale * k * (3 * k - 1) // 2 <= limit:
        sign = (-1) ** k
        for offset in (-1, 1):
            degree = scale * k * (3 * k + offset) // 2
            if degree <= limit:
                terms.append((degree, sign))
        k += 1
    return terms


def eta_coefficients(limit, liouville, moebius):
    """Return the odd λ(n)a_n coefficients after removal of square divisors."""
    eta = array("i", [0]) * (limit + 1)
    ordinary = pentagonal_terms(limit - 1, 1)
    for shift, sign in pentagonal_terms(limit - 1, 23):
        for degree, other_sign in ordinary:
            n = 1 + shift + degree
            if n > limit:
                break
            if n % 2:
                eta[n] += sign * other_sign
    primitive = array("i", [0]) * (limit + 1)
    for d in range(1, isqrt(limit) + 1, 2):
        if moebius[d]:
            square = d * d
            for n in range(1, limit // square + 1, 2):
                primitive[square * n] += moebius[d] * liouville[n] * eta[n]
    return primitive


def compare_ratios(left, right):
    """Compare S(m)/√m and S(n)/√n without a floating-point decision."""
    a, m = left
    b, n = right
    if (a < 0) != (b < 0):
        return -1 if a < 0 else 1
    delta = a * a * n - b * b * m
    return -delta if a < 0 else delta


def verify(limit, lower):
    liouville, moebius = parity_sieves(limit)
    lattice = lattice_coefficients(limit, liouville)
    primitive = eta_coefficients(limit, liouville, moebius)
    running = 0
    positive_count = negative_count = 0
    positive_mass = negative_mass = 0
    minimum = maximum = None
    for n in range(1, limit + 1):
        coefficient = primitive[n]
        if lattice[n] != 2 * coefficient:
            raise ValueError(
                f"Coefficient mismatch at n={n}: {lattice[n]} != 2*{coefficient}"
            )
        running += coefficient
        if coefficient > 0:
            positive_count += 1
            positive_mass += coefficient
        elif coefficient < 0:
            negative_count += 1
            negative_mass -= coefficient
        if n < lower:
            continue
        point = (running, n)
        if minimum is None or compare_ratios(point, minimum) < 0:
            minimum = point
        if maximum is None or compare_ratios(point, maximum) > 0:
            maximum = point
    print(
        f"Coefficient checks passed for every n from 1 to {limit:,}. S({limit}) = {running}."
    )
    print(
        f"Positive coefficients: count {positive_count:,}, magnitude {positive_mass:,}"
    )
    print(
        f"Negative coefficients: count {negative_count:,}, magnitude {negative_mass:,}"
    )
    for name, (value, n) in [("min", minimum), ("max", maximum)]:
        print(
            f"{name} on [{lower}, {limit}]: S({n})/√{n} = {value}/√{n} = {value / sqrt(n):.9f}"
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--limit", type=int, default=1_000_000)
    parser.add_argument(
        "--lower", type=int, default=1, help="lower endpoint for integer extrema"
    )
    args = parser.parse_args()
    if not 1 <= args.lower <= args.limit:
        parser.error("require 1 <= lower <= limit")
    verify(args.limit, args.lower)


if __name__ == "__main__":
    main()
