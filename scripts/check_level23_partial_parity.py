"""Verify the local parity changes and the extremal sums for all masks through 31."""

from array import array

from check_level23_primitive_parity import (
    eta_coefficients,
    lattice_coefficients,
    parity_sieves,
)


LIMIT = 100_000
# The prime 2 is in every mask and acts on the second congruence stratum.
ODD_PRIMES = (3, 5, 7, 11, 13, 17, 19, 23, 29, 31)


def walsh_transform(values):
    """Evaluate all sign choices on the squarefree exponent-parity vectors."""
    output = list(values)
    half = 1
    while half < len(output):
        for offset in range(0, len(output), 2 * half):
            for j in range(offset, offset + half):
                left, right = output[j], output[j + half]
                output[j], output[j + half] = left + right, left - right
        half *= 2
    return output


def local_ratio(prime):
    """Return coefficients of (1-a z+e z²)/(1+a z+e z²) through p^k<=LIMIT."""
    if prime == 23:
        trace, determinant = 1, 0
    else:
        trace = sum((t**3 - t - 1) % prime == 0 for t in range(prime)) - 1
        determinant = 1 if pow(prime, 11, 23) == 1 else -1
    ratio = [1, -2 * trace]
    power = prime**2
    while power <= LIMIT:
        k = len(ratio)
        numerator = determinant if k == 2 else 0
        ratio.append(numerator - trace * ratio[-1] - determinant * ratio[-2])
        assert abs(ratio[-1]) <= 4 * k
        power *= prime
    return trace, ratio


def main():
    ones = array("b", [1]) * (LIMIT + 1)
    _, mu = parity_sieves(LIMIT)
    base = eta_coefficients(LIMIT, ones, mu)
    direct = lattice_coefficients(LIMIT, ones)
    assert all(twice == 2 * a for twice, a in zip(direct, base))

    signatures = array("H", [0]) * (LIMIT + 1)
    cycles = 0
    for j, prime in enumerate(ODD_PRIMES):
        bit = 1 << j
        trace, ratio = local_ratio(prime)
        if trace == -1:
            cycles |= bit
        # Multiplication of the base Dirichlet series by one local ratio.
        toggled = list(base)
        power = 1
        for factor in ratio[1:]:
            power *= prime
            for n in range(1, LIMIT // power + 1):
                toggled[power * n] += factor * base[n]
                signatures[power * n] ^= bit
        assert all(toggled[n] == (-a if signatures[n] & bit else a)
                   for n, a in enumerate(base))

    buckets = [0] * (1 << len(ODD_PRIMES))
    for signature, a in zip(signatures, base):
        buckets[signature] += a
    totals = walsh_transform(buckets)
    least = totals.index(min(totals))
    greatest = totals.index(max(totals))
    assert (totals[0], totals[-1], totals[cycles], totals[least], totals[greatest]) == (-10, -152, -202, -202, -8)
    for label, mask in (("base", 0), ("all", len(totals) - 1),
                        ("three-cycles", cycles), ("minimum", least),
                        ("maximum", greatest)):
        weight = array("b", [(-1) ** ((bits & mask).bit_count()) for bits in signatures])
        checked = lattice_coefficients(LIMIT, weight)
        assert sum(checked) == 2 * totals[mask]
        primes = [2] + [p for j, p in enumerate(ODD_PRIMES) if (mask >> j) & 1]
        print(f"{label:12s} {totals[mask]:6d}  {primes}")
    print(f"Checked all {len(totals)} masks at x={LIMIT}.")


if __name__ == "__main__":
    main()
