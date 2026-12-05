"""Check exact bounded-cost inversion and density cancellation at two cutoffs."""
from collections import Counter
from fractions import Fraction
from math import isqrt, prod

from check_level23_marked_transfer import prime_sieve, verified_principal_primes


def density(primes):
    return prod((Fraction(p, p+6) for p in primes), start=Fraction(1))


def cost_upper(primes):
    return sum((Fraction(1, isqrt(p)) for p in primes), start=Fraction(0))


def preliminary_coefficients(blocks, k_limit):
    """The dictionary keys are union masks, represented by their block bits."""
    total = Counter()

    def visit(start, degree, hits):
        # (-1)^|T| times the product (1-m_b) for the selected blocks.
        for union, coefficient in hits.items():
            total[union] += coefficient
        for i in range(start, len(blocks)):
            level, _ = blocks[i]
            if degree + level > k_limit:
                break
            bit = 1 << (i+1)
            next_hits = {mask: -value for mask, value in hits.items()}
            next_hits.update({mask | bit: value for mask, value in hits.items()})
            visit(i+1, degree+level, next_hits)

    visit(0, 0, {1: 1})  # the first bit is the common set of small primes
    return {mask: v for mask, v in total.items() if v}


def check(limit, split, budget_ratio):
    k_limit = limit.bit_length()-1
    budget = k_limit*budget_ratio
    small = []
    blocks = []
    for level in range(1, k_limit+1):
        primes = [p for p in range(2**level, 2**(level+1)) if split[p]]
        if not blocks and cost_upper(small+primes) <= budget/4:
            small.extend(primes)
            continue
        size = max(1, budget*level*isqrt(2**level)//(4*k_limit))
        for i in range(0, len(primes), size):
            blocks.append((level, primes[i:i+size]))
    groups = [small] + [primes for _, primes in blocks]
    costs = [cost_upper(group) for group in groups]
    densities = [density(group) for group in groups]
    lambdas = preliminary_coefficients(blocks, k_limit)
    assert sum(lambdas.values()) == 1
    s = Fraction(0)
    for union, coefficient in lambdas.items():
        selected = [i for i in range(len(groups)) if union & (1 << i)]
        assert sum(costs[i] for i in selected) <= budget
        s += coefficient*prod(densities[i] for i in selected)

    # Recompute its density via the truncated product of block probabilities.
    poly = [Fraction(1)] + [Fraction(0)]*k_limit
    for i, (level, _) in enumerate(blocks, 1):
        for j in range(k_limit, level-1, -1):
            poly[j] -= (1-densities[i])*poly[j-level]
    assert s == densities[0]*sum(poly)

    large_count = min(budget*isqrt(limit), Fraction(limit, k_limit))//4
    large = [p for p in range(2*limit, 4*limit+1) if split[p]][:large_count]
    assert len(large) == large_count and cost_upper(large) <= budget
    large_bit = 1 << len(groups)
    large_density = density(large)
    adjustment = s/(1-large_density)
    combined = Counter(lambdas)
    combined[0] -= adjustment
    combined[large_bit] += adjustment
    assert sum(combined.values()) == 1
    assert s + adjustment*large_density - adjustment == 0

    hits = [0]*(limit+1)
    for i, group in enumerate(groups):
        for p in group:
            for n in range(p, limit+1, p):
                hits[n] |= 1 << i
    # Cover every hit profile attained by an integer up to the cutoff.
    # The large correcting set has no prime divisor in that range.
    for hit in set(hits[1:]):
        assert sum(value for mask, value in combined.items() if not mask & hit) == (hit == 0)
    tv = sum(abs(value) for value in combined.values())
    lower_mass = sum(Fraction(1, isqrt(p)+1) for p in range(2, limit+1) if split[p])
    assert tv >= 2*lower_mass/budget-1
    bound = -(-tv.numerator//tv.denominator)
    print(f"Y={limit}, B={budget}, checked {limit} integers using {len(set(hits[1:]))} hit profiles, "
          f"{len(combined)} masks, total variation <= {bound}, exact density zero")


if __name__ == "__main__":
    limits = (16384, 30000)
    end = 4*max(limits)
    split = verified_principal_primes(end, prime_sieve(end))
    for limit in limits:
        for ratio in (Fraction(1, 12), Fraction(1)):
            check(limit, split, ratio)
