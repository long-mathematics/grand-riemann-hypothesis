# /// script
# requires-python = ">=3.10"
# dependencies = ["python-flint==0.9.0"]
# ///
"""Certify ten alternating signs of the second level-23 eta convolution."""

from flint import arb, ctx

from check_level23_marked_transfer import prime_sieve, verified_principal_primes


def sample_scale(k):
    """Scale at which the two dominant dual terms have sign (-1)^k."""
    c = arb(23).sqrt() / (2 * arb.pi())
    return c**(-4) * (3 * arb(3).sqrt() / (2 * arb.pi() * (k + arb(1)/6)))**3


def convolution_coefficients(limit):
    """Return the exact coefficients of A(s)^2 by local Euler factor multiplication."""
    primes = prime_sieve(limit)
    split = verified_principal_primes(limit, primes)
    residues = {j*j % 23 for j in range(1, 23)}
    coefficients = [1] * (limit + 1)
    for p in range(2, limit + 1):
        if not primes[p]:
            continue
        if p == 23:
            trace, determinant = 1, 0
        else:
            determinant = 1 if p % 23 in residues else -1
            trace = 2 if split[p] else (-1 if determinant == 1 else 0)
        local = [1, trace]
        power = p
        exponent = 1
        while power <= limit:
            factor = sum(local[i] * local[exponent-i] for i in range(exponent + 1))
            # Each n receives this factor only for the exact power of p dividing n.
            for n in range(power, limit + 1, power):
                if (n//power) % p:
                    coefficients[n] *= factor
            local.append(trace * local[-1] - determinant * local[-2])
            power *= p
            exponent += 1
    return coefficients


def evaluate(coefficients, scale):
    limit = len(coefficients) - 1
    ratio = (-scale).exp()
    total = arb(0)
    for n in range(limit, 0, -1):
        total = (total + coefficients[n]) * ratio
    # |c_2(n)| <= d_4(n) <= n^3. Split e^(-nt) into two equal factors
    # and sum n^3*u^n for all n >= 1, with u=e^(-t/2).
    u = (-scale/2).exp()
    tail = (-scale*limit/2).exp() * u*(1 + 4*u + u*u) / (1-u)**4
    return total + arb(0, tail.upper())


def main():
    ctx.prec = 128
    indices = range(3, 13)
    limit = int((180/sample_scale(indices[-1])).ceil().unique_fmpz())
    assert limit == 194544
    coefficients = convolution_coefficients(limit)
    print(f"Exact coefficients through {limit}; interval precision {ctx.prec} bits.")
    results = {}
    for k in indices:
        results[k] = evaluate(coefficients, sample_scale(k))
        value = results[k]
        assert (-1)**k * value > 0 and value.rad() < abs(value) * arb("1e-15")
        print(f"k={k}: {value}")
    assert arb("-.041897") < results[3] < arb("-.041896")
    assert arb(".0005047") < results[6] < arb(".0005048")
    assert arb("-4.904") < 10**6 * results[9] < arb("-4.903")
    assert arb("3.7975") < 10**8 * results[12] < arb("3.7976")


if __name__ == "__main__":
    main()
