"""Check the cubic twist, its carry exponents, and local valuations of exact jets.

Requires Python 3.9+ and PARI/GP. No third-party Python packages are needed.
"""

from math import comb, isqrt
from shutil import which
from subprocess import run


class Residues:
    """F_p[a]/(a^2-27a+27); also works when the quadratic splits."""

    def __init__(self, p):
        self.p = p

    def multiply(self, left, right):
        x, y = left
        v, w = right
        return ((x * v - 27 * y * w) % self.p, (x * w + y * v + 27 * y * w) % self.p)

    def power(self, value, n):
        result = (1, 0)
        while n:
            if n & 1:
                result = self.multiply(result, value)
            value = self.multiply(value, value)
            n //= 2
        return result


def primes_up_to(bound):
    return [
        p for p in range(2, bound + 1) if all(p % d for d in range(2, isqrt(p) + 1))
    ]


def symbol(a, p):
    return 1 if pow(a % p, (p - 1) // 2, p) == 1 else -1


def root_count(p):
    return sum((x**3 - x - 1) % p == 0 for x in range(p))


def local_data(p):
    """Test the cubic torsor directly, with both split components at once."""
    ordinary = p % 3 == 1
    q = p if ordinary else p * p
    if ordinary and symbol(69, p) == -1:
        # a is outside the prime field, so no cube root is in F_p.
        return q, True
    roots_in_fq = Residues(p).power((0, 1), (q - 1) // 3) == (1, 0)
    return q, not roots_in_fq


def w(m, q):
    total = 0
    while m:
        m //= q
        total += m
    return total


def check_prime_types():
    primes = [p for p in primes_up_to(2000) if 138 % p]
    examples = {}
    for p in primes:
        delta, eta = symbol(-3, p), symbol(69, p)
        count = root_count(p)
        q, nonintegral = local_data(p)
        ordinary_coefficient = 2 * int(q == p and nonintegral)
        assert 6 * ordinary_coefficient == (
            (1 + delta) * (5 - eta) - 2 * (1 + eta) * (count - 1)
        )
        examples.setdefault((delta, eta, count), p)
    assert len(examples) == 6
    print(
        f"Rational-prime splitting formula checked at {len(primes)} primes through 2000."
    )
    for n in (36, 116, 421, 850):
        C = comb(2 * n, n)
        for p in primes:
            if p > 2 * n:
                break
            power, value = 0, C
            while value % p == 0:
                power += 1
                value //= p
            assert power == w(2 * n, p) - 2 * w(n, p)
    print("Binomial carry identity checked at four scales.")


def check_exact_jets():
    gp = which("gp")
    if not gp:
        raise SystemExit(
            "PARI/GP is required to compute the Taylor jets independently."
        )
    bound = 214
    test = [5, 7, 13, 29, 59, 211]
    commands = f"""
x='x; f=z^2-27*z+27; a=Mod(z,f); F=nfinit(f); m={bound};
L=intformal((1+x^6+O(x^(m+1)))^(-1/2),x);
La=intformal((1+a^2*x^6+O(x^(m+1)))^(-1/2),x);
Ga=subst(serreverse(La),x,L);
Laa=intformal((1+27^2*x^6+O(x^(m+1)))^(-1/2),x);
Gnext=subst(serreverse(Laa),x,La);
if(subst(Gnext,x,Ga)!=subst(serreverse(Laa),x,L),error("conjugate composition"));
forprime(p=5,m,if(setsearch({test},p),P=idealprimedec(F,p);for(j=1,#P,forstep(i=1,m,6,c=polcoef(Ga,i);if(c,print(p,\" \",j,\" \",i,\" \",nfeltval(F,c,P[j])))))));
"""
    result = run(
        [gp, "-fq", "-s", "128M"],
        input=commands,
        capture_output=True,
        text=True,
        check=True,
    )
    if result.stderr:
        raise RuntimeError(result.stderr)
    valuations = {}
    for line in result.stdout.splitlines():
        p, place, i, valuation = map(int, line.split())
        valuations.setdefault((p, place), {})[i] = valuation
    assert len(valuations) == sum(1 + (symbol(69, p) == 1) for p in test)
    for (p, _place), values in valuations.items():
        # Unbounded knapsack computes the ideal of all permitted products.
        q, nonintegral = local_data(p)
        costs = [0] * (bound + 1)
        for m in range(1, bound + 1):
            costs[m] = min(
                [costs[m - 1]] + [costs[m - i] + v for i, v in values.items() if i <= m]
            )
            assert costs[m] == (-w(m, q) if nonintegral else 0), (
                p,
                _place,
                m,
                costs[m],
            )
    print(
        f"Exact PARI series and the conjugate composition checked through degree {bound}."
    )
    print(
        f"All cumulative product ideals agree at all {len(valuations)} tested places in every degree."
    )


def check_supersingular_first_layer():
    # In L_a(G)=L_1, if both logs have integral coefficients below q,
    # the possible pole at q is exactly the difference of their coefficients.
    # At T^(6j+1) these are (-1)^j*binom(2j,j)*a^(2j)/(4^j*(6j+1)).
    for p, expected in ((29, True), (59, False)):
        q = p * p
        for j in range((q - 1) // 6):
            k = 6 * j + 1
            if k % p == 0:
                assert comb(2 * j, j) % p == 0
        j = (q - 1) // 6
        b = comb(2 * j, j)
        assert b % p == 0 and (b // p) % p != 0
        nonintegral = Residues(p).power((0, 1), 2 * j) != (1, 0)
        assert nonintegral == expected == local_data(p)[1]
        print(
            f"Direct logarithm check at supersingular p={p}, degree {q}: "
            f"valuation {'-1' if nonintegral else 'at least 0'}."
        )


if __name__ == "__main__":
    check_prime_types()
    check_exact_jets()
    check_supersingular_first_layer()
