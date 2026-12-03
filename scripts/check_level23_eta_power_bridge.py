# /// script
# requires-python = ">=3.10"
# dependencies = ["python-flint==0.9.0"]
# ///
"""Certify the signed correction from squares and higher powers in the level-23 eta sum."""

from bisect import bisect_right
from collections import Counter
from math import isqrt

from flint import arb, ctx

from check_level23_marked_transfer import cubic_splits, prime_sieve, principal_primes


LIMIT = 10**15
GRID = 48
START = 13*GRID+3*GRID//4  # 13.75 < log(10^6)
STOP = 30*GRID


def logarithmic_cuts():
    # cuts[j] is the smallest integer n such that log(n) >= j/GRID.
    cuts = [1]
    while cuts[-1] <= LIMIT:
        value = (arb(len(cuts))/GRID).exp().ceil().unique_fmpz()
        if value is None:
            raise ArithmeticError("Increase precision to separate a log-bin boundary")
        cuts.append(int(value))
    return cuts


def count_powers(cuts):
    limit = isqrt(LIMIT)
    prime = prime_sieve(limit)
    split = principal_primes(limit, prime)
    residues = {n*n % 23 for n in range(1, 23)}
    positive = [Counter() for _ in cuts]
    negative = [Counter() for _ in cuts]
    for p in range(2, limit+1):
        if not prime[p]:
            continue
        if p != 23 and p <= 10000:
            assert bool(split[p]) == cubic_splits(p)
        k = 1 if p == 23 else 2
        n = p**k
        while n <= LIMIT:
            if p == 23:
                trace = 1
            elif split[p]:
                trace = 2
            elif p % 23 not in residues:
                trace = 2 if k % 2 == 0 else 0
            else:
                trace = 2 if k % 3 == 0 else -1
            if trace:
                j = bisect_right(cuts, n)-1
                (positive if trace > 0 else negative)[j][k] += abs(trace)
            n *= p
            k += 1
    weights = []
    for j, (lower, pos, neg) in enumerate(zip(cuts, positive, negative)):
        if pos or neg:
            # Use the smallest possible 1-1/n^2 for positive traces
            # and the upper bound one for the negative ones.
            a = sum(arb(n)/k for k, n in pos.items())*(1-arb(1)/lower**2)
            b = sum((arb(n)/k for k, n in neg.items()), arb(0))
            weights.append((j, a, b))
    return weights


def eta_bounds(index, b):
    # If log(p^k) lies in bin j and U in bin l then
    # v=log(p^k)-U lies in [(j-l-1)/GRID,(j-l+1)/GRID].
    v = arb(arb(index)/GRID, arb(1)/GRID)
    r = (-b*abs(v).exp()).exp()
    lower_r, upper_r = r.lower().max(arb(0)), r.upper()
    factor = (-v).max(arb(0)).exp()
    # After isolating (1-r)(1-r^2), bound the product of all
    # remaining (1-r^n) and (1-r^(23n)) below by 1 minus their sum.
    tail = 1-upper_r**3/(1-upper_r)-upper_r**23/(1-upper_r**23)
    lower = factor.lower()*lower_r*(1-upper_r)*(1-upper_r**2)*tail
    upper = factor.upper()*upper_r*(1-lower_r)*(1-lower_r**2)
    return lower.lower(), upper.upper()


def main():
    ctx.prec = 128
    cuts = logarithmic_cuts()
    assert arb(START)/GRID < arb(10**6).log()
    weights = count_powers(cuts)
    b = 2*arb.pi()/arb(23).sqrt()
    bounds = {d: eta_bounds(d, b) for d in range(-STOP, len(cuts)-START+1)}
    # Every exponent has a unique prime base and |trace|/k <= 1 here.
    # Apply theta(t) <= exp(-t) and sum over all integers above LIMIT.
    t = b*(-arb(30)).exp()
    tail = 30*(-t*LIMIT).exp()/(1-(-t).exp())
    assert tail < arb('1.398e-39')
    minvalue = None
    minpanel = None
    for l in range(START, STOP):
        positive = arb(0)
        negative = arb(0)
        for j, a, c in weights:
            lo, hi = bounds[j-l]
            positive += a*lo
            negative += c*hi
        subtotal = positive-negative
        assert subtotal > 0
        # U*exp(-U/2) is decreasing on these positive panels.
        right = arb(l+1)/GRID
        value = right*(-right/2).exp()*subtotal-tail
        if minvalue is None or value < minvalue:
            minvalue, minpanel = value, l
        else:
            assert minvalue < value
    print('Upper bound on discarded absolute tail:', tail)
    print('Lower bound on every real panel:', minvalue)
    print('Smallest bound occurs in log panel',minpanel,'/',GRID)
    assert minvalue > arb('.11910195') and minpanel == 943


if __name__ == '__main__':
    main()
