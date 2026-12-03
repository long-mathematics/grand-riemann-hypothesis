# /// script
# requires-python = ">=3.10"
# dependencies = ["python-flint==0.9.0"]
# ///
"""Enclose the three weighted, distinct semiprime counts in [x/3, 3x]."""

import argparse
from bisect import bisect_left, bisect_right
from itertools import product
from math import prod

from flint import arb, ctx

from check_level23_marked_transfer import prime_sieve, verified_principal_primes


def spline_weight():
    """Return the certified density of the infinite uniform convolution."""
    widths = (614, 354, 106, 23)
    tail = arb(3).log() - arb(sum(widths))/1000
    variance = tail**2/9  # sum of (2^-j * tail)^2 / 3 for j >= 1
    cubic_error = (tail*variance).upper()
    knots = []
    for choices in product((0, 1), repeat=len(widths)):
        selected = sum(h*flag for h, flag in zip(widths, choices))
        knot = arb(2*selected - sum(widths))/1000
        knots.append((knot, (-1)**sum(choices)))
    normalizer = 6*prod(2*arb(h)/1000 for h in widths)

    def density(v):
        total = arb(0)
        for knot, sign in knots:
            y = v-knot
            if y < -tail:
                continue
            # The expected positive cube is exact outside the tail's support.
            y_plus = y.max(arb(0))
            value = y_plus*(y_plus*y_plus + 3*variance)
            if not y > tail:
                # f(y)=(y_+)^3 has 6-Lipschitz second derivative.
                value += arb(0, cubic_error)
            total += sign*value
        return (total/normalizer).max(arb(0))

    return density


def prime_classes(limit):
    prime = prime_sieve(limit)
    principal = verified_principal_primes(limit, prime)
    even_classes = {a*a % 23 for a in range(1, 23)}
    primes = [p for p in range(2, limit + 1)
              if prime[p] and p != 23 and p % 23 in even_classes]
    return primes, principal


def products(lower, upper, primes):
    """Enumerate all distinct contributing prime pairs with lower <= pq <= upper."""
    for i, p in enumerate(primes):
        if p*p >= upper:
            break
        first_q = max(p+1, (lower+p-1)//p)
        start = bisect_left(primes, first_q, lo=i+1)
        stop = bisect_right(primes, upper//p, lo=start)
        for q in primes[start:stop]:
            yield p, q


def counts(x, primes, principal, density):
    """Enclose the three weighted counts and their signed race."""
    weighted = [arb(0), arb(0), arb(0)]
    for p, q in products((x+2)//3, 3*x, primes):
        ratio = arb(p*q)/x
        weight = density(ratio.log())/ratio.sqrt()
        weighted[principal[p]+principal[q]] += weight
    irreducible, mixed, split = weighted
    return split, irreducible, mixed, 4*split+irreducible-2*mixed



def check_continuum(primes, principal, density):
    """Certify the full real interval (2,1000] with bounded derivatives."""
    assert principal.index(1) == 59
    assert all(p in primes and not principal[p] for p in (2, 3, 13))
    # For 2 < x <= 30 only nonnegative terms contribute. The open supports
    # of n=6 and n=26 overlap and cover this entire interval.
    first, second = arb(614)/1000, arb(354)/1000
    # Differentiate one box. The other convolved factors have density in
    # [0, 1/(2h_2)], hence their two translates differ by at most 1/(2h_2).
    derivative = arb(3).sqrt()*(1/(4*first*second) + 1/(4*first))
    assert derivative < arb("2.70")
    minimum = None
    for n in range(30, 1001):
        race = counts(n, primes, principal, density)[-1]
        lower = (2*n-1+5)//6
        upper = (6*n+3)//2
        mass = sum(2**(principal[p]+principal[q]) for p, q in products(lower, upper, primes))
        # On [n-1/2,n+1/2], each individual derivative costs at most
        # derivative/(n-1/2). Multiply by the half-width and total trace mass.
        margin = race - derivative*mass/(2*n-1)
        minimum = margin.lower() if minimum is None else minimum.min(margin.lower())
    assert minimum > 0
    print("All real 2 < x <= 1000 have positive race. Panel minimum from 29.5:", minimum)


DEFAULT_BOUNDS = {
    100: ("5.12548929", "5.12548933"),
    1000: ("8.00068557", "8.00068571"),
    10000: ("14.5355547", "14.5355556"),
    100000: ("24.2453578", "24.2453669"),
}

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("centers", type=int, nargs="*", default=list(DEFAULT_BOUNDS))
    args = parser.parse_args()
    if not args.centers or min(args.centers) < 2:
        parser.error("provide integer centers of at least 2")
    ctx.prec = 128
    primes, principal = prime_classes(max(1501, 3*max(args.centers)//2))
    density = spline_weight()
    for x in args.centers:
        ss, ii, si, race = counts(x, primes, principal, density)
        if x in DEFAULT_BOUNDS:
            lo, hi = DEFAULT_BOUNDS[x]
            assert arb(lo) < race < arb(hi)
        print(f"x={x}: SS={ss}, II={ii}, SI={si}, race={race}")
    check_continuum(primes, principal, density)


if __name__ == "__main__":
    main()
