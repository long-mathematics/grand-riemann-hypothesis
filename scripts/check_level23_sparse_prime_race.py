# /// script
# requires-python = ">=3.10"
# dependencies = ["python-flint==0.9.0"]
# ///
"""Certify the zero-weight margin and the continuous 5:3 prime race."""
import argparse
import json
from heapq import merge
from itertools import groupby
from operator import itemgetter
from pathlib import Path

from flint import arb, ctx

from check_level23_marked_transfer import prime_sieve, principal_primes
from check_level23_weil_intervals import prime_data


def margin():
    """Bound each low-zero pair at its bracket midpoint using a Lipschitz error."""
    path = Path(__file__).resolve().parents[1] / "output" / "level23_zeros_4096.json"
    data = json.loads(path.read_text())
    brackets = data["bracket_numerators"]
    assert (data["grid_denominator"], data["height"], len(brackets)) == (64, 4096, 9188)
    r = arb(5) / 3
    root_r = r.sqrt()
    log_r = r.log()
    mass_lower = arb(0)
    oscillation = arb(0)
    previous = 0
    for lo, hi in brackets:
        assert previous <= lo < hi <= 64 * 4096
        previous = hi
        phase = log_r * (lo + hi) / 128
        # |r - sqrt(r) exp(i phase)|, evaluated without subtractive cancellation.
        length = ((r - root_r)**2 + 4 * r * root_r * (phase / 2).sin()**2).sqrt()
        radius = root_r * log_r * (hi - lo) / 128
        oscillation += 8192 * (length + radius) / (1024 + lo**2)
        mass_lower += arb(8192) / (1024 + hi**2)
    # Upper bound for S0 from the independently reproducible Fricke integral.
    high_mass = arb("0.3394382046199314968393416372951054") - mass_lower
    oscillation += (r + root_r) * high_mass
    surplus = 2 * (r - root_r) - oscillation
    assert surplus > arb("0.00198")
    print("RH upper bound for oscillation:", oscillation)
    print("RH lower bound for the asymptotic margin:", surplus)


def prime_events(primes, split, limit, entering):
    # u=5x. Each good prime enters at u=3p and leaves the taper at u=5p.
    factor = 3 if entering else 5
    end = (5 * limit) // factor
    p = primes.find(b"\x01", 2, end + 1)
    while p >= 0:
        if p != 23:
            trace, _ = prime_data(p, split)
            if trace:
                yield factor * p, p, trace, entering
        p = primes.find(b"\x01", p + 1, end + 1)


def finite_race(limit):
    r = arb(5) / 3
    prime_limit = 5 * limit // 3
    primes = prime_sieve(prime_limit)
    split = principal_primes(prime_limit, primes)
    events = merge(prime_events(primes, split, limit, True),
                   prime_events(primes, split, limit, False), key=itemgetter(0))
    slope = arb(0)
    intercept = arb(0)
    checks = 0
    for u, group in groupby(events, key=itemgetter(0)):
        # The race is affine between events and concave across downward jumps.
        old_slope = slope
        old_intercept = intercept
        for _, p, trace, entering in group:
            weight = trace * arb(p).log()
            delta = weight / (3 * p)
            if entering:
                slope -= delta
                intercept += weight
            else:
                slope += delta
                intercept -= r * weight
        if u == 6:
            assert (old_slope * u + old_intercept).is_zero() and slope > 0
        elif u > 6 and slope > old_slope:
            assert old_slope * u + old_intercept > 0, u
            checks += 1
        elif u > 6:
            assert slope < old_slope, u  # certifies the direction at coincident events
    endpoint = slope * (5 * limit) + intercept
    assert endpoint > 0
    print(f"Verified positivity for every real 6/5 < x <= {limit:,}.")
    print(f"Interior positive slope jumps checked after 6/5: {checks:,}.")
    print("Normalized endpoint value:", endpoint / arb(limit).sqrt())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--limit", type=int, default=10**8)
    args = parser.parse_args()
    if args.limit < 2:
        parser.error("--limit must be at least 2")
    ctx.prec = 144
    margin()
    finite_race(args.limit)
