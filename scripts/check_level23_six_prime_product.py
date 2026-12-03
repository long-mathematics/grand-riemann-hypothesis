# /// script
# requires-python = ">=3.10"
# dependencies = ["numpy==2.5.5", "python-flint==0.9.0"]
# ///
"""Compare the six-cofactor rational prime product with one at consecutive cutoffs."""

import argparse

from flint import arb, ctx

from check_level23_eta_prime_sign import eta_coefficients
from check_level23_marked_transfer import prime_sieve


DEFAULT_LIMIT = 10**6
COFACTORS = ((1, 1), (2, -1), (3, -1), (6, 1), (8, 1), (13, -1))
SCALE = 2**96


def build_events(limit, primes, eta):
    events = [0] * (4*limit + 3)
    for p in primes:
        if not eta[p]:
            continue
        log_floor = (SCALE * arb(p).log()).floor().unique_fmpz()
        assert log_floor is not None
        trace_log = int(eta[p]) * int(log_floor)
        # Third backward difference of (j-4mp)_+ squared, where j=4x.
        for m, sign in COFACTORS:
            start = 4*m*p + 1
            if start > 4*limit:
                break
            events[start] += sign * trace_log
            events[start + 1] += sign * trace_log

        stop = 54*p
        if stop <= 4*limit:
            # All six terms are active here. Their signed polynomial is
            # zero at j=54p and its slope in j is 24p.
            slope = 24*p
            events[stop + 1] -= trace_log * slope
            events[stop + 2] += trace_log * slope
    return events


def direct_log_product(n, primes, eta):
    total = arb(0)
    for p in primes:
        if p > n:
            break
        if 27*p <= 2*n or not eta[p]:
            continue
        weight = sum(sign*(n-m*p)**2 for m, sign in COFACTORS if m*p <= n)
        total += int(eta[p])*weight*arb(p).log()
    return total


def isolate_crossing(left, primes, eta):
    # Recompute the three Bernstein coefficients on [left, left+1/2]
    # independently from the prime sum, then bisect its unique real zero.
    first = direct_log_product(left, primes, eta)
    last = direct_log_product(left + arb(1)/2, primes, eta)
    middle = 2*direct_log_product(left + arb(1)/4, primes, eta) - (first + last)/2
    increasing = first < middle and middle < last
    assert increasing or last < middle and middle < first
    assert first*last < 0
    lo, hi = arb(0), arb(1)
    for _ in range(75):
        t = (lo + hi)/2
        value = (1-t)**2*first + 2*t*(1-t)*middle + t**2*last
        assert value > 0 or value < 0
        if (value < 0) == increasing:
            lo = t
        else:
            hi = t
    return left + lo.union(hi)/2


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--limit", type=int, default=DEFAULT_LIMIT)
    args = parser.parse_args()
    if args.limit < 1:
        parser.error("the upper cutoff must be positive")
    limit = args.limit
    ctx.prec = 160
    eta = eta_coefficients(max(13, limit))
    assert tuple((m, int(eta[m])) for m in range(1,14) if eta[m]) == COFACTORS
    primes = [p for p, indicator in enumerate(prime_sieve(limit)) if indicator]
    events = build_events(limit, primes, eta)
    difference = first = value = 0
    crossings = []
    integer_runs = [(1, 0)]
    previous = None
    midpoint = None
    for j in range(4*limit + 1):
        difference += events[j]
        first += difference
        value += first
        # value/SCALE approximates 16 log G(j/4). There are at most j
        # primes, |a_p| <= 2 and six weights of absolute size at most j^2.
        error = 12*j**3
        if j % 4 == 0 and j >= 12:
            assert abs(value) > error
            sign = 1 if value > 0 else -1
            if sign != integer_runs[-1][1]:
                integer_runs.append((j//4, sign))
            if j <= 200 or j//4 in (1000, limit):
                direct = direct_log_product(j//4, primes, eta)
                estimate = (arb(value)/SCALE + arb(0, arb(error)/SCALE))/16
                assert estimate.overlaps(direct)
        if j % 2:
            midpoint = value
        else:
            if j >= 14:
                # All breakpoints lie on the half-integer grid. Twice the
                # middle Bernstein coefficient is 4Q(mid)-Q(left)-Q(right).
                middle = 4*midpoint - previous - value
                if min(previous, value) > error and middle > 6*error:
                    pass
                elif max(previous, value) < -error and middle < -6*error:
                    pass
                else:
                    assert previous*value < 0
                    crossings.append(isolate_crossing(arb(j-2)/4, primes, eta))
            previous = value
    # For 1<=x<=2 the sum is empty or zero; on 2<x<=3 only p=2
    # contributes and log G(x)=-(x-2)^2 log 2.
    print("Start of each constant-sign integer interval for log G(N):", integer_runs)
    print("All real crossings above 2:", crossings)
    if limit == DEFAULT_LIMIT:
        assert integer_runs == [(1, 0), (3, -1), (2391, 1), (3033, -1)]
        assert len(crossings) == 2
        assert 2390 < crossings[0] < 2391 and 3032 < crossings[1] < 3033
    final = direct_log_product(limit, primes, eta)
    print(f"log G({limit}) =", final)


if __name__ == "__main__":
    main()
