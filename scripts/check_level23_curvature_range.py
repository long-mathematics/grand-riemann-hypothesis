# /// script
# requires-python = ">=3.10"
# dependencies = ["numpy==2.5.5", "python-flint==0.9.0"]
# ///
"""Enclose the positive part of the six-cofactor second difference at every real cutoff."""

from heapq import merge
from math import isqrt

import numpy as np
from flint import acb, arb, ctx

from check_level23_eta_prime_sign import eta_coefficients
from check_level23_marked_transfer import prime_sieve
from check_level23_six_prime_product import COFACTORS, SCALE, direct_log_product
from check_level23_fixed_smooth_spectrum import zero_brackets
from check_level23_positive_average import reciprocal_budget


GRID = 512
SHELLS = GRID // 2
LIMIT = 10**8
UNITS = 10**8


def polynomial_events(limit):
    """Changes of the quadratic 2*x^(5/2)*f(log x), in units of 2^-96."""
    eta = eta_coefficients(limit)
    primes = np.flatnonzero(prime_sieve(limit))
    weighted = []
    for prime in primes:
        p = int(prime)
        if eta[p]:
            multiplier = (SCALE*arb(p).log()).floor().unique_fmpz()
            assert multiplier is not None
            weighted.append((p, int(eta[p])*int(multiplier)))

    def onsets(m, sign):
        for p, log_weight in weighted:
            mp = m*p
            if mp > limit:
                return
            w = sign*log_weight
            yield 2*mp, (w, -2*mp*w, mp*mp*w)

    def removals():
        for p, log_weight in weighted:
            if 27*p > 2*limit:
                return
            yield 27*p, (0, -6*p*log_weight, 81*p*p*log_weight)

    return merge(*(onsets(m, sign) for m, sign in COFACTORS), removals())


def range_bins(centers):
    # An extra bin at the right edge also covers the last shifted interval.
    count = centers + SHELLS + 2
    edges = [(arb(i)/GRID).exp() for i in range(count+1)]
    limit = int(edges[-1].ceil().unique_fmpz())
    assert (6*arb(limit).sqrt()/SCALE) < arb(1)/UNITS
    events = iter(polynomial_events(limit))
    knot, increments = next(events)
    left = edges[0]
    a = b = c = 0
    lower = []
    upper = []

    def enclosure(left, right):
        start = (a*left+b)*left+c
        end = (a*right+b)*right+c
        middle = start + (right-left)*(2*a*left+b)/2
        numerator = start.union(middle).union(end)
        # Both functions of x in the denominator are increasing and positive.
        denominator = (left*left*left.sqrt()).union(right*right*right.sqrt())
        result = numerator/denominator * (arb(UNITS)/(2*SCALE))
        low = int(result.lower().floor().unique_fmpz()) - 1
        high = int(result.upper().ceil().unique_fmpz()) + 1
        return low, high

    for end in edges[1:]:
        twice_end = 2*end
        assert twice_end.floor().unique_fmpz() is not None
        lows, highs = [], []
        while knot is not None and knot <= int(twice_end.floor().unique_fmpz()):
            right = arb(knot)/2
            assert left <= right
            low, high = enclosure(left, right)
            lows.append(low)
            highs.append(high)
            left = right
            da, db, dc = increments
            a += da
            b += db
            c += dc
            knot, increments = next(events, (None, None))
        low, high = enclosure(left, end)
        lower.append(min([low]+lows))
        upper.append(max([high]+highs))
        left = end
    return np.array(lower, dtype=np.int64), np.array(upper, dtype=np.int64)


def check_spectrum():
    ctx.prec = 352
    brackets = zero_brackets()
    ctx.prec = 128
    logs = [(arb(m).log(), a) for m, a in COFACTORS]
    cutoff = arb(27)/2
    h = arb(4).log()
    low = arb(0)
    for left, right in brackets:
        t = left.union(right)
        s = acb(arb(1)/2, t)
        numerator = sum(a*(-s*logm).exp() for logm, a in logs)/s
        edge = arb(2)/9 * (-s*cutoff.log()).exp()
        weight = (numerator-edge)/((s+1)*(s+2))
        low += 2*abs(weight).upper()*(1-(t*h).cos()).upper()
    tail = 4*reciprocal_budget(brackets)*(sum(1/arb(m).sqrt() for m, _ in COFACTORS)/4096
                                            + 2/(9*cutoff.sqrt()))
    assert low < arb("0.031021") and tail < arb("0.000173")
    assert low+tail < arb("0.03120")
    assert 4096*arb("0.03120") < 32*6*arb(2).log()
    print("Dilation by four, on RH: low amplitude and full tail bounds", low, tail)


def refine_products(unresolved, sign):
    if not unresolved:
        return []
    last = max(unresolved)
    largest_y = last*((last-1).bit_length()+1)
    limit = 16*largest_y
    eta = eta_coefficients(limit)
    primes = [int(p) for p in np.flatnonzero(prime_sieve(limit))]
    logs = {}
    prefixes = [arb(0)]
    for j in range(1,isqrt(largest_y)+1):
        for c in (1,4,16):
            n = c*j*j
            if n not in logs:
                logs[n] = direct_log_product(n, primes, eta)
        log_h = 64*logs[4*j*j]-1024*logs[j*j]-logs[16*j*j]
        positive = log_h if sign == "+" else -log_h
        assert positive > 0 or positive <= 0
        prefixes.append(prefixes[-1]+max(arb(0),positive))
    failed = []
    for n in unresolved:
        y=n*((n-1).bit_length()+1)
        margin = prefixes[isqrt(y)]-prefixes[isqrt(n-1)] - 32*y**3*arb(2).log()
        assert margin < 0 or margin > 0
        if margin > 0:
            failed.append(n)
    return failed


def check_integer_products(low, high):
    # Y = N ceil(log_2(2N)); all indices and comparisons below are rational.
    cutoff = 2**18
    largest_y = cutoff*((cutoff-1).bit_length()+1)
    upper_prefixes = [[0], [0]]
    lower_prefixes = [[0], [0]]
    for j in range(1, isqrt(largest_y)+1):
        bins = [int((GRID*arb(c*j*j).log()).floor().unique_fmpz()) for c in (1,4,16)]
        i, m, k = bins
        upper = int(2*high[m]-low[i]-low[k])
        lower = int(2*low[m]-high[i]-high[k])
        for i, (lo, hi) in enumerate([(lower,upper),(-upper,-lower)]):
            upper_prefixes[i].append(upper_prefixes[i][-1] + j**5*max(hi,0))
            lower_prefixes[i].append(lower_prefixes[i][-1] + j**5*max(lo,0))
    assert arb(6931)/10000 < arb(2).log() < arb(6932)/10000
    for sign, lower, upper in zip(["+", "-"], lower_prefixes, upper_prefixes):
        failed, undecided = [], []
        for n in range(1, cutoff+1):
            y = n*((n-1).bit_length()+1)
            left, right = isqrt(n-1), isqrt(y)
            scaled_limit = 32*y**3*2*UNITS
            if 4096*10000*(upper[right]-upper[left]) <= 6931*scaled_limit:
                continue
            if 4096*10000*(lower[right]-lower[left]) > 6932*scaled_limit:
                failed.append(n)
            else:
                undecided.append(n)
        assert all(n < 1000 for n in failed + undecided)
        failed += refine_products(undecided, sign)
        expected = (74,151) if sign == "+" else (127,481)
        assert (len(failed),max(failed)) == expected
        print(f"Product sign {sign} through {cutoff}: {len(failed)} failures, last at {max(failed)}", flush=True)


def main():
    ctx.prec = 128
    check_spectrum()
    centers = int((arb(LIMIT).log()*GRID).ceil().unique_fmpz())
    assert (arb(centers-1)/GRID).exp() < LIMIT < (arb(centers)/GRID).exp()
    low, high = range_bins(centers)
    check_integer_products(low, high)
    scales = 10**9
    V = arb("0.002116")
    probabilities = []
    for j in range(SHELLS):
        if j == 0:
            probabilities.append(scales)
        else:
            t = arb(j)/GRID
            probability = min(arb(1), (V/t**2).upper(), (2*(-t*t/(2*V)).exp()).upper())
            p = int((scales*probability).upper().ceil().unique_fmpz())
            assert 0 <= p <= scales
            probabilities.append(p)
    B = arb(SHELLS)/GRID
    tail = 96*arb(LIMIT).sqrt() * (V/8-(B-V/2)**2/(2*V)).exp()
    assert tail < arb("1e-19")
    for lows, highs, sign in [(low, high, "+"), (-high, -low, "-")]:
        # f vanishes below x=1. The envelope uses units 1/(2*UNITS).
        padded = np.pad(lows, (SHELLS+1, 0))
        idx = np.arange(centers) + SHELLS+1
        previous = np.zeros(centers, dtype=np.int64)
        total = np.zeros(centers, dtype=np.int64)
        for j, probability in enumerate(probabilities):
            left = np.minimum(padded[idx-j-1], padded[idx-j])
            right = np.minimum(padded[idx+j], padded[idx+j+1])
            current = np.maximum(previous, 2*highs[:centers]-left-right)
            # Nonnegative weighted increments, each probability at most scales.
            assert int(current.max())*scales < 2**63
            total += (current-previous)*probability
            previous = current
        for minimum in [1, 10000, 1000000, 10000000]:
            start = max(0, int((arb(minimum).log()*GRID).lower().floor().unique_fmpz()))
            i = start + int(total[start:].argmax())
            bound = arb(int(total[i]))/(2*UNITS*scales)+tail
            print(f"{sign} curvature, {minimum} <= x <= {LIMIT}: {bound.str(10)}, bin {i}", flush=True)
        target = arb("0.005077") if sign == "+" else arb("0.005122")
        assert arb(int(total.max()))/(2*UNITS*scales)+tail < target


if __name__ == "__main__":
    main()
