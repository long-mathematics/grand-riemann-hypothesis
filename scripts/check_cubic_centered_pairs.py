# /// script
# requires-python = ">=3.10"
# dependencies = ["numpy==2.5.5", "python-flint==0.9.0"]
# ///
"""Check the centered two-prime sum by exact integer prefix moments."""
from argparse import ArgumentParser
from bisect import bisect_right
from itertools import groupby, tee

from check_cubic_prime_covariance import endpoint
from check_cubic_trace_windows import signed_primes


def prefix_moments(prime_terms, cutoffs):
    """At t return sums of P, P² through t, and the first three moments of a_p²."""
    stream = iter(prime_terms)
    next_term = next(stream, None)
    last = trace = total = square = q0 = q1 = q2 = 0
    for t in cutoffs:
        while next_term is not None and next_term[0] <= t:
            p, a = next_term
            gap = p - last
            total += gap * trace
            square += gap * trace**2
            trace += a
            last = p
            q0 += a*a
            q1 += p*a*a
            q2 += p*p*a*a
            next_term = next(stream, None)
        yield (total + (t+1-last)*trace, square + (t+1-last)*trace**2, q0, q1, q2)


def pair_sum(n, z, left, right):
    total, square, q0, q1, q2 = (y-x for x, y in zip(left, right))
    energy = (z-n+1)*square - total**2
    diagonal = (n+z+1)*q1 - q2 - n*(z+1)*q0
    assert energy >= 0 and diagonal >= 0 and (energy-diagonal) % 2 == 0
    return (energy-diagonal)//2


def signs(d, cutoffs):
    """A new block starts whenever Z ceases to increase."""
    def digits(n):
        return (n.bit_length()-1).bit_length()

    counts = [0, 0, 0]
    last_nonnegative = None
    for _, block in groupby(cutoffs, key=digits):
        ns = list(block)
        terms = signed_primes(d, endpoint(ns[-1]))
        left_stream, right_stream = tee(terms)
        left = prefix_moments(left_stream, (n-1 for n in ns))
        right = prefix_moments(right_stream, (endpoint(n) for n in ns))
        for n, low, high in zip(ns, left, right):
            # P is summed on [N,Z]. At a prime N the diagonal contribution is zero.
            value = pair_sum(n, endpoint(n), low, high)
            counts[1+(value>0)-(value<0)] += 1
            if value >= 0:
                last_nonnegative = n
    return tuple(counts), last_nonnegative


def check_direct(d):
    ns = list(range(8, 600))
    terms = list(signed_primes(d, max(map(endpoint, ns))))
    ps = [p for p, _ in terms]
    left = prefix_moments(terms, (n-1 for n in ns))
    all_z = sorted({endpoint(n) for n in ns})
    high = dict(zip(all_z, prefix_moments(terms, all_z)))
    for n, low in zip(ns, left):
        z = endpoint(n)
        local = terms[bisect_right(ps,n):bisect_right(ps,z)]
        direct = sum((p-n)*(z+1-q)*a*b for i, (p,a) in enumerate(local)
                     for q,b in local[i+1:])
        assert pair_sum(n, z, low, high[z]) == direct


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--first", type=int, default=100_000)
    parser.add_argument("--last", type=int, default=1_000_000)
    parser.add_argument("--max-root", type=int, default=10_000)
    args = parser.parse_args()
    if not 2 <= args.first <= args.last or args.max_root < 10:
        parser.error("require 2 <= first <= last and max-root >= 10")
    for d in (23, 108):
        check_direct(d)
        dense = signs(d, range(args.first, args.last+1))
        squares = signs(d, (i*i for i in range(10, args.max_root+1)))
        if (args.first, args.last) == (100_000, 1_000_000):
            assert dense == {23: ((855576, 0, 44425), 431513),
                             108: ((784932, 0, 115069), 527263)}[d]
        if args.max_root == 10_000:
            assert squares == {23: ((9860, 0, 131), 5456896),
                               108: ((8995, 0, 996), 73908409)}[d]
        print(f"{d}: dense {dense}, squares {squares}", flush=True)


if __name__ == "__main__":
    main()
