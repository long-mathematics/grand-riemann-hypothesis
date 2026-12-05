# /// script
# requires-python = ">=3.10"
# dependencies = ["numpy==2.5.5", "python-flint==0.9.0"]
# ///
"""Check two-prime signs throughout an interval of integer cutoffs."""
import argparse
from bisect import bisect_right
from fractions import Fraction
from math import isqrt

from check_cubic_trace_windows import signed_primes


def endpoint(n):
    k = (n.bit_length() - 1).bit_length()
    return n + n // k


class PrimePrefixes:
    """Every prefix is exact; reciprocal floors are in units of 2^-72."""
    scale = 1 << 72

    def __init__(self, d, limit):
        self.primes, self.trace, self.weighted_trace = [], [0], [0]
        self.pair, self.weighted_pair = [0], [0]
        self.reciprocal, self.reciprocal_pair = [0], [0]
        for q, a in signed_primes(d, limit):
            prefix = self.trace[-1]
            self.primes.append(q)
            self.trace.append(prefix + a)
            self.weighted_trace.append(self.weighted_trace[-1] + q*a)
            self.pair.append(self.pair[-1] + a*prefix)
            self.weighted_pair.append(self.weighted_pair[-1] + q*a*prefix)
            self.reciprocal.append(self.reciprocal[-1] + self.scale*a//q)
            self.reciprocal_pair.append(self.reciprocal_pair[-1] + self.scale*a*prefix//q)

    def sums(self, n):
        z = endpoint(n)
        i, j = bisect_right(self.primes, n), bisect_right(self.primes, z)
        def centered(pair, single, end=j):
            return pair[end]-pair[i] - self.trace[i]*(single[end]-single[i])
        def triangular(at, end):
            return ((at+1)*centered(self.pair, self.trace, end)
                    - centered(self.weighted_pair, self.weighted_trace, end))
        integer = triangular(z, j)
        split = max(n, z-isqrt(n))
        capped = integer - triangular(split, bisect_right(self.primes, split))
        approx = centered(self.reciprocal_pair, self.reciprocal)
        error = (j-i)*(1+abs(self.trace[i]))
        return integer, approx-error, approx+error, centered(self.pair, self.trace), capped


def check_small(d):
    seq = list(signed_primes(d, 1200))
    prefixes = PrimePrefixes(d, 1200)
    for n in range(30, 800, 7):
        z = endpoint(n)
        terms = [(p, a) for p, a in seq if n < p <= z]
        exact = sum((Fraction(a*b, q) for i, (_, a) in enumerate(terms)
                     for q, b in terms[i+1:]), Fraction(0))
        triangular = sum((z+1-q)*a*b for i, (_, a) in enumerate(terms) for q, b in terms[i+1:])
        integer, lower, upper, unweighted, capped = prefixes.sums(n)
        assert capped == sum(min(isqrt(n), z+1-q)*a*b for i, (_, a) in enumerate(terms)
                             for q, b in terms[i+1:])
        assert unweighted == sum(a*b for i, (_, a) in enumerate(terms) for _, b in terms[i+1:])
        assert triangular == integer and lower <= exact*prefixes.scale <= upper


def check_interval(d, first, last):
    check_small(d)
    # At k changes endpoint(n) can drop. Its largest possible value across
    # the interval is bounded by allowing the smallest k everywhere.
    min_k = (first.bit_length() - 1).bit_length()
    data = PrimePrefixes(d, last + last//min_k)
    rational_counts, integer_counts = [0, 0, 0], [0, 0, 0]
    unweighted_counts, capped_counts = [0, 0, 0], [0, 0, 0]
    for n in range(first, last+1):
        integer, low, high, unweighted, capped = data.sums(n)
        capped_counts[1+(capped>0)-(capped<0)] += 1
        unweighted_counts[1+(unweighted>0)-(unweighted<0)] += 1
        if high < 0:
            rational_counts[0] += 1
        elif low > 0:
            rational_counts[2] += 1
        else:
            # Small custom cutoffs can have an exactly vanishing sum.
            z = endpoint(n)
            i, j = bisect_right(data.primes, n), bisect_right(data.primes, z)
            exact = sum((Fraction((data.trace[k+1]-data.trace[k])*(data.trace[k]-data.trace[i]),
                                  data.primes[k]) for k in range(i, j)), Fraction(0))
            rational_counts[1+(exact>0)-(exact<0)] += 1
        integer_counts[1+(integer>0)-(integer<0)] += 1
    return tuple(rational_counts), tuple(integer_counts), tuple(unweighted_counts), tuple(capped_counts)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--first", type=int, default=100_000)
    parser.add_argument("--last", type=int, default=1_000_000)
    args = parser.parse_args()
    if not 2 <= args.first <= args.last:
        parser.error("require 2 <= first <= last")
    certified = {
        23: ((858349, 0, 41652), (843845, 0, 56156), (856376, 6, 43619), (856868, 0, 43133)),
        108: ((782929, 0, 117072), (769240, 0, 130761), (781857, 121, 118023), (779458, 0, 120543)),
    }
    for d in (23, 108):
        counts = check_interval(d, args.first, args.last)
        if (args.first, args.last) == (100_000, 1_000_000):
            assert counts == certified[d]
        print(f"conductor {d}, N in [{args.first},{args.last}]: "
              f"negative, zero, positive counts: C={counts[0]}, S={counts[1]}, U={counts[2]}, capped={counts[3]}")


if __name__ == "__main__":
    main()
