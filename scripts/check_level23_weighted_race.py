# /// script
# requires-python = ">=3.10"
# dependencies = ["python-flint==0.9.0"]
# ///
"""Certify sharp upper bounds for the uncentered level-23 weighted prime prefixes.

The main scan covers s=1/2, 9/10 and 1. The largest prefix on [2,10^8]
occurs throughout [2,3). For every real s>=1/2 the same claim follows by
partial summation. If S_s(y)<=S_s(2), then for t>s one has
S_t(x) = x^(s-t) S_s(x) + (t-s) integral_2^x S_s(y)y^(s-t-1)dy
       <= 2^(s-t) S_s(2).
"""

import argparse
import json
from fractions import Fraction
from pathlib import Path

from flint import arb, ctx

from check_level23_centered_primes import DEFAULT_CENTER_CUTOFF, centering_constant
from check_level23_marked_transfer import cubic_splits, prime_sieve, principal_primes
from check_level23_weil_intervals import fricke_ratio


DEFAULT_LIMIT = 10**8
DEFAULT_EXPONENT = Fraction(9, 10)
# Decimal regression targets for optional modes; the printed balls are tighter.
REFERENCE_ENDPOINTS = {
    Fraction(1, 2): "-11.1201749074383054821483026",
    Fraction(9, 10): "-1.72095140643044177250606942",
    Fraction(11, 12): "-1.64883793320445799793783306",
    Fraction(15, 16): "-1.56552998219025056834391405",
    Fraction(31, 32): "-1.45297313783620807315690044",
    Fraction(63, 64): "-1.40159135813508270411765403",
}


class Maximum:
    """Enclose the maximum of several balls, recording a certified unique winner."""

    def __init__(self):
        self.value = None
        self.start = None
        self.stop = None

    def observe(self, p, value):
        if self.value is None or value > self.value:
            self.value = value
            self.start = p
            self.stop = None
        elif not value < self.value:
            # Rigorous maximum value, but overlapping balls do not identify a winner.
            self.value = self.value.max(value)
            self.start = None
            self.stop = None

    def close_previous_plateau(self, p):
        if self.start is not None and self.stop is None:
            self.stop = p


def show_plateau(label, maximum, limit):
    if maximum.start is None:
        raise ArithmeticError("Increase working precision to distinguish the maximizing primes")
    interval = (f"[{maximum.start}, {maximum.stop})" if maximum.stop is not None
                else f"[{maximum.start}, {limit}]")
    print(f"{label} {maximum.value}, on {interval}.")


def check(limit, exponents, centering):
    prime = prime_sieve(limit)
    split = principal_primes(limit, prime)
    residues = {a*a % 23 for a in range(1, 23)}
    totals = [arb(0) for _ in exponents]
    maxima = [Maximum() for _ in exponents]
    after_two = [Maximum() for _ in exponents]
    shifts = [1-arb(s.numerator)/s.denominator for s in exponents]
    counts = {-1: 0, 2: 0}
    for p in range(2, limit+1):
        if not prime[p] or p == 23 or p % 23 not in residues:
            continue
        # An even Frobenius has trace 2 in the principal norm class, -1 otherwise.
        # Check the classification directly by cubic modular powers at small primes.
        if p <= 10000:
            assert bool(split[p]) == cubic_splits(p)
        trace = 2 if split[p] else -1
        counts[trace] += 1
        logp = arb(p).log()
        signed_weight = trace*logp/p
        for i, shift in enumerate(shifts):
            totals[i] += signed_weight if exponents[i] == 1 else signed_weight*(logp*shift).exp()
            maxima[i].close_previous_plateau(p)
            maxima[i].observe(p, totals[i])
            if p >= 3:
                after_two[i].close_previous_plateau(p)
                after_two[i].observe(p, totals[i])

    for i, s in enumerate(exponents):
        print(f"s = {s}")
        show_plateau("Largest prefix:", maxima[i], limit)
        if limit >= 3:
            show_plateau("Largest prefix for x >= 3:", after_two[i], limit)
        print(f"Prefix at {limit}: {totals[i]}")
        # The default finite claim also implies S_t(x) <= -log(2)/2^t for
        # every real t >= s by partial summation from p=2.
        if s in REFERENCE_ENDPOINTS and limit == DEFAULT_LIMIT:
            assert maxima[i].start == 2 and maxima[i].stop == 3
            assert after_two[i].start == 3 and after_two[i].stop == 13
            assert maxima[i].value < 0
            assert abs(totals[i]-arb(REFERENCE_ENDPOINTS[s])) < arb("1e-25")
    print(f"Nonzero prime steps: {counts[2]} completely split, {counts[-1]} irreducible.")
    centered_endpoint = totals[exponents.index(Fraction(1))] + centering
    print(f"S_1({limit}) + lambda: {centered_endpoint}")
    if limit == DEFAULT_LIMIT:
        assert totals[exponents.index(DEFAULT_EXPONENT)] < arb('-1.7209')
        one = exponents.index(Fraction(1))
        assert maxima[one].start == 2 and maxima[one].stop == 3
        assert after_two[one].start == 3 and after_two[one].stop == 13
        assert counts == {-1: 1920504, 2: 959887}
        assert arb("0.0001033744756660957411") < centered_endpoint < arb("0.0001033744756660957413")


def low_zero_bound():
    """Consume the bracket certificate from check_level23_zero_height.py."""
    path = Path(__file__).resolve().parents[1] / "output" / "level23_zeros_4096.json"
    record = json.loads(path.read_text())
    brackets = record["bracket_numerators"]
    assert (record["grid_denominator"], record["height"], record["positive_zeros"]) == (64, 4096, 9188)
    assert len(brackets) == arb(record["count_interval"]).unique_fmpz() == 9188
    reciprocal_sum = arb(0)
    lower_mass = arb(0)
    previous = 0
    for lo, hi in brackets:
        assert 0 < lo < hi <= 64*4096 and previous <= lo
        previous = hi
        reciprocal_sum += arb(128)/lo  # 2/gamma <= 2*64/lo
        lower_mass += arb(8192)/(1024+hi*hi)  # lower bound for 2/(1/4+gamma^2)
    assert reciprocal_sum < arb("20.27")
    print("Upper bound for the two-sided low-zero sum of 1/|gamma|:", reciprocal_sum)
    mass = fricke_ratio()
    # For |gamma|>4096 the reciprocal-product estimate costs at most this
    # factor relative to the remaining Fricke mass. Include it before rounding.
    high_mass = (1+arb(1)/4096**2)*(mass-lower_mass)
    assert mass < arb(".34") and high_mass < arb(".002029")
    print("Upper bound for the corrected high-zero mass:", high_mass)
    # Scale the cosh(3L/8)-1 estimate for the remaining zeros. For u>=0,
    # exp(-u)(cosh(u)-1)=(1-exp(-u))^2/2 <= 1/2. The other terms decrease.
    log_x0 = arb(DEFAULT_LIMIT).log()
    q_bound = (arb(".34")*(-3*log_x0/8).exp() + arb(".002029")/2
               + (log_x0+3)*(-7*log_x0/8).exp())
    assert q_bound < arb(".00137")
    print("Upper bound for |Q(x)|/x^(7/8), x>=10^8:", q_bound)


def kernel_bound(q, h):
    # The two branches agree at h and are increasing throughout q>=0.
    if q <= h:
        return (arb(".408") + (h+arb(".5"))/2) * (2*(q-h)).exp()
    if q >= h:
        return arb(".408") + (q*q-h*h+q+arb(".5"))/2
    raise ArithmeticError("Panel endpoint unresolved at the change of kernel formula")


def check_tail():
    """Certify the real-variable envelope, including the unbounded last panel."""
    low_zero_bound()
    d, c, h = arb(1)/10, arb(22)/100, arb(4096).log()
    c_log = c.log()
    constant = (c/8).log()-arb(23).log()
    decay = arb(2)/5
    assert constant < 0 and arb(18) < arb(DEFAULT_LIMIT).log()
    maximum = arb(0)
    maximal_panel = None
    for j in range(18*20, 300*20):
        left, right = arb(j)/20, arb(j+1)/20
        eta = c*(-d*left).exp()
        q_right = d*right-c_log
        # eta and the standalone exponential factors decrease. K increases.
        spectral = ((2*eta-left/40).exp() * (1+(-3*left/4).exp())
                    * kernel_bound(q_right, h)/arb("3.10"))
        # The denominator increases since constant<0 and -2*eta increases.
        denominator = arb(".9") + (constant-2*eta)/left
        assert denominator > 0
        edge = (3*c*(2*eta).exp()*(1+2*eta/left)*(arb(1)/3+arb(1)/256)
                / denominator)
        # (L+2) exp(-.4 L) decreases for L>=18, as does exp(eta).
        small = (arb("20.27")*(2*eta).exp()+arb("4.1")*eta.exp()*(left+2)+3)*(-decay*left).exp()
        total = spectral+edge+small
        if total > maximum:
            maximum = total
            maximal_panel = j
        elif not total < maximum:
            maximum = maximum.max(total)
            maximal_panel = None
    # For L>=300, q>=31. The derivative of exp(-L/40)K(q)
    # is negative when K(q)-4*K'(q)>0. This polynomial has derivative q-7/2.
    q0 = arb(31)
    assert 300*d-c_log > q0 > h
    assert kernel_bound(q0,h) > 4*(q0+arb(".5"))
    assert q0 > arb(7)/2
    # All other factors above are decreasing on this last interval.
    assert maximal_panel is not None and maximum < arb("1.318")
    print(f"Continuous tail majorant through infinity: {maximum},"
          f" largest panel bound on [{maximal_panel}/20,{maximal_panel+1}/20].")
    log_x0 = arb(DEFAULT_LIMIT).log()
    integrated = (d*arb(".00137")*(-log_x0/40).exp()*(2+arb(".9")*40)
                  + d*arb("4.1")*(-decay*log_x0).exp()
                  *((log_x0+1)/decay+1/decay**2))
    assert integrated < arb(".019")
    print("Integrated lower-error bound at x0=10^8:", integrated)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--limit", type=int, default=DEFAULT_LIMIT)
    parser.add_argument("--also", action="append", default=[], type=Fraction, metavar="S",
                        help="also scan this rational exponent, e.g. --also 11/12 --also 9/10")
    parser.add_argument('--tail-only', action='store_true', help='verify the continuous numerical tail separately')
    args = parser.parse_args()
    if args.limit < 2:
        parser.error("--limit must be at least 2")
    ctx.prec = 160
    ctx.cap = 2
    check_tail()
    if args.tail_only:
        return
    centering = centering_constant(DEFAULT_CENTER_CUTOFF)
    assert arb("1.3532184675813002054119") < centering < arb("1.3532184675813002054121")
    ctx.prec = 112
    exponents = list(dict.fromkeys([Fraction(1, 2), DEFAULT_EXPONENT, Fraction(1), *args.also]))
    check(args.limit, exponents, centering)


if __name__ == "__main__":
    main()
