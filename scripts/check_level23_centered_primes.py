# /// script
# requires-python = ">=3.10"
# dependencies = ["python-flint==0.9.0"]
# ///
"""Enclose the exact centering constant and the centered level-23 prime race."""

import argparse

from flint import acb, acb_poly, acb_series, arb, ctx

from check_critical_zero import coefficients, cutoff, scale
from check_level23_marked_transfer import prime_sieve, principal_primes
from check_level23_weil_intervals import fricke_ratio, prime_data


DEFAULT_LIMIT = 10**8
DEFAULT_CENTER_CUTOFF = 10**6


def logarithmic_derivative_at_two():
    """Evaluate A'/A(2) using the Fricke integral and bound both omitted tails."""
    upper = 80
    ratio = (-scale).exp()
    poly = acb_poly(coefficients)

    def integrand(y, analytic, derivative):
        weight = (y-y**-2)*y.log(analytic=analytic) if derivative else y+y**-2
        return poly((-scale*y).exp()) * weight

    # Both weights are <=2y^2 for real y>=1, and |a_n|<=n.
    tail = 2*(1/scale + 2/scale**2 + 2/scale**3)*ratio**(cutoff+1)/(1-ratio)
    tail += 2*ratio**upper*(upper**2/scale + 2*upper/scale**2 + 2/scale**3)/(1-ratio)**2
    values = []
    for derivative in (False, True):
        integral = acb.integral(lambda y, a: integrand(y, a, derivative), 1, upper,
                                abs_tol=arb("1e-34"), rel_tol=arb("1e-34"))
        assert integral.imag.contains(0)
        values.append(integral.real + arb(0, tail.upper()))
    assert values[0] > 0
    return values[1]/values[0] + scale.log() - arb(2).digamma()


def negative_logarithmic_derivative(s, quadratic=False):
    """Return -zeta'/zeta or -L'/L for the quadratic character of conductor 23."""
    variable = acb_series([s, 1], 2)
    if quadratic:
        series = sum((1 if pow(j, 11, 23) == 1 else -1) * variable.zeta(acb(j)/23)
                     for j in range(1, 23))
        series *= (-variable*arb(23).log()).exp()
    else:
        series = variable.zeta()
    answer = -series[1]/series[0]
    assert answer.imag.contains(0)
    return answer.real


def centering_constant(limit):
    """Treat every exponent divisible by 2 or 3 exactly; bound the coprime tail."""
    a1 = fricke_ratio()/2 + scale.log() + arb.const_euler()
    a2 = logarithmic_derivative_at_two()
    log23 = arb(23).log()

    def ramified(s):
        return log23/(23**s-1)

    # Remove the Euler factor at 23 from zeta and A. L(s,epsilon) has none.
    even = (negative_logarithmic_derivative(2) - ramified(2)
            - negative_logarithmic_derivative(2, quadratic=True) - a2 - ramified(2))
    triple = (negative_logarithmic_derivative(3) - ramified(3)
              + negative_logarithmic_derivative(3, quadratic=True))
    sixfold = 2*(negative_logarithmic_derivative(6) - ramified(6))
    prime = prime_sieve(limit)
    split = principal_primes(limit, prime)
    remainder = arb(0)
    for p in range(2, limit+1):
        if not prime[p] or p == 23:
            continue
        trace, _ = prime_data(p, split)
        if trace:
            u = arb(1)/p
            remainder += trace*arb(p).log()*u**5*(1+u**2)/(1-u**6)

    # 2*(1+t^-2)/(1-t^-6)<3 for t>=2. Bound the sum past limit by
    # 3 times the integral of the decreasing function log(t)/t^5.
    tail = 3*(arb(limit).log()/4 + arb(1)/16)/limit**4
    remainder += arb(0, tail.upper())
    correction = log23/22 + even + triple - sixfold + remainder
    result = a1 + correction
    print("A'/A(1):", a1)
    print("Prime-power correction:", correction)
    print("Centering constant:", result, flush=True)
    return result


class Minimum:
    """Enclosure of a minimum; a unique location is claimed only by disjoint bounds."""

    def __init__(self):
        self.value = None
        self.location = None

    def observe(self, location, value):
        if self.value is None or value < self.value:
            self.value, self.location = value, location
        elif not value > self.value:
            self.value, self.location = self.value.min(value), None


class PrimeRange:
    def __init__(self):
        self.count = 0
        self.minimum = Minimum()
        self.negative_maximum = Minimum()

    def observe(self, p, value):
        self.count += 1
        self.minimum.observe(p, value)
        self.negative_maximum.observe(p, -value)

    def display(self, endpoint):
        if self.count:
            print(f"Through {endpoint}, current band of {self.count} split primes;"
                  f" min {self.minimum.value} at {self.minimum.location};"
                  f" max {-self.negative_maximum.value} at {self.negative_maximum.location}.")


def check_range(limit, centering, verify_default):
    ctx.prec = 104
    prime = prime_sieve(limit)
    split = principal_primes(limit, prime)
    slope, intercept = +centering, arb(0)
    at_one = +centering
    band, whole = PrimeRange(), PrimeRange()
    endpoint = 100
    records = {}
    for n in range(2, limit+1):
        if prime[n] and n != 23:
            trace, _ = prime_data(n, split)
            if trace:
                if trace == 2:
                    value = (slope*n - intercept)/arb(n).sqrt()
                    band.observe(n, value)
                    whole.observe(n, value)
                weight = trace*arb(n).log()
                slope += weight/n
                intercept += weight
        if n == endpoint or n == limit:
            value = (slope*n - intercept)/arb(n).sqrt()
            records[n] = value
            print(f"G({n})/sqrt({n}):", value)
            band.display(n)
            band = PrimeRange()
            endpoint *= 10
    last_value = records.get(limit, at_one)
    smallest = whole.minimum
    largest = whole.negative_maximum
    if whole.count:
        print(f"All {whole.count} split primes: min {smallest.value} at {smallest.location};"
              f" max {-largest.value} at {largest.location}.")
    else:
        print("No completely split primes in this range.")
    positive = at_one > 0 and last_value > 0 and (not whole.count or smallest.value > 0)
    print(f"Strict positivity throughout [1,{limit}] certified by concavity:", positive)
    if verify_default:
        assert positive and whole.count == 959887
        assert smallest.location == 58100557 and largest.location == 59
        assert arb("1.947372155579624729") < smallest.value < arb("1.947372155579624731")
        assert arb("2.773459994132785630390") < -largest.value < arb("2.773459994132785630392")
        assert arb("2.0982606579779836216") < records[10**7] < arb("2.0982606579779836218")
        assert arb("2.226271061647762140") < records[10**8] < arb("2.226271061647762142")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--limit", type=int, default=DEFAULT_LIMIT, help="maximum race cutoff")
    parser.add_argument("--centering-cutoff", type=int, default=DEFAULT_CENTER_CUTOFF,
                        help="last prime in the absolutely convergent residual sum")
    args = parser.parse_args()
    if args.limit < 1 or args.centering_cutoff < 2:
        parser.error("--limit must be positive and --centering-cutoff at least 2")
    ctx.prec = 160
    ctx.cap = 2
    centering = centering_constant(args.centering_cutoff)
    if args.centering_cutoff == DEFAULT_CENTER_CUTOFF:
        assert arb("1.3532184675813002054119") < centering < arb("1.3532184675813002054121")
    check_range(args.limit, centering,
                args.limit == DEFAULT_LIMIT and args.centering_cutoff == DEFAULT_CENTER_CUTOFF)


if __name__ == "__main__":
    main()
