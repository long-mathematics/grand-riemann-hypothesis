# /// script
# requires-python = ">=3.10"
# dependencies = ["python-flint==0.9.0"]
# ///
"""Certify the level-23 two-interval pairing on a continuum of cutoffs."""
import argparse
import json
from math import isqrt
from pathlib import Path

from flint import acb, acb_poly, arb, ctx

from check_critical_zero import coefficients, cutoff, scale
from check_level23_marked_transfer import prime_sieve, principal_primes


def fricke_ratio():
    """Return S0 = 2 Xi'(1)/Xi(1), including both truncation errors."""
    upper = 80
    c = scale
    poly = acb_poly(coefficients)

    def integrand(y, analytic, derivative):
        theta = poly((-c * y).exp())
        if derivative:
            return theta * (y - 1) * y.log(analytic=analytic) / y
        return theta * (y + 1) / y

    # Each of the two weights is at most 2y on [1,infinity).
    # With |a_n|<=n, the n>cutoff error follows by integrating 2ny exp(-cny).
    # For y>upper, sum_{n>=1} n exp(-cny) <= exp(-cy)/(1-exp(-c))^2.
    r = (-c).exp()
    coeff_tail = 4 * r**(cutoff + 1) / (c * (1 - r))
    y_tail = 2 * (upper / c + 1 / c**2) * r**upper / (1 - r)**2
    error = arb(0, (coeff_tail + y_tail).upper())
    values = []
    for derivative in (False, True):
        integral = acb.integral(lambda y, a: integrand(y, a, derivative),
                                1, upper, abs_tol=arb("1e-36"), rel_tol=arb("1e-36"))
        assert integral.imag.contains(0)
        values.append(integral.real + error)
    xi, dxi = values
    assert xi > 0 and dxi > 0
    ratio = 2 * dxi / xi
    assert arb("0.33943820461993149683934163729510") < ratio
    assert ratio < arb("0.33943820461993149683934163729511")
    return ratio


def residual_mass(ratio):
    path = Path(__file__).resolve().parents[1] / "output" / "level23_zeros_4096.json"
    data = json.loads(path.read_text())
    brackets = data["bracket_numerators"]
    assert (data["height"], data["grid_denominator"], len(brackets)) == (4096, 64, 9188)
    assert data["positive_zeros"] == len(brackets)
    lower, upper = arb(0), arb(0)
    previous = 0
    for left, right in brackets:
        assert previous <= left < right <= 4096 * 64
        previous = right
        # 2/(1/4+(endpoint/64)^2), decreasing for positive ordinates.
        lower += arb(8192) / (1024 + right**2)
        upper += arb(8192) / (1024 + left**2)
    assert ratio - upper > arb("0.00104084403205075918")
    assert ratio - lower < arb("0.002028763926349278")
    print("Low zero mass (bracket endpoints):", lower, upper)
    print("S0 minus low zero mass (endpoint bounds):", ratio-upper, ratio-lower)
    return ratio - lower


def prime_data(p, split):
    if p == 23:
        return 1, 0  # a one-dimensional unramified quotient on inertia invariants
    determinant = 1 if pow(p, 11, 23) == 1 else -1
    trace = 2 if split[p] else (-1 if determinant == 1 else 0)
    return trace, determinant


def prime_power_events(limit, extra=()):
    """Stream nonzero prime-power jumps and any additional evaluation points."""
    prime = prime_sieve(limit)
    split = principal_primes(limit, prime)
    powers = dict.fromkeys(extra, 0)
    for p in range(2, isqrt(limit) + 1):
        if prime[p]:
            trace, determinant = prime_data(p, split)
            last, current, n = 2, trace, p
            logp = arb(p).log()
            while n * p <= limit:
                last, current = current, trace * current - determinant * last
                n *= p
                if current:
                    powers[n] = current * logp
    for n in range(1, limit + 1):
        if prime[n]:
            trace, _ = prime_data(n, split)
            if trace:
                yield n, trace * arb(n).log()
                continue
        if n in powers:
            yield n, powers[n]


def entropy(x):
    """(x-1) log(x-1)-x log x, stable at both endpoints."""
    if x == 1:
        return arb(0)
    return (x - 1) * (-1 / x).log1p() - x.log()


def check_cutoffs(ratio, limit):
    """Certify that the exact minimum of 2F(x)/sqrt(x) is at x=23."""
    turn = 1024
    assert limit >= turn
    c = arb.const_euler() + scale.log()
    witness = arb(23)
    prime_part = sum(weight * (witness / n - 1) for n, weight in prime_power_events(23))
    direct = -191 * arb(2).log()/16 - 74 * arb(3).log()/9 - 10 * arb(13).log()/13
    assert (prime_part - direct).contains(0)
    witness_f = prime_part + c * (witness - 1) + entropy(witness)
    witness_f += ratio * (witness.sqrt() + 1)**2 / 2
    target = 2 * witness_f / witness.sqrt()
    assert arb("0.39567728982360868254684377323072") < target
    assert target < arb("0.39567728982360868254684377323073")
    print("Normalized pairing at X=23:", target)
    # G=F-target*sqrt(x)/2 has G''=1/[x(x-1)]-(S0-target/2)/(4*x^(3/2)).
    assert (ratio - target / 2) * (turn - 1) > 4 * arb(turn).sqrt()
    slope, intercept = arb(0), arb(0)
    events = prime_power_events(limit, {1, 22, 23, 24, turn, limit})
    previous = arb(1)
    checked = 0
    panels = 0
    smallest = None

    def affine(x):
        return (slope + c) * x - intercept - c

    def value(x):
        return affine(x) + entropy(x) + ratio * (x.sqrt() + 1)**2 / 2

    def check_early(a, b):
        nonlocal panels
        # On this knot interval P is affine. Entropy is decreasing, and
        # the S0 contribution is increasing. Taking exact endpoint bounds
        # also handles the log singularity in the derivative at x=1.
        if b == witness or a == witness:
            # G(witness)=0 by definition. The adjacent intervals have
            # strict monotonicity towards / away from this one minimum.
            derivative_coefficient = ratio / 2 - target / 4
            assert derivative_coefficient > 0
            constant = slope + c + ratio / 2
            if b == witness:
                assert constant + (-1 / b).log1p() + derivative_coefficient / a.sqrt() < 0
            else:
                assert constant + (-1 / a).log1p() + derivative_coefficient / b.sqrt() > 0
            panels += 1
            return
        base = affine(a).min(affine(b))
        lower = base + entropy(b) + ratio * (a.sqrt() + 1)**2 / 2
        if 2 * lower > target * b.sqrt():
            panels += 1
        else:
            assert b - a > arb(2)**-22, f"could not certify {a}, {b}"
            mid = (a + b) / 2
            check_early(a, mid)
            check_early(mid, b)

    for n, delta in events:
        x = arb(n)
        if n <= turn and n != 1:
            check_early(previous, x)
        if n >= turn and (n in (turn, limit) or delta > 0):
            normalized = 2 * value(x) / x.sqrt()
            assert normalized > target, f"failed at {n}: {normalized}"
            checked += 1
            if smallest is None or normalized < smallest[1]:
                smallest = (n, normalized)
            else:
                assert normalized > smallest[1], "tail-knot enclosures overlap"
        if delta:
            slope += delta / n
            intercept += delta
        previous = x
    if limit == 10**8:
        assert checked == 960754 and panels == 227
        assert smallest[0] == 133597
    print("Early certified panels:", panels)
    print("Concave-range endpoints and positive knots:", checked)
    print("Smallest evaluated tail-knot value (n, 2F/sqrt(n)):", smallest)
    print(f"Certified unique minimum on [1,{limit}] at X=23.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--limit", type=int, default=10**8)
    args = parser.parse_args()
    ctx.prec = 176
    ratio = fricke_ratio()
    print("S0:", ratio, flush=True)
    high = residual_mass(ratio)
    print("Upper bound for H0-S0:", high.upper(), flush=True)
    assert high < arb("0.002028764")
    check_cutoffs(ratio, args.limit)


if __name__ == "__main__":
    main()
