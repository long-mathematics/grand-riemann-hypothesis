# /// script
# requires-python = ">=3.10"
# dependencies = ["python-flint==0.9.0"]
# ///
"""Bound the two sides of the exact compact companion statistic on a finite range."""

import json
import sys
from fractions import Fraction
from math import factorial
from pathlib import Path
from flint import arb, ctx

ctx.prec = 128
if len(sys.argv) > 1:
    source = Path(sys.argv[1])
else:
    source = Path(__file__).resolve().parents[1] / "output/level23_zeros_2048.json"
record = json.loads(source.read_text())
height = record["height"]
scale = record["grid_denominator"]
brackets = record["bracket_numerators"]
assert (
    height == 2048 and scale == 64 and len(brackets) == record["positive_zeros"] == 4143
)
assert all(0 < l < r <= height * scale for l, r in brackets)
assert all(a[1] <= b[0] for a, b in zip(brackets, brackets[1:]))

q = arb(5) / 4
B = arb(2).log() / 2
h1 = B / q.zeta()
assert h1 > arb(1) / 16 and 2 * B < 1
widths = [h1 / arb(i) ** q for i in range(1, 57)]
low = arb(0)
for l, r in brackets:
    gamma = arb(arb(l + r) / (2 * scale), arb(r - l) / (2 * scale))
    prod = arb(1)
    for h in widths:
        u = gamma * h
        prod *= (u.sin() / u).abs_upper()
    low += 2 * prod
print("Low zeros:", low)
k = len(widths)
weight = (
    10 * (4 + height**2) * (B / 2).exp() * arb(factorial(k)) ** q / (height * h1) ** k
)
vmin = 52
trivial = ((B - vmin) / 2).exp() / (1 - (B - vmin).exp())
print("High-zero coefficient:", weight)
print("Trivial zeros:", trivial)
# Amplitudes F or F^(12) from Leibniz and the unit-log-window bumps.
amp = 5 * 16 * arb(64) ** 12 * arb(factorial(13)) ** q
# On |v|<=1 use 2*5^9 and crude mass 2; on |v|>1 use |v|^-3
# and crude total mass 2. Mellin measure divides by 2*pi.
E = 2 * arb(10) ** 43
assert amp * (8 * 5**9) < E
D = arb(10) ** 17
xmin = arb(vmin).exp()
full = E * (vmin + 1) * xmin ** (-arb(9) / 2)


def combined_error(t, halfwidth):
    peak = arb(t).exp()
    logs = arb(t + 2)
    high = weight * (arb(t) * halfwidth).exp()
    tapered = 2 * E * peak.sqrt() * (arb(2).sqrt() / D) ** 5 * logs**2
    changed_statistic = E * peak.sqrt() * D**-5 * logs**5
    return low + high + trivial + full + tapered + changed_statistic


classical = combined_error(95, arb("0.5"))
liu = combined_error(128, arb("0.373332637445906"))
print("Absolute bounds, classical / Liu:", classical, liu)
assert classical < arb("33.898") and liu < arb("33.968")
min_arg = xmin / (arb(1).exp() * D * (vmin + arb(2).log()) ** (arb(5) / 2))
assert min_arg > arb("6.99")
print("Smallest dilated argument:", min_arg)


# Enclose -Xi'(gamma1) = 2 integral_0^infty u Phi(u) sin(gamma1*u) du.
# On each cell interval evaluation covers every first-root and every u.
assert brackets[0] == [327, 328]
gamma1 = arb(arb(655) / 128, arb(1) / 128)
C = arb(23).sqrt() / (2 * arb.pi())
terms = 30
a = [0, 1] + [0] * (terms - 1)
for step in (1, 23):
    for degree in range(step, terms + 1, step):
        for n in range(terms, degree - 1, -1):
            a[n] -= a[n - degree]
ratio = (-1 / C).exp()
# Bound sum_{n>terms} n r^n for all 0 <= r <= ratio.
series_error = ratio ** (terms + 1) * (terms + 1 - terms * ratio) / (1 - ratio) ** 2
integral = arb(0)
subdivisions = 1024
end = 4
du = arb(1) / subdivisions
for i in range(end * subdivisions):
    u = arb((i + arb("0.5")) * du, du / 2)
    r = (-u.exp() / C).exp()
    eta_sum = arb(0)
    for coefficient in reversed(a[1:]):
        eta_sum = (eta_sum + coefficient) * r
    eta_sum += arb(0, series_error)
    integral += 2 * du * u * (u / 2).exp() * eta_sum * (gamma1 * u).sin()
# Phi(u) <= exp(u/2-exp(u)/C). For u=end+s, use exp(s) >= 1+s.
decay = arb(end).exp() / C - arb("0.5")
tail_integral = (
    2 * (arb(end) / 2 - arb(end).exp() / C).exp() * (end / decay + 1 / decay**2)
)
integral += arb(0, tail_integral)
assert integral.lower() > 0
# sinc factors: 1 - sinc(y) <= y^2/6 and sum h_j^2 <= h_1 B.
W_lower = 1 - gamma1.upper() ** 2 * B * h1 / 6
# Central value upper endpoint is proved in check_level23_cofactors.py.
lambda_upper = (C * arb.pi()).sqrt() * arb("0.17403632698793419")
amplitude = gamma1.lower() * W_lower * integral.lower() / lambda_upper
assert amplitude > arb("0.02283")
assert C / 2 * (arb.pi() / gamma1.lower()).exp() < arb("0.72")
print("Lower bound on the normalized first-zero amplitude:", amplitude)


# The inverse local Euler polynomial for the cubic representation is
# 1 - trace*u + determinant*u^2. These are the three Frobenius classes.
for trace, determinant in [(2, 1), (0, -1), (-1, 1)]:
    assert (determinant - trace**2, trace * determinant) == (-(1 + trace), trace)

small_primes = (2, 3, 5, 7, 11, 13)


def count_cubic_roots(prime):
    return sum((x**3 - x - 1) % prime == 0 for x in range(prime))


assert [count_cubic_roots(prime) for prime in small_primes] == [0, 0, 1, 1, 1, 0]
assert count_cubic_roots(23) == 2
hu = Fraction(7, 8)
liu_upper = Fraction("0.873332637445906")
assert (1 - Fraction(7, 16)) * hu - Fraction(1, 2) < -Fraction(1, 160)
assert Fraction(4, 7) * liu_upper - Fraction(1, 2) < -Fraction(1, 1200)
print("Verified the cubic Euler coefficients and the two longer-cutoff exponents.")


# Uniform Mellin estimate for all integers k >= 100. The nonconstant
# kth roots are largest at k=100 since log(k)/k decreases for k>e.
minimum_order = 100
ratio_bound = arb("2.05")
coefficient = 4 * B.exp() * 48**2 * ratio_bound ** (q * 2)
extra = (
    64 * (B / 2).exp() * 48**4 * ratio_bound ** (5 * q) * arb(minimum_order) ** (5 * q)
)
second_root = coefficient * extra ** (arb(1) / minimum_order)
# The low-frequency term after removing k^(5k/2) is at most
# (4 e^B)^k * 64 e^(B/2) k^2.
first_root = (
    4 * B.exp() * (64 * (B / 2).exp() * minimum_order**2) ** (arb(1) / minimum_order)
)
assert 2 * max(first_root, second_root) < 10**8
assert arb(10**8) * arb(2).sqrt() * arb(5) ** (q * 2) / D < arb(-10).exp()
assert 1 + D.log() + 2 * q * (95 + arb(2).log()).log() < arb(3) * 95 / 5
assert combined_error(95, arb(0)) < arb("33.6903359")
assert low + trivial + arb(-12 * 95).exp() + weight < arb("33.6903359")
assert weight < arb("4.879e-22")
print("Verified the all-center envelope and the conditional threshold 33.690336.")
