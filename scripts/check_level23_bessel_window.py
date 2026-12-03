# /// script
# requires-python = ">=3.10"
# dependencies = ["python-flint==0.9.0"]
# ///
"""Check the first-pair approximation to the conductor-23 Bessel prime sum."""

import json
from pathlib import Path

from flint import arb, ctx

from check_critical_zero import completed


ctx.prec = 352
root = Path(__file__).resolve().parents[1]
record = json.loads((root / "output/level23_zeros_4096.json").read_text())
height, scale = record["height"], record["grid_denominator"]
brackets = record["bracket_numerators"]
assert height == 4096 and scale == 64
assert len(brackets) == record["positive_zeros"] == 9188
assert all(0 < left < right <= height * scale for left, right in brackets)
assert all(a[1] <= b[0] for a, b in zip(brackets, brackets[1:]))

# Recertify the first ordinate using the eta-integral enclosure. The full
# height certificate guarantees this interval contains exactly one simple zero.
center = arb("5.115683328815117598553356420378127305401315256275722")
radius = arb(1) / 10**50
left, right = center - radius, center + radius
assert arb(brackets[0][0]) / scale < left < right < arb(brackets[0][1]) / scale
assert completed(left) > 0 and completed(right) < 0
gamma = left.union(right)
amplitude = 2 * (1 - gamma.cosh()).exp()
period = 2 * arb.pi() / gamma

# (1+y) exp(1-cosh y) decreases for y>=7 and dominates each zero's
# absolute contribution and first derivative after the first pair is removed.
def pair_bound(left_numerator):
    y = arb(left_numerator) / scale
    assert y >= 7 and (1 + y) * y.sinh() > 1
    return 2 * (1 + y) * (1 - y.cosh()).exp()


low = pair_bound(brackets[1][0]) + (len(brackets) - 2) * pair_bound(brackets[2][0])

# For unverified zeros use the centered-product sum of (4+gamma^2)^(-1)
# over both half-planes, bounded by 10 in the Gaussian index note. Compare
# in logarithms: the high-tail estimate involves a doubly exponential.
h = arb(height)
half = arb(1) / 2
assert half.cos() * h.sinh() > 3 / h
log_prefactor = (10 * (4 + h**2) * (1 + h)).log() + 1
log_tail = log_prefactor - half.cos() * h.cosh() + (h - 1).exp() / 2
assert log_tail < -900
# Under RH the same tail bound holds at every center, with no exp(u/2).
assert log_prefactor - h.cosh() < -900

# On Re z=-1 bound the residual integral for both the sum and derivative by
# the integral of e^(1/2) (20+4t)(1+t) e^(-t^2/4) / pi, t>=0.
assert arb(1).cos() > half
contour_constant = half.exp() * (28 * arb.pi().sqrt() + 48) / arb.pi()
assert contour_constant < 60
trivial_zero = (1 - half.cos() - 750).exp()
remainder = 60 * arb(-1500).exp()
error = low + arb(-900).exp() + trivial_zero + remainder
assert error < arb("1.752e-277")

# Clipping at zero is 1-Lipschitz, including at the zeros of the sinusoid.
tolerance = arb("1e-270")
positive_mean = amplitude / arb.pi() + arb(0, tolerance)
assert arb("1.1401757095689e-36") < positive_mean < arb("1.1401757095691e-36")

# Each complete radius-r neighborhood of a cosine zero contains one simple
# zero of B, while there are none outside all such neighborhoods.
r = arb("1e-235")
assert gamma * r < arb.pi() / 4
assert amplitude * (gamma * r).sin() > tolerance
assert amplitude * gamma * (gamma * r).cos() > tolerance
print("First ordinate:", gamma)
print("First-pair period:", period)
print("Both C1 error bounds <", error.upper())
print("Mean of the positive part on each full first-pair period:", positive_mean)
print("Radius about each reference crossing:", r)
