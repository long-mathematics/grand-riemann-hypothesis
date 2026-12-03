# /// script
# requires-python = ">=3.10"
# dependencies = ["python-flint==0.9.0"]
# ///
"""Certify the central value and low zero-free rectangle of the cubic twist."""

from check_critical_zero import coefficients, cutoff, scale
from flint import arb, ctx

ctx.prec = 256
rate = scale / 3
r = arb(2) / 3
product_loss = r**3 / (1 - r**3) ** 2 + r**69 / (1 - r**69) ** 2
low = (
    2
    * arb(2).log()
    * (2 * arb(2).log() / 3).cos()
    * (-2 * rate - product_loss).exp()
    / arb(3).sqrt()
)
phase_end = (3 * arb.pi() / 4).exp()
r_end = (-rate * phase_end).exp()
tail = (
    4
    * r_end
    / (arb(3).sqrt() * rate)
    * (r_end / (1 - r_end) + r_end**23 / (1 - r_end**23)).exp()
)
assert (-rate).exp() < r and low > arb("0.164") and tail < arb("0.054")
central = sum(
    2 * a * (0, 1, -1)[n % 3] * (rate * n).sqrt().erfc() / arb(n).sqrt()
    for n, a in enumerate(coefficients)
    if a
)
remainder = (
    2 * (-rate * (cutoff + 1)).exp() / ((arb.pi() * rate).sqrt() * (1 - (-rate).exp()))
)
central += arb(0, remainder)
assert arb("0.9571325096379145726377") < central < arb("0.9571325096379145726379")
print("Real part, lower contribution on [1,2]", low)
print("Absolute tail after exp(3 pi/4)", tail)
print("Twisted central L-value", central)
