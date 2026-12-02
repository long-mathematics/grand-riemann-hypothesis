# /// script
# requires-python = ">=3.10"
# dependencies = ["python-flint==0.9.0"]
# ///
"""Verify the numerical bounds for the Gaussian prime sum, index and heat trace."""

import json
from pathlib import Path

from flint import arb, ctx, fmpq

ctx.prec = 128
root = Path(__file__).resolve().parents[1]
record = json.loads((root / 'output/level23_zeros_2048.json').read_text())
height = record['height']
scale = record['grid_denominator']
brackets = record['bracket_numerators']
assert height == 2048 and scale == 64 and len(brackets) == record['positive_zeros'] == 4143
assert all(0 < left < right <= scale * height for left, right in brackets)
assert all(b[1] <= c[0] for b, c in zip(brackets, brackets[1:]))

# Bound the absolute contribution of both conjugates at every bracket.
low = sum(2 * (-(arb(left) / scale) ** 2).exp() for left, _ in brackets)
assert low < arb('9.20e-12')
height_sq = height**2
half = fmpq(1, 2)
slope = half / (height_sq - half**2)
assert slope == fmpq(2, 16777215)
fixed_tail = 10 * (height_sq + 4) * arb(half**2 - height_sq + 8388400 * half).exp()
moving_tail = 10 * (height_sq + 4) * arb(half**2 - height_sq).exp()
remainder = arb(fmpq(1, 4) - fmpq(3, 8) * 100).exp() + 20 * arb(1 - 50).exp()
assert low + fixed_tail + remainder < arb('1e-11')
assert low + moving_tail + remainder < arb('1e-11')
print('Certified low-zero contribution', low)
print('Upper bounds for the fixed- and moving-width tails', fixed_tail, moving_tail)

for width, last in [(half, 2896), (fmpq(373332637445906, 10**15), 3351)]:
    limit_squared = (height_sq - width**2) / width
    assert last**2 < limit_squared < (last + 1)**2
    print('Strip half-width and largest certified grid parameter', width, last)
assert 2896**2 * half + half**2 <= height_sq - 25

# The single bracket used for the large-time derivative bound.
left, right = 128018, 128019
assert [left, right] in brackets
lower = fmpq(left, scale)
upper = fmpq(right, scale)
time = fmpq(1, 100)
order = 40_000
assert fmpq(1, height_sq + 4) + order / (height_sq + half**2) < time
assert upper**2 < height_sq - half**2 and lower**2 < height_sq + half**2
log_ratio = (arb(10 * (height_sq + 4)).log()
             + order * arb((height_sq + half**2) / lower**2).log()
             - arb(time * (height_sq - half**2 - upper**2)))
assert log_ratio < arb('-27.53')
print('Log bound on the heat-trace tail relative to one bracket', log_ratio)

conductor_scale = arb(23).sqrt() / (2 * arb.pi())
small_time_floor = (conductor_scale.log() - arb.const_euler() / 2
                    - arb(12 * time).log() / 2 - arb('0.1'))
assert small_time_floor > arb('0.25')
assert 2 * (arb(5).zeta() - 1) < arb('0.1')
print('Uniform lower bound before restoring the heat-moment normalization', small_time_floor)

# Both constraints on the bilinear estimate are affine in nu.
for nu in (fmpq(-1, 19), fmpq(1, 10)):
    eta = (half + 2 * nu) / 7
    assert -half - 2 * nu + 5 * eta == -2 * eta
    assert -fmpq(1, 4) - nu + 3 * eta / 2 == -2 * eta
    assert -fmpq(1, 4) + nu - eta <= -2 * eta
    assert 3 * eta <= half and 2 * nu + eta <= half
assert fmpq(1, 7) + fmpq(5, 9) * fmpq(9, 14) == half
print('Checked the affine exponent constraints at both prime-range endpoints')
