# /// script
# requires-python = ">=3.10"
# dependencies = ["python-flint==0.9.0"]
# ///
"""Certify the two compact-window obstructions using the level-23 zero brackets."""

import json
from fractions import Fraction
from pathlib import Path

from flint import arb, ctx


ZERO_FILE = Path(__file__).resolve().parents[1] / "output" / "level23_zeros_4096.json"


def get_ordinates():
    record = json.loads(ZERO_FILE.read_text())
    brackets = record["bracket_numerators"]
    assert record["grid_denominator"] == 64 and record["height"] == 4096
    assert len(brackets) == record["positive_zeros"] == 9188
    assert arb(record["count_interval"]).unique_fmpz() == len(brackets)
    assert all(0 < left < right <= 64 * 4096 for left, right in brackets)
    assert all(first[1] <= second[0] for first, second in zip(brackets, brackets[1:]))
    low = brackets[:4]
    assert low == [[327, 328], [458, 459], [568, 569], [658, 659]]
    leaves = [(-right, -left) for left, right in reversed(low)] + low
    for index, (left, right) in enumerate(leaves):
        for old_left, old_right in leaves[:index]:
            lo, hi = left - old_right, right - old_left
            assert 0 < lo <= hi < 64 * 4096
            assert all(hi < a or b < lo for a, b in brackets if a <= hi)
    return [arb(arb(a + b)/128, arb(b - a)/128) for a, b in low]


def certify(ordinates, width, coefficients, target):
    """Enclose the cosine polynomial on all panels of [0,width]."""
    count = 4096
    radius = arb(width.numerator)/(2*width.denominator*count)
    lower = None
    for j in range(count):
        position = arb((2*j + 1)*radius, radius)
        value = sum(c*(g*position).cos() for c, g in zip(coefficients, ordinates))
        lower = value.lower() if lower is None else lower.min(value.lower())
    norm = arb(sum(c*c for c in coefficients)).sqrt()
    gain = arb(2).sqrt()*lower/norm
    assert gain > arb(target)
    print(f"Half-width {width}, cosine lower bound {lower}, guaranteed gain {gain}.")


def main():
    ctx.prec = 100
    ordinates = get_ordinates()
    assert arb(2).log()/2 < arb(347)/1000
    certify(ordinates, Fraction(347, 1000), [92, -4, -35, -18], ".494")
    certify(ordinates, Fraction(12, 25), [70, -54, -30, 35], ".252")


if __name__ == "__main__":
    main()
