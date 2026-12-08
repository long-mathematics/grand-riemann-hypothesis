#!/usr/bin/env -S uv run --script
# /// script
# requires-python = ">=3.10"
# dependencies = ["python-flint==0.9.0"]
# ///
"""Bound the strip defect using the certified conductor-108 zero brackets."""

import hashlib
import json
from itertools import accumulate
from pathlib import Path

from flint import arb, ctx


def main() -> None:
    ctx.prec = 160
    certificate = Path(__file__).resolve().parents[1] / "output/two_cubic_zeros_8192.json"
    records = json.loads(certificate.read_text())
    record, = (item for item in records if item["conductor"] == 108)
    height = record["height"]
    grid = record["grid_denominator"]
    brackets = list(accumulate(record["bracket_lower_deltas"]))
    assert (height, grid, record["positive_zeros"], len(brackets)) == (8192, 64, 22201, 22201)
    assert 0 < brackets[0] and brackets[-1] + 1 <= height * grid
    assert all(b > a for a, b in zip(brackets, brackets[1:]))
    digest = hashlib.sha256(b"".join(b.to_bytes(4, "little") for b in brackets)).hexdigest()
    assert digest == record["brackets_sha256"] == "4ac93c000c960b179652846df7ac88df638b600f3f9bef9963dd32a7f86eb8cf"

    sigma = 300
    center_distance = sigma - arb(1) / 2
    log_two = arb(2).log()
    # Bound 2*sum(log n / n^sigma) by its first term and the integral from 2.
    euler_bound = 2 * (log_two / 2**sigma + arb(2)**(1 - sigma) *
                       (log_two / (sigma - 1) + arb(1) / (sigma - 1)**2))
    q = 3 * arb(3).sqrt() / arb.pi()
    residual_bound = q.log() + arb(sigma).digamma() + euler_bound
    for lower in brackets:
        upper_ordinate = arb(lower + 1) / grid
        residual_bound -= 2 * center_distance / (center_distance**2 + upper_ordinate**2)
    assert residual_bound < arb("0.244716")
    reciprocal_square_bound = residual_bound * (1 + (arb(sigma) / height)**2) / (sigma - 1)
    assert reciprocal_square_bound < arb("0.000820")

    k = 2 * arb.pi()
    # Use exactly the rounded bound appearing in the note.
    log10_bound = ((4 * k * height**2 * arb("0.000820")).log() - k * height) / arb(10).log()
    assert log10_bound < -22347
    print(f"Certified positive zero brackets: {len(brackets)} through height {height}")
    print(f"Upper bound for the Hadamard residual: {residual_bound.str(14)}")
    print(f"Upper bound for the high reciprocal-square sum: {reciprocal_square_bound.str(14)}")
    print(f"Base-ten logarithm of the strip defect upper bound: {log10_bound.str(14)}")


if __name__ == "__main__":
    main()
