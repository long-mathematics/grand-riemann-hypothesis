# /// script
# requires-python = ">=3.10"
# dependencies = ["python-flint==0.9.0"]
# ///
"""Bound the squared-multiplicity spectrum in the window x/3 <= pq <= 3x."""
import json
from pathlib import Path

from flint import arb, ctx


def main():
    ctx.prec = 100
    source = Path(__file__).resolve().parents[1] / "output" / "level23_zeros_4096.json"
    data = json.loads(source.read_text())
    intervals = data["bracket_numerators"]
    assert (data["grid_denominator"], data["height"], data["positive_zeros"]) == (64, 4096, 9188)
    assert len(intervals) == arb(data["count_interval"]).unique_fmpz() == 9188
    widths = [arb(n) / 1000 for n in (614, 354, 106, 23)]
    assert sum(widths) < arb(3).log()

    low = arb(0)
    previous = 0
    for lo, hi in intervals:
        assert previous <= lo < hi <= 64 * 4096
        previous = hi
        gamma = arb(lo + hi, hi - lo) / 128
        value = arb(1)
        for width in widths:
            angle = width * gamma
            value *= angle.sin() / angle
        low += 2 * abs(value).upper()

    # On RH, the two-sided high-zero sum of m_gamma/gamma^2 is below
    # 0.002029 by the independent centered Hadamard / Fricke certificate.
    # Pairing signs before squaring contributes the factor 1/2.
    tail = arb("0.002029") ** 2 / 2
    for width in widths:
        tail /= width
    total = low + tail
    print("Certified contribution from |gamma| <= 4096:", low)
    print("Certified upper bound above 4096 on RH:", tail)
    print("Uniform spectral bound on RH:", total)
    print("Lower bound for the normalized main term on RH:", arb(1) / 4 - total)
    assert total < arb("0.209590")


if __name__ == "__main__":
    main()
