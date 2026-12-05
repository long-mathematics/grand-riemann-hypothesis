"""Verify the elementary bounds in the two Masullo trace comparisons."""
from fractions import Fraction


def main():
    # sqrt(pi) < 9/5. The first 128 tilted boxes have radius 1/512.
    numerator = 512**5 * (Fraction(27, 40*1024) + Fraction(7, 8)**128/123)
    denominator = Fraction(4*45**3, 13*3)
    assert numerator / denominator < 2621440
    assert Fraction(2048, 2048**2 - 2621440 - Fraction(1, 4)) < Fraction(1, 700)
    for height, positive_bits, strip_bits in [(2048, 330, 220), (8192, 850, 1020)]:
        widths = [Fraction(1, 512)]*128
        width = Fraction(1, 128)
        while (width*height)**2 > 2:
            widths.append(width)
            width /= 2
        tail = Fraction(11*height**6)
        for width in widths:
            tail *= min(1, 2/(width*height)**2)
        assert tail * 2**positive_bits < 1
        n = 3*height//32
        assert 2**strip_bits * 16*height**4 * 47**n < 125**n
        print(f"height {height}: positive defect < 2^-{positive_bits}, "
              f"translated strip discrepancy < 2^-{strip_bits}")


if __name__ == "__main__":
    main()
