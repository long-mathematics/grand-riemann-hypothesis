"""Exact sign and factorization checks for the October operator calculation."""
from fractions import Fraction as F
from math import prod

from sympy import cancel, symbols


def main():
    # y = exp(t/2), so the jump kernel is rational in y.
    y = symbols("y", positive=True)
    w = y / (y**2 - y**-2)
    j = w - y - 1/y
    assert cancel(j + (y**6 - y**2 - 1)/(y*(y**4 - 1))) == 0
    assert cancel(w - 1/y - y**-5/(1-y**-4)) == 0
    for x, sign in [(F(5,4), 1), (F(13,10), 1), (F(4,3), -1), (F(2), -1)]:
        assert sign * (1 + x - x**3) > 0
        assert 3*x**2-1 > 0

    checks = 0
    for n in range(1,9):
        zeros = range(2,2+n)
        for a in (F(1,4), F(1,2), F(3,4)):
            ratios = [a*a/(t*t) for t in zeros]
            value = prod(1-u for u in ratios)
            assert 0 < value < 1 and 1 - value <= sum(ratios)
            # The real interval value bounds the quadratic zero sum by the
            # elementary product inequality prod(1/(1-u)) >= 1 + sum(u).
            assert sum(ratios) <= 1/value - 1
            checks += 1
    print(f"2 symbolic kernel identities, 4 rational signs and {checks} paired-zero products")


if __name__ == "__main__":
    main()
