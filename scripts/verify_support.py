# /// script
# requires-python = ">=3.10"
# dependencies = ["python-flint==0.9.0"]
# ///
"""Check the folded Weil bound through log(5)/2. Run: uv run verify_support.py"""
from math import gcd, isqrt

from flint import arb, ctx

ctx.prec = 160
L = arb(5).log() / 2
T = arb(1).asinh()
CELLS = 1024


def squarefree(n):
    return all(n % (p * p) for p in range(2, isqrt(n) + 1))


def fundamental(D):
    if -D % 4 == 1:
        return squarefree(D)
    return D % 4 == 0 and (-D // 4) % 4 in (2, 3) and squarefree(D // 4)


def class_number(D):
    count = 0
    for a in range(1, isqrt(D // 3) + 1):
        for b in range(-a, a + 1):
            c, remainder = divmod(b*b + D, 4*a)
            if remainder or c < a or gcd(a, gcd(b, c)) != 1:
                continue
            if b < 0 and (a == abs(b) or a == c):
                continue
            count += 1
    return count


def tail(r):
    return -2 * (r / 4).tanh().log()


def negative_mass(r):
    if r < T:
        return arb(0)
    if r > T:
        return 4 * ((r/2).sinh() - (T/2).sinh()) + tail(r) - tail(T)
    raise ArithmeticError("Cannot resolve the kernel sign at this endpoint")


def verify_row(D, coefficients, c, threshold):
    scalar = 2*arb(D).log() - 4*arb.const_euler() - 12*arb(2).log() - 4*arb.pi().log()
    shifts = []
    for (n, p), coefficient in zip([(2, 2), (3, 3), (4, 2)], coefficients, strict=True):
        weight = coefficient * arb(p).log() / arb(n).sqrt()
        for sign in (1, -1):
            shifts.append((sign, sign*arb(n).log(), weight))

    limit = arb(threshold) / 1000
    for j in range(CELLS):
        left, right = j*L/CELLS, (j+1)*L/CELLS
        # tail is decreasing, negative_mass increasing, and u is nonnegative.
        lower = (scalar + tail(L-left) + tail(L+right)
                 + 8*(L/2).sinh()*(left/2).cosh()
                 - 2*(negative_mass(L-left) + negative_mass(L+right)))
        for sign, shift, weight in shifts:
            # Omit a shift only if its translated cell is provably outside.
            if left + shift >= L or right + shift <= -L:
                continue
            endpoint = left if sign > 0 else right
            largest_ratio = (-c * shift * (2*endpoint + shift)).exp()
            lower -= weight * largest_ratio
        if not lower > limit:
            raise ArithmeticError(f"Uncertified row D={D}, cell {j}: {lower}")
    print(f"D >= {D:3}, b <= {coefficients}, c={c}: every cell exceeds {threshold}/1000")


def main():
    small = {D: class_number(D) for D in range(3, 195) if fundamental(D)}
    expected = {23: 3, 31: 3, 59: 3, 83: 3, 87: 6, 104: 6,
                107: 3, 116: 6, 139: 3, 152: 6}
    if {D: h for D, h in small.items() if h % 3 == 0} != expected:
        raise ArithmeticError("Unexpected class-number enumeration")
    print("Verified the reduced-form enumeration below 195.")
    # The coefficient case distinctions are proved in the accompanying note.
    verify_row(23, (1, 1, 1), 1, 205)
    verify_row(59, (0, 2, 4), 0, 1000)
    verify_row(83, (2, 2, 4), 0, 700)
    verify_row(195, (4, 4, 4), 0, 220)


if __name__ == "__main__":
    main()
