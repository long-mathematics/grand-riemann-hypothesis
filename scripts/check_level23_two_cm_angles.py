"""Certify simultaneous separation of the two CM angles, using only integers."""

from fractions import Fraction
from itertools import combinations
from math import isqrt

from check_level23_harmonic_prime_trace import primes


def representatives(p):
    # In Q(sqrt(-23)), alpha=(x+y*sqrt(-23))/2 and N(alpha)=2p.
    alpha = []
    for y in range(1, isqrt(8*p//23) + 1, 2):
        square = 8*p-23*y*y
        x = isqrt(square)
        if x*x == square and x % 2 == 1:
            alpha.append((x, y))
    # In Z[i], choose the positive representative with a>b; its unit and
    # conjugate orbit contains every representation of p as a sum of squares.
    beta = []
    for b in range(1, isqrt(p//2) + 1):
        a = isqrt(p-b*b)
        if a*a + b*b == p:
            beta.append((a, b))
    assert len(alpha) == len(beta) == 1, (p, alpha, beta)
    return p, alpha[0], beta[0]


def closest_determinants(first, second):
    """Minimize the two squared chord lengths for this unordered prime pair."""
    p, (x, y), (a, b) = first
    q, (X, Y), (A, B) = second
    N = p*q
    # The squared distance is unchanged by common conjugation and common
    # units. Fix the first representatives and vary the entire relative orbit.
    real_pairs = []
    for sign in (-1, 1):
        two_u = x*X + 23*y*sign*Y
        two_v = y*X - x*sign*Y
        assert two_u % 2 == two_v % 2 == 0
        u, v = two_u//2, two_v//2
        assert u*u + 23*v*v == 16*N
        real_pairs.append((23*v*v, u, v))
    gaussian_pairs = []
    for a0, b0 in ((A, B), (B, A)):
        for sa in (-1, 1):
            for sb in (-1, 1):
                c, d = sa*a0, sb*b0
                r, s = a*c + b*d, b*c-a*d
                assert r*r + s*s == N
                gaussian_pairs.append((16*s*s, r, s))
    for real_square, u, _ in real_pairs:
        for gaussian_square, r, _ in gaussian_pairs:
            m = max(real_square, gaussian_square)
            assert u*u != 16*r*r
            assert m >= abs(u) + 4*abs(r)
            assert (m+1)**2 >= 64*N  # the stronger chord bound from the integer separation
            assert m*m + 4*m >= 64*N
            assert m*m >= 16*N
    # The fields permit independent choices, so the best joint distance
    # is the maximum of the two separately minimized distances.
    return min(real_pairs), min(gaussian_pairs)


def main():
    limit = 10_000
    sample = []
    for p in primes(limit):
        if p % 4 != 1 or p == 23:
            continue
        if all((t*t*t-t-1) % p != 0 for t in range(p)):
            sample.append(representatives(p))

    closest = {}
    pairs = 0
    for first, second in combinations(sample, 2):
        p, q = first[0], second[0]
        (real_square, u, v), (gaussian_square, r, s) = closest_determinants(first, second)
        for field, numerator in (("joint", max(real_square, gaussian_square)),
                                 ("discriminant -23", real_square),
                                 ("Gaussian", gaussian_square)):
            # This is the fourth power of (pq)^(1/4) times the chord length.
            score = Fraction(numerator*numerator, 16*p*q)
            data = (score, p, q, u, v, r, s)
            if field not in closest or data < closest[field]:
                closest[field] = data
        pairs += 1

    assert closest["joint"][0] >= 1
    assert all(closest[field][0] < 1 for field in ("discriminant -23", "Gaussian"))
    print(f"{len(sample)} eligible primes through {limit}; {pairs} unordered pairs.")
    print(f"Checked {16*pairs} relative orientation pairs (including Gaussian units).")
    for field, (score, p, q, u, v, r, s) in closest.items():
        print(f"{field}: p={p}, q={q}, scaled distance^4={score}; "
              f"(u,v)=({u},{v}), (r,s)=({r},{s}).")


if __name__ == "__main__":
    main()
