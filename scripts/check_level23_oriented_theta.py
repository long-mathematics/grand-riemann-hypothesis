"""Enumerate signed integral Gram embeddings in the two- and four-dimensional lattices."""

from collections import Counter, defaultdict
from functools import cache
from itertools import combinations
from math import gcd, isqrt

from check_level23_primitive_parity import pentagonal_terms


LIMIT = 128
PRIME_LIMIT = 79


def block_norm(x, y):
    return 4*x*x + 2*x*y + 6*y*y


def covector(v):
    result = []
    for x, y in zip(v[::2], v[1::2]):
        result.extend((4*x + y, x + 6*y))
    return tuple(result)


def dot(v, w):
    return sum(a*b for a, b in zip(v, w))


def wedge(v, w):
    return tuple(v[i]*w[j] - v[j]*w[i] for i, j in combinations(range(4), 2))


def dual(w):
    # Standard orientation, coordinates 01,02,03,12,13,23.
    a, b, c, d, e, f = w
    return f, -e, d, c, -b, a


def plane_key(w):
    g = gcd(*w)
    first = next(a for a in w if a)
    orientation = 1 if first > 0 else -1
    return tuple(orientation*a//g for a in w), orientation


def eta_coefficients(limit):
    counts = [0] * (limit + 1)
    terms = pentagonal_terms(limit - 1, 1)
    for b, sign_b in pentagonal_terms(limit - 1, 23):
        for a, sign_a in terms:
            if 1 + a + b > limit:
                break
            counts[1 + a + b] += sign_a * sign_b
    return counts


# The least eigenvalue is 5-sqrt(2)>3, so a vector of squared length <=t
# has every coordinate of absolute value <=sqrt(t/3).
blocks = defaultdict(list)
radius = isqrt(6 * LIMIT // 3)
for x in range(-radius, radius + 1):
    for y in range(-radius, radius + 1):
        t = block_norm(x, y)
        if t <= 6 * LIMIT:
            blocks[t].append((x, y))


@cache
def shell(dimension, t):
    if dimension == 2:
        return blocks.get(t, ())
    assert dimension >= 4 and dimension % 2 == 0
    return [v + w for s in range(t + 1)
            for v in shell(dimension - 2, s) for w in blocks.get(t - s, ())]


@cache
def pairs(dimension, n):
    """Actual column pairs with Gram nG, obtained directly from the shells."""
    result = []
    for v in shell(dimension, 4*n):
        gv = covector(v)
        for w in shell(dimension, 6*n):
            if dot(gv, w) == n:
                result.append((v, w))
    return result


def brute_embeddings(n, m):
    """Check cross orthogonality for every pair of pairs; compute each determinant."""
    counts = Counter()
    for v, w in pairs(4, n):
        gv, gw = covector(v), covector(w)
        first = wedge(v, w)
        for x, y in pairs(4, m):
            if dot(gv, x) or dot(gv, y) or dot(gw, x) or dot(gw, y):
                continue
            determinant = dot(first, dual(wedge(x, y)))
            assert abs(determinant) == n*m
            counts[1 if determinant > 0 else -1] += 1
    return counts


def embeddings_by_plane(n, m):
    """Group enumerated frames by their primitive oriented Plücker coordinates."""
    groups = defaultdict(Counter)
    for x, y in pairs(4, m):
        key, sign = plane_key(wedge(x, y))
        groups[key][sign] += 1
    answer = Counter()
    for v, w in pairs(4, n):
        # The common kernel of covectors Gv and Gw has Plücker coordinates
        # given by the dual of their wedge. Unoriented keys match exactly
        # when all four cross Gram entries vanish.
        key, _ = plane_key(dual(wedge(covector(v), covector(w))))
        if key not in groups:
            continue
        det_with_key = dot(wedge(v, w), dual(key))
        assert det_with_key
        orientation = 1 if det_with_key > 0 else -1
        for sign, size in groups[key].items():
            answer[orientation * sign] += size
    return answer


def determinant(rows):
    """Integer fraction-free elimination with row pivoting."""
    matrix = [list(row) for row in rows]
    sign = previous = 1
    for k in range(len(matrix) - 1):
        pivot = next(j for j in range(k, len(matrix)) if matrix[j][k])
        if pivot != k:
            matrix[k], matrix[pivot] = matrix[pivot], matrix[k]
            sign = -sign
        current = matrix[k][k]
        for i in range(k + 1, len(matrix)):
            for j in range(k + 1, len(matrix)):
                numerator = current * matrix[i][j] - matrix[i][k] * matrix[k][j]
                matrix[i][j], remainder = divmod(numerator, previous)
                assert remainder == 0
        previous = current
    return sign * matrix[-1][-1]


def orthogonal_cliques(m, n):
    """Enumerate normalized full frames from actual compatible column pairs.

    Normalize the simultaneous negation of each source column pair and order
    distinct pairs by their indices. These operations preserve determinant sign
    and remove exactly the factor 2^m*m! in the unnormalized count.
    """
    frames = [(v, w) for v, w in pairs(2*m, n) if next(x for x in v if x) > 0]
    neighbors = []
    for idx, (v, w) in enumerate(frames):
        gv, gw = covector(v), covector(w)
        forward = set()
        for j in range(idx + 1, len(frames)):
            x, y = frames[j]
            if not (dot(gv, x) or dot(gv, y) or dot(gw, x) or dot(gw, y)):
                forward.add(j)
        neighbors.append(forward)
    counts = Counter()

    def visit(chosen, remaining):
        if len(chosen) == m:
            det = determinant([vector for j in chosen for vector in frames[j]])
            assert abs(det) == n**m
            counts[1 if det > 0 else -1] += 1
        elif len(remaining) >= m - len(chosen):
            for j in remaining:
                visit(chosen + (j,), remaining & neighbors[j])

    visit((), set(range(len(frames))))
    return counts


def main():
    eta = eta_coefficients(LIMIT)
    for n in range(1, LIMIT + 1):
        counts = Counter()
        for (a, b), (c, d) in pairs(2, n):
            det = a*d - b*c
            assert abs(det) == n
            if det > 0:
                assert b % 2 == 0 and (2*c, 2*d) == (-3*b, 2*a + b)
            else:
                assert (a + b) % 2 == 0 and (2*c, d) == (a + 3*b, -a)
            counts[1 if det > 0 else -1] += 1

        # Independent comparison by first columns alone.
        assert counts[1] == sum(b % 2 == 0 for a, b in shell(2, 4*n))
        assert counts[-1] == sum((a + b) % 2 == 0 for a, b in shell(2, 4*n))
        assert counts[1] - counts[-1] == 2 * eta[n]

        # Genus four, diag(nG,G): direct four-column enumeration.
        four = brute_embeddings(n, 1)
        assert four == embeddings_by_plane(n, 1)
        assert four[1] - four[-1] == 8 * eta[n]

    print(f"Genus two and genus four diag(nG,G) checked through n={LIMIT}.")
    # When n is odd, the signed count of sublattice images in rank four is
    # congruent to a_n mod 2. Include both unramified and ramified composites.
    examples = {3: (24, 0), 9: (96, 16), 13: (120, 0), 15: (160, 64),
                25: (232, 64), 29: (168, 0), 39: (504, 96), 69: (24, 0)}
    for n in range(1, LIMIT + 1, 2):
        counts = embeddings_by_plane(n, n)
        if n <= 25:
            assert counts == brute_embeddings(n, n)
        signed_frames = counts[1] - counts[-1]
        assert signed_frames % 8 == 0 and (signed_frames // 8 - eta[n]) % 2 == 0
        if n in examples:
            assert (counts[1], counts[-1]) == examples[n]
    print(f"Double-scaled parity checked for every odd n through {LIMIT-1}.")
    # Higher-rank direct checks also test the first nontrivial mod-4 lifts.
    for n, last_m in ((3, 4), (5, 3), (9, 3)):
        b = {1: eta[n]}
        for m in range(2, last_m + 1):
            normalized = orthogonal_cliques(m, n)
            b[m] = normalized[1] - normalized[-1]
            if m == 2:
                raw = embeddings_by_plane(n, n)
                assert (raw[1], raw[-1]) == (8 * normalized[1], 8 * normalized[-1])
            assert (b[m] - eta[n]**m) % max(2, m & -m) == 0
            assert (b[m] - eta[n] * b[m-1]) % (2 * ((m-1) & -(m-1))) == 0
            print(f"m={m}, n={n}: positive images={normalized[1]}, "
                  f"negative images={normalized[-1]}, signed b_m={b[m]}")
    # Independently enumerate N(u)+N(v) in the left and right orders. Both
    # binary norms dominate (x^2+y^2)/2, so the coordinate bound is exact.
    norm_limit = 178
    order_norms = [[0] * (norm_limit + 1) for _ in range(2)]
    extent = isqrt(2 * norm_limit)
    for x in range(-extent, extent + 1):
        for y in range(-extent, extent + 1):
            norms = x*x + x*y + 6*y*y, 2*x*x + x*y + 3*y*y
            for counts, t in zip(order_norms, norms):
                if t <= norm_limit:
                    counts[t] += 1

    # Independently compare the nonconstant terms of the weight-two form
    # to its Eisenstein term plus (13 f Theta_0 - 18 f^2)/11.
    principal, nonprincipal = order_norms
    sigma1 = [0] * (PRIME_LIMIT + 1)
    for d in range(1, PRIME_LIMIT + 1):
        for multiple in range(d, PRIME_LIMIT + 1, d):
            sigma1[multiple] += d
    for n in range(1, PRIME_LIMIT + 1):
        quat_times_four = sum(principal[t] * (principal[n-t] + 2*nonprincipal[n-t])
                              for t in range(n+1))
        u = sum(eta[t] * principal[n-t] for t in range(1, n+1))
        v = sum(eta[t] * eta[n-t] for t in range(1, n))
        eisenstein = 9 * (sigma1[n] - (23*sigma1[n//23] if n % 23 == 0 else 0))
        assert 11 * quat_times_four == 4 * (eisenstein + 13*u - 18*v)

    assert (2*179 - 9)**2 - 26**2*179 == 797
    exceptional = []
    for prime in range(2, norm_limit + 1):
        if any(prime % q == 0 for q in range(2, isqrt(prime) + 1)):
            continue
        total = sum(principal[t] * (principal[prime-t] + 2*nonprincipal[prime-t])
                    for t in range(prime+1))
        assert total % 4 == 0
        b_prime = total // 4 - int(prime == 23)
        assert b_prime > 0
        if b_prime % prime == 0:
            assert b_prime == prime
            exceptional.append(prime)
    assert exceptional == [2, 3, 71, 73]
    print("Primes below 179 dividing b_2(p):", exceptional)

    print("p, positive frames, negative frames, normalized det coefficient for diag(pG,pG)")
    for p in range(2, PRIME_LIMIT + 1):
        if any(p % q == 0 for q in range(2, isqrt(p) + 1)):
            continue
        four = embeddings_by_plane(p, p)
        if p <= 23:
            assert four == brute_embeddings(p, p)
        right = sum(principal[t] * principal[p-t] for t in range(p+1))
        left = sum(principal[t] * nonprincipal[p-t] for t in range(p+1))
        assert right % 4 == left % 2 == 0
        two_families = right // 4 + left // 2
        assert four[-1] == 0 and four[1] == 8 * (two_families - int(p == 23))
        if p in (2, 23):
            assert (right, left) == (4, 2)
        if p != 23:
            assert (11*two_families - 9*(p+1))**2 <= 26**2*p
        assert four[1] > 0
        signed_det = p*p * (four[1] - four[-1])
        assert signed_det % 8 == 0
        print(p, four[1], four[-1], signed_det // 8)


if __name__ == "__main__":
    main()
