"""Check the shell classification and count signed embeddings at small ranks."""

from itertools import combinations, product
from math import comb, factorial, isqrt


def block_data(p):
    """Enumerate all binary blocks using only integrality and the Gram bound."""
    radius = isqrt(2 * p)
    blocks = []
    for a, b, c, d in product(range(-radius, radius + 1), repeat=4):
        gv = (4*a + c, a + 6*c)
        gw = (4*b + d, b + 6*d)
        # G^{-1}D^tG must be integral.
        if any(z % 23 for z in (6*gv[0]-gw[0], 6*gv[1]-gw[1],
                                4*gw[0]-gv[0], 4*gw[1]-gv[1])):
            continue
        gram = (a*gv[0] + c*gv[1], a*gw[0] + c*gw[1], b*gw[0] + d*gw[1])
        u, cross, w = gram
        if 4*p-u >= 0 and 6*p-w >= 0 and (4*p-u)*(6*p-w) >= (p-cross)**2:
            blocks.append(((a, c), (b, d), gram))
    return blocks


def covector(vector):
    result = []
    for a, b in zip(vector[::2], vector[1::2]):
        result.extend((4*a + b, a + 6*b))
    return tuple(result)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def column_pairs(p, m):
    """Assemble all column pairs with the right Gram, modulo simultaneous sign."""
    blocks = block_data(p)
    by_gram = {}
    for v, w, gram in blocks:
        by_gram.setdefault(gram, []).append((v, w))

    def assemble(v, w, gram, left):
        if left == 1:
            for last_v, last_w in by_gram.get(gram, ()):
                full_v = v + last_v
                if next(x for x in full_v if x) > 0:
                    yield full_v, w + last_w
            return
        for a, b, (u, cross, y) in blocks:
            gu, gc, gy = gram
            du, dc, dy = gu-u, gc-cross, gy-y
            if du >= 0 and dy >= 0 and du*dy >= dc*dc:
                yield from assemble(v+a, w+b, (du, dc, dy), left-1)

    return list(assemble((), (), (4*p, p, 6*p), m))


def determinant(columns):
    """Fraction-free elimination; taking a transpose leaves the sign unchanged."""
    a = [list(v) for v in columns]
    n = len(a)
    sign, previous = 1, 1
    for k in range(n - 1):
        if not a[k][k]:
            pivot = next((j for j in range(k+1, n) if a[j][k]), None)
            if pivot is None:
                return 0
            a[k], a[pivot] = a[pivot], a[k]
            sign = -sign
        for i in range(k+1, n):
            for j in range(k+1, n):
                value = a[k][k]*a[i][j] - a[i][k]*a[k][j]
                assert value % previous == 0
                a[i][j] = value // previous
        previous = a[k][k]
    return sign * a[-1][-1]


def images(p, m):
    """Count orthogonal sets of m column pairs, without using the component theorem."""
    pairs = column_pairs(p, m)
    adjacencies = [0] * len(pairs)
    for i, (v, w) in enumerate(pairs):
        gv, gw = covector(v), covector(w)
        for j in range(i):
            a, b = pairs[j]
            if not (dot(gv, a) or dot(gv, b) or dot(gw, a) or dot(gw, b)):
                adjacencies[i] |= 1 << j

    totals = [0, 0]

    def extend(chosen, candidates):
        if len(chosen) == m:
            det = determinant([v for index in chosen for v in pairs[index]])
            assert abs(det) == p**m
            totals[det < 0] += 1
            return
        while candidates.bit_count() >= m-len(chosen):
            index = candidates.bit_length()-1
            candidates ^= 1 << index
            extend(chosen + (index,), candidates & adjacencies[index])

    extend((), (1 << len(pairs))-1)
    return tuple(totals)


def coefficient(p, m):
    # Choose the connected component containing the first labeled vertex.
    weights = {1: 1, 2: 1} if p == 2 else {1: 1, 2: 2, 4: 8}
    counts = [1]
    for n in range(1, m+1):
        counts.append(sum(comb(n-1, size-1)*weight*counts[n-size]
                          for size, weight in weights.items() if size <= n))
    return counts[m]


def main():
    identity = (1, 0, 0, 1)
    b = (1, -1, -1, -1)
    c = (1, 2, 1, -1)
    for p, generators in ((2, [identity, b]), (3, [identity, b, c])):
        expected = {(0, 0, 0, 0)}
        for generator in generators:
            expected.update(tuple(sign*x for x in generator) for sign in (-1, 1))
        actual = {(v[0], w[0], v[1], w[1]) for v, w, _ in block_data(p)}
        assert actual == expected
        for m in range(1, 7):
            answer = coefficient(p, m)
            assert images(p, m) == ((0, answer) if m % 2 else (answer, 0))
        print(f"p={p}: complete block list and signed image counts checked through m=6.")
    # Count the admissible signings of one fixed 4-by-4 zero placement.
    rows = [[tuple(0 if j == i else signs[j-(j>i)] for j in range(4))
             for signs in product((-1, 1), repeat=3)] for i in range(4)]
    signs = sum(all(dot(mat[i], mat[j]) == 0 for i, j in combinations(range(4), 2))
                for mat in product(*rows))
    assert signs == 128 and factorial(4)*signs == 3072
    assert all((x**3-x-1) % 13 for x in range(13))
    assert sum((x**3-x-1) % 59 == 0 for x in range(59)) == 3
    frames = {
        13: [(0,2,-1,-1,-2,0), (3,0,-2,1,-1,2), (2,0,2,-2,1,0),
             (0,2,3,1,0,1), (1,1,-1,1,2,-2), (2,-1,1,1,-2,-2)],
        59: [(0,2,-2,-1,-2,-5), (-4,5,-3,4,4,-2), (1,-2,1,5,-3,-1),
             (-8,-2,2,0,-2,-1), (1,0,6,-1,4,-3), (-1,5,6,-1,-4,2)],
    }
    opposite = {13: ((1,-3),(-4,-1)), 59: ((5,4),(-6,7))}
    for p, frame in frames.items():
        assert opposite[p] in column_pairs(p, 1)
        assert determinant(opposite[p]) == (-13 if p == 13 else 59)
        assert determinant(frame) == (p**3 if p == 13 else -p**3)
        gram = ((4, 1), (1, 6))
        for i in range(6):
            for j in range(6):
                expected = p*gram[i%2][j%2] if i//2 == j//2 else 0
                assert dot(covector(frame[i]), frame[j]) == expected
    for m in range(120):
        a = coefficient(2, m)
        k, r = divmod(m, 4)
        assert (a & -a).bit_length()-1 == k + (0, 0, 1, 2)[r]
        a = coefficient(3, m)
        assert (a % 3 == 0) == (m % 9 in (2, 4)) and a % 9 != 0
    assert [coefficient(3, m) % 9 for m in range(27, 31)] == [1, 1, 3, 7]
    assert [coefficient(3, m) % 9 for m in [2, 11, 20, 4, 13, 22]] == [3, 3, 3, 6, 6, 6]
    assert images(13, 3) == (48, 139)
    print("p=13, m=3: 48 positive images and 139 negative images.")


if __name__ == "__main__":
    main()
