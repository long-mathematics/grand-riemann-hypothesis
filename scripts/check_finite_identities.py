"""Exact finite checks supporting the dihedral folding research note.

These check finite identities, not RH or the analytic explicit formula.
Only the Python standard library is required.  Rational computations are
exact; truncated Euler-series checks supplement the rational-function
identities proved in the manuscript.
"""

from fractions import Fraction as F
from itertools import permutations
from math import gcd


def compose(p, q):
    return tuple(p[q[j]] for j in range(3))


def power(p, n):
    result = (0, 1, 2)
    for _ in range(n):
        result = compose(p, result)
    return result


def inverse(p):
    return tuple(p.index(j) for j in range(3))


def character(p):
    return sum(p[j] == j for j in range(3)) - 1


def sign(p):
    inversions = sum(p[i] > p[j] for i in range(3) for j in range(i + 1, 3))
    return (-1) ** inversions


def standard_matrix(p):
    # Basis e_0-e_2, e_1-e_2 of the sum-zero subspace of Q^3.
    return [[int(p[j] == i) - int(p[2] == i) for j in range(2)] for i in range(2)]


def multiply(a, b):
    return [[sum(a[i][k] * b[k][j] for k in range(len(b)))
             for j in range(len(b[0]))] for i in range(len(a))]


def transpose(a):
    return [list(row) for row in zip(*a)]


def trace(a):
    return sum(a[j][j] for j in range(len(a)))


def conjugation_matrix(p):
    a, ainv = standard_matrix(p), standard_matrix(inverse(p))
    columns = []
    for i in range(2):
        for j in range(2):
            unit = [[int((r, s) == (i, j)) for s in range(2)] for r in range(2)]
            image = multiply(multiply(a, unit), ainv)
            columns.append([image[r][s] for r in range(2) for s in range(2)])
    return transpose(columns)


group = list(permutations(range(3)))
metric = [[2, 1], [1, 2]]
for p in group:
    a = standard_matrix(p)
    assert multiply(multiply(transpose(a), metric), a) == metric
    for q in group:
        assert multiply(a, standard_matrix(q)) == standard_matrix(compose(p, q))
    assert trace(conjugation_matrix(p)) == character(p) ** 2
    assert character(p) ** 2 == 1 + sign(p) + character(p)
    for n in range(1, 9):
        an, bn = (4**n + 2) // 6, (4**n - 1) // 3
        assert 6 * an == 4**n + 2 and 3 * bn == 4**n - 1
        assert character(p) ** (2 * n) == an * (1 + sign(p)) + bn * character(p)

# At a ramified prime the inertia image is C2.  Invariants must be taken
# after forming End(V): their dimension is 2, not dim End(V^I)=1.
identity = (0, 1, 2)
reflection = (1, 0, 2)
u0, u1 = conjugation_matrix(identity), conjugation_matrix(reflection)
projection = [[F(u0[i][j] + u1[i][j], 2) for j in range(4)] for i in range(4)]
assert multiply(projection, projection) == projection
assert trace(projection) == 2
v0, v1 = standard_matrix(identity), standard_matrix(reflection)
v_projection = [[F(v0[i][j] + v1[i][j], 2) for j in range(2)] for i in range(2)]
assert trace(v_projection) ** 2 == 1
for frobenius in (identity, reflection):
    for m in range(1, 7):
        fm = power(frobenius, m)
        coefficient = trace(multiply(conjugation_matrix(fm), projection))
        kraus_trace = sum(F(character(compose(fm, h)) ** 2, 2)
                          for h in (identity, reflection))
        assert coefficient == kraus_trace == 2


def folded_series(b, count):
    """From x F'(x)=F(x) sum_(m>=1) b_m x^m, with F(0)=1."""
    coeffs = [F(1)]
    for n in range(1, count):
        coeffs.append(sum((b(m) * coeffs[n - m] for m in range(1, n + 1)), F(0)) / n)
    return coeffs


def satake_series(a, determinant, count):
    coeffs = [1, a]
    for j in range(2, count):
        coeffs.append(a * coeffs[-1] - determinant * coeffs[-2])
    return coeffs[:count]


count = 37
for p in group:
    a_coeffs = satake_series(character(p), sign(p), count)
    square_times_zeta2 = [sum(a_coeffs[n - 2 * j] ** 2 for j in range(n // 2 + 1))
                          for n in range(count)]
    folded = folded_series(lambda m: character(power(p, m)) ** 2, count)
    assert folded == square_times_zeta2

ramified = folded_series(lambda m: 2, count)
square_times_zeta2 = [n // 2 + 1 for n in range(count)]  # a_(23^j)=1
corrected = [square_times_zeta2[n] + (square_times_zeta2[n - 1] if n else 0)
             for n in range(count)]
assert ramified == corrected


def eta_product(exponents, count):
    """Integer q coefficients where sum(delta*r_delta) is divisible by 24."""
    shift_numerator = sum(delta * multiplicity for delta, multiplicity in exponents.items())
    assert shift_numerator % 24 == 0
    shift = shift_numerator // 24
    coeffs = [0] * count
    coeffs[shift] = 1
    for delta, multiplicity in exponents.items():
        assert multiplicity > 0
        for _ in range(multiplicity):
            for exponent in range(delta, count, delta):
                for degree in range(count - 1, exponent - 1, -1):
                    coeffs[degree] -= coeffs[degree - exponent]
    return coeffs


eta95 = eta_product({5: 1, 19: 1}, 40)
assert (eta95[1], eta95[2], eta95[3], eta95[6]) == (1, 0, 0, -1)
assert eta95[:20] == [int(j == 1) - int(j in (6, 11)) for j in range(20)]
assert sum((5, 19)) % 24 == 0
assert sum((95 // 5, 95 // 19)) % 24 == 0
cusp_orders = []
for c in (1, 5, 19, 95):
    order = F(95, 24 * gcd(c, 95 // c) * c) * (F(gcd(c, 5)**2, 5) + F(gcd(c, 19)**2, 19))
    cusp_orders.append(order)
assert cusp_orders == [1, 4, 4, 1]
# If T2 g=lambda g, coefficient q forces lambda=a2=0, but q3 gives a6=-1.
assert eta95[6] != eta95[2] * eta95[3]

eta23 = eta_product({1: 1, 23: 1}, 30)
assert eta23[1] == 1 and eta23[2] == -1 and eta23[23] == 1
assert all((x**3 - x - 1) % 2 != 0 for x in (0, 1))

print("Checked the S3 representation, tensor decomposition, and invariant Hermitian metric.")
print("Checked full-inertia projection and exact ramified Kraus trace (dimension 2, not 1).")
print("Checked local Rankin-Selberg coefficient-square identities through degree 36.")
print("Checked eta(5 tau) eta(19 tau) cusp orders and its exact failure to be a T2 eigenform.")
print("Checked the prime-2 and ramified prime-23 coefficients of eta(tau) eta(23 tau).")
print("These are finite exact checks; they do not establish all-support positivity or RH.")
