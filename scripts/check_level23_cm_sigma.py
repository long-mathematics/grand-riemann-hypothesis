# /// script
# requires-python = ">=3.10"
# dependencies = ["python-flint==0.9.0"]
# ///
"""Exact weight-36 and weight-72 CM sigma jets at discriminant -23."""

from itertools import combinations
from math import factorial, inf, prod

from flint import acb, arb, ctx, fmpq_mat, fmpq_poly, fmpz, fmpz_mod_poly_ctx


X = fmpq_poly([0, 1])
ONE = fmpq_poly([1])
H = X**3 + 3491750 * X**2 - 5151296875 * X + 12771880859375
F = X**3 - X - 1
J = -820750 * X**2 - 1084125 * X - 616750


def certify_class_polynomial():
    # The three CM j-values form a full orbit, hence yield integer coefficients.
    ctx.prec = 256
    coeffs = [acb(1)]
    for a, b in ((1, 1), (2, 1), (2, -1)):
        root = (acb(-b, arb(23).sqrt()) / (2 * a)).modular_j()
        coeffs = [acb(0)] + coeffs
        for k in range(len(coeffs) - 1):
            coeffs[k] -= root * coeffs[k + 1]
    assert [c.unique_fmpz() for c in coeffs] == list(H)
    tau = acb(-1, arb(23).sqrt()) / 2
    weber = arb(2).sqrt() * (2 * tau).modular_eta() / tau.modular_eta()
    assert abs(weber) < 1
    a24 = (X**24) % F
    gcd, inverse24, _ = a24.xgcd(F)
    assert gcd == 1 and (-(16 - inverse24)**3 * a24 - J) % F == 0


def sigma_and_parameter(bound):
    # Replacing g2 and g3 by X preserves monomials within each fixed weight.
    c = [fmpq_poly() for _ in range(bound + 1)]
    a = [fmpq_poly() for _ in range(bound + 1)]
    v = [fmpq_poly() for _ in range(bound + 1)]
    c[4], c[6], a[0] = X / 20, X / 28, ONE
    v[0] = ONE
    for k in range(4, bound + 1, 2):
        if k > 6:
            c[k] = sum((c[i] * c[k - i] for i in range(4, k - 3, 2)),
                       fmpq_poly()) * 6 / ((k - 6) * (k + 1))
        a[k] = -sum((c[i] * a[k - i] / (i - 1) for i in range(4, k + 1, 2)),
                    fmpq_poly()) / k
        v[k] = c[k] - sum(((1 - i // 2) * c[i] * v[k - i]
                            for i in range(4, k + 1, 2)), fmpq_poly())
    assert a[4] == -X / 240 and a[6] == -X / 840
    return a, v  # sigma(z)/z and t(z)/z for t=-2x/y on y^2=4x^3-g2*x-g3.


def modular_function(poly, weight):
    result = fmpq_poly()
    for degree, value in enumerate(poly):
        if not value:
            continue
        b = (weight - 4 * degree) // 2
        a = degree - b
        assert 4 * a + 6 * b == weight and a % 3 == 0 and b % 2 == 0
        result += value * (X / 1728)**(a // 3) * ((X / 1728 - 1) / 27)**(b // 2)
    return result


def coefficient_matrix(columns, maximal=False):
    polys = [c % H for c in columns]
    if maximal:
        polys = [c(J) % F for c in polys]
    return fmpq_mat([[poly[i] for poly in polys] for i in range(3)])


def valuation(n, prime):
    if not n:
        return inf
    num, den = int(n.numer()), int(n.denom())
    order = 0
    while num % prime == 0:
        order += 1
        num //= prime
    while den % prime == 0:
        order -= 1
        den //= prime
    return order


def elementary_divisors(matrix, prime):
    first = min(valuation(matrix[i, j], prime) for i in range(3) for j in range(3))
    second = min(valuation(matrix[i, j] * matrix[k, l] - matrix[i, l] * matrix[k, j],
                           prime)
                 for i, k in combinations(range(3), 2) for j, l in combinations(range(3), 2))
    total = valuation(matrix.det(), prime)
    return first, second - first, total - second


def polynomial_mod(poly, prime, ring):
    return ring([(int(c.numer()) * pow(int(c.denom()), -1, prime)) % prime for c in poly])


def product_series(left, right, bound):
    return [sum((left[i] * right[k - i] for i in range(0, k + 1, 2)), fmpq_poly())
            if k % 2 == 0 else fmpq_poly() for k in range(bound + 1)]


def gauge_slopes(jets, parameter_series):
    """Changes in D36,D72 under the local unit 1 + lambda*(g2^2/g3)^18*t^36."""
    g3_squared = (X / 1728 - 1) / 27
    gcd, inverse, _ = g3_squared.xgcd(H)
    assert gcd == 1
    weight_factor = ((X / 1728)**12 * inverse**9) % H
    tail = jets
    for _ in range(36):
        tail = product_series(tail, parameter_series, 36)
    return [(factorial(r) * weight_factor * modular_function(tail[r - 36], r - 36)) % H
            for r in (36, 72)]


def falling_product_matrix(poly, length):
    value = ONE
    for j in range(length):
        value = (value * (poly - j)) % H
    return coefficient_matrix((value, value * X, value * X**2))


def certify_exceptional_primes(derivative36):
    # Multiplication by the denominator changes to a global integral generator.
    coordinates = derivative36(J) % F
    assert coordinates.denom() == 2**27 * 3**9
    integral = fmpq_poly(coordinates.numer())
    b, c = integral[1], integral[2]
    index = abs(b**3 - b*c**2 - c**3)
    powers = {5: 15, 7: 6, 11: 2, 17: 2, 19: 2, 23: 1, 13565694590209: 1,
              6124284661364087: 1, 6302367840978109: 1, 555130052975090731: 1}
    assert prod(p**order for p, order in powers.items()) == index
    for p in powers:
        assert fmpz(p).is_prime()
        ring = fmpz_mod_poly_ctx(p)
        field_poly = polynomial_mod(F, p, ring)
        element = polynomial_mod(integral, p, ring)
        assert (element.pow_mod(p, field_poly) - element) % field_poly == 0
        x = ring.gen()
        linear_degree = field_poly.gcd(x.pow_mod(p, field_poly) - x).degree()
        assert linear_degree == {23: 2, 555130052975090731: 3}.get(p, 1)
        print("exceptional prime", p, "rational residues of alpha", linear_degree)


if __name__ == "__main__":
    certify_class_polynomial()
    assert H(J) % F == 0
    jets, local_parameter = sigma_and_parameter(72)
    u, v = (modular_function(jets[k], k) for k in (36, 72))
    d, e = factorial(36) * u, factorial(72) * v
    certify_exceptional_primes(d)
    change36, change72 = gauge_slopes(jets, local_parameter)
    determinants = [coefficient_matrix(columns).det() for columns in
                    ((ONE, d, e), (ONE, change36, e), (ONE, d, change72),
                     (ONE, change36, change72))]
    determinant_poly = fmpq_poly([determinants[0], determinants[1] + determinants[2],
                                  determinants[3]])
    tests = {
        "Taylor mixed": (ONE, u, v),
        "derivative mixed": (ONE, d, e),
        "Taylor weight matched": (ONE, u**2, v),
        "derivative weight matched": (ONE, d**2, e),
        "derivative power basis 36": (ONE, d, d**2),
        "derivative power basis 72": (ONE, e, e**2),
    }
    for p in (41, 43, 59):
        ring = fmpz_mod_poly_ctx(p)
        hp = polynomial_mod(H, p, ring)
        print("prime", p, "CM algebra", hp.factor())
        assert hp.gcd(hp.derivative()).degree() == 0
        for name, columns in tests.items():
            exponents = elementary_divisors(coefficient_matrix(columns), p)
            assert exponents == ((-1, 0, 0) if name.startswith("Taylor") else (0, 0, 0))
            print(name, exponents)
        print("derivative columns in power basis",
              polynomial_mod(d % H, p, ring), polynomial_mod(e % H, p, ring))
        assert hp.gcd(ring.gen() * (ring.gen() - 1728)).degree() == 0
        det_mod = polynomial_mod(determinant_poly, p, ring)
        root, slope = {41: (31, 25), 43: (32, 34), 59: (54, 26)}[p]
        assert det_mod == slope * (ring.gen() - root)
        print("mixed determinant after changing frame", det_mod)
        for poly in (d, e):
            exponents = elementary_divisors(falling_product_matrix(poly, 72), p)
            assert exponents == {41: (0, 0, 0), 43: (0, 0, 2), 59: (1, 1, 1)}[p]
            print("falling-product exponents", exponents)
    for p in (5, 7, 11, 17, 19):
        ring = fmpz_mod_poly_ctx(p)
        exponents = elementary_divisors(coefficient_matrix((ONE, d, e), True), p)
        assert exponents == {5: (0, 5, 6), 7: (0, 2, 5), 11: (0, 0, 2),
                             17: (0, 0, 2), 19: (0, 0, 1)}[p]
        print("collision", p, polynomial_mod(H, p, ring).factor(),
              "j order", elementary_divisors(coefficient_matrix((ONE, X, X**2), True), p),
              "sigma determinant", exponents)
