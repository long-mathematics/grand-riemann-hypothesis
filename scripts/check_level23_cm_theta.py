"""Invariant jets of the two sections 1,x of O(2O) on the three -23 CM curves."""

from math import comb


# Polynomials are stored in ascending degree. The parameter q is j/(j-1728).
H = [12771880859375, -5151296875, 3491750, 1]


def class_polynomial_in_q():
    # (q-1)^3 H(1728 q/(q-1))
    answer = [0] * 4
    for i, coeff in enumerate(H):
        for k in range(4-i):
            answer[i+k] += coeff * 1728**i * comb(3-i, k) * (-1)**(3-i-k)
    return answer


def derivative_polynomial(m):
    # The key (k,d) stands for u^k q^d. At the origin u=0.
    terms = {(1, 0): 1}
    for _ in range(m):
        result = {}
        for (k, d), a in terms.items():
            if k == 0:
                continue
            for exponent, degree, coefficient in [
                (k-1, d, 2*k*(2*k-1)),
                (k+1, d+1, -6*k*(2*k+1)),
                (k+2, d+1, -8*k*(k+1)),
            ]:
                key = exponent, degree
                result[key] = result.get(key, 0) + a*coefficient
        terms = result
    coefficients = [terms.get((0, d), 0) for d in range(m+1)]
    while coefficients and coefficients[-1] == 0:
        coefficients.pop()
    return coefficients


def evaluate(poly, x, mod):
    value = 0
    for a in reversed(poly):
        value = (x*value + a) % mod
    return value


def quotient_remainder(poly, divisor, mod):
    degree = len(divisor)-1
    poly = [a % mod for a in poly]
    inverse_lead = pow(divisor[-1], -1, mod)
    for i in range(len(poly)-1, degree-1, -1):
        c = poly[i]*inverse_lead % mod
        for j, a in enumerate(divisor):
            poly[i-degree+j] = (poly[i-degree+j] - a*c) % mod
    return (poly + [0]*degree)[:degree]


def valuation(a, p, precision):
    if a == 0:
        return precision
    order = 0
    while a % p == 0:
        order += 1
        a //= p
    return order


def divide_linear(poly, root, mod):
    coefficients = [0] * (len(poly)-1)
    coefficients[-1] = poly[-1] % mod
    for i in range(len(poly)-2, 0, -1):
        coefficients[i-1] = (poly[i] + root*coefficients[i]) % mod
    assert (poly[0] + root*coefficients[0]) % mod == 0
    return coefficients


def factors_at(p, precision):
    T = class_polynomial_in_q()
    roots = [x for x in range(p) if evaluate(T, x, p) == 0]
    rest = T[:]
    for x in roots:
        # Lift each distinct degree-one root. Any residual factor here is
        # irreducible (the original polynomial is cubic and separable).
        pk = p
        for _ in range(1, precision):
            lifts = [x+i*pk for i in range(p) if evaluate(T, x+i*pk, pk*p) == 0]
            assert len(lifts) == 1
            x = lifts[0]
            pk *= p
        yield [-x, 1]
        rest = divide_linear(rest, x, p**precision)
    if len(rest) > 1:
        yield rest


def inspect(p, precision=3):
    mod = p**precision
    factors = list(factors_at(p, precision))
    result = []
    for m in (18, 36):
        polynomial = derivative_polynomial(m)
        row = []
        for divisor in factors:
            coordinates = quotient_remainder(polynomial, divisor, mod)
            order = min(valuation(a, p, precision) for a in coordinates)
            assert order < precision
            residues = [(a // p**order) % p for a in coordinates]
            row.append((len(divisor)-1, order, residues))
        result.append(row)
    return result


def mixed_determinant(p, precision=3):
    # Evaluation on all three roots adds a Vandermonde factor, which
    # is a unit at the three test primes.
    mod = p**precision
    T = class_polynomial_in_q()
    a, b, c = [quotient_remainder(derivative_polynomial(m), T, mod)
               for m in (1, 18, 36)]
    det = (a[0]*(b[1]*c[2] - b[2]*c[1])
           - a[1]*(b[0]*c[2] - b[2]*c[0])
           + a[2]*(b[0]*c[1] - b[1]*c[0])) % mod
    order = valuation(det, p, precision)
    assert order < precision
    return order, (det // p**order) % p


if __name__ == "__main__":
    # Check early coefficients against u=z^2+A*z^6/5+B*z^8/7+...
    # for A=-3q and B=-2q.
    assert derivative_polynomial(1) == [2]
    assert derivative_polynomial(2) == []
    assert derivative_polynomial(3) == [0, -432]
    determinant_results = {41: (0, 13), 43: (1, 40), 59: (0, 21)}
    for p, target in ((41, 3), (43, 2), (59, 0)):
        rows = inspect(p)
        print("p =", p)
        for order, row in zip((36, 72), rows):
            print("  derivative", order, "(residue degree, valuation, unit residues)", row)
        # Frobenius fixes exactly the prime field in each residue factor.
        rank = sum(degree for degree, order, unit in rows[0]
                   if order == 0 and any(unit[1:]))
        assert rank == target
        print("  Frobenius-difference rank at order 36", rank)
        determinant = mixed_determinant(p)
        assert determinant == determinant_results[p]
        print("  mixed determinant (valuation, unit residue before Vandermonde)", determinant)
