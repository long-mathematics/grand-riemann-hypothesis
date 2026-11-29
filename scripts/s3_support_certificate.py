"""Exact rational certificates for the S3 discriminant -23 support bound.

No floating point arithmetic is used in the assertions.  Logarithms use the
atanh series with a geometric tail bound, square roots use integer bounds,
pi uses Machin's identity and alternating arctangent sums, and Euler's constant
uses the alternating Euler--Maclaurin bound stated in the accompanying note.
"""

from fractions import Fraction as F
from math import gcd, isqrt


class I:
    def __init__(self, lo, hi=None):
        self.lo = F(lo)
        self.hi = self.lo if hi is None else F(hi)
        assert self.lo <= self.hi

    def __add__(self, other):
        other = other if isinstance(other, I) else I(other)
        return I(self.lo + other.lo, self.hi + other.hi)

    __radd__ = __add__

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + -(other if isinstance(other, I) else I(other))

    def __rsub__(self, other):
        return I(other) - self

    def __mul__(self, other):
        other = other if isinstance(other, I) else I(other)
        vals = [self.lo * other.lo, self.lo * other.hi,
                self.hi * other.lo, self.hi * other.hi]
        return I(min(vals), max(vals))

    __rmul__ = __mul__

    def reciprocal(self):
        assert not (self.lo <= 0 <= self.hi)
        return I(1 / self.hi, 1 / self.lo)

    def __truediv__(self, other):
        other = other if isinstance(other, I) else I(other)
        return self * other.reciprocal()

    def __rtruediv__(self, other):
        return I(other) / self


def sqrt_point(x, digits=45):
    assert x >= 0
    d = 10 ** digits
    a = isqrt((x.numerator * d * d) // x.denominator)
    return I(F(a, d), F(a + 1, d))


def sqrt_i(x):
    x = x if isinstance(x, I) else I(x)
    return I(sqrt_point(x.lo).lo, sqrt_point(x.hi).hi)


def log_unit(x, terms=70):
    assert 1 <= x <= 2
    z = (x - 1) / (x + 1)
    s = sum((z ** (2 * j + 1) / (2 * j + 1)
             for j in range(terms)), F(0)) * 2
    tail = 2 * z ** (2 * terms + 1) / ((2 * terms + 1) * (1 - z * z))
    return I(s, s + tail)


LOG2 = log_unit(F(2))


def log_point(x):
    assert x > 0
    k = 0
    while x < 1:
        x *= 2
        k -= 1
    while x > 2:
        x /= 2
        k += 1
    return log_unit(x) + k * LOG2


def log_i(x):
    x = x if isinstance(x, I) else I(x)
    return I(log_point(x.lo).lo, log_point(x.hi).hi)


def atan_point(x, terms=70):
    assert 0 < x < 1
    s = sum(((-1) ** j * x ** (2 * j + 1) / (2 * j + 1)
             for j in range(terms)), F(0))
    next_term = (-1) ** terms * x ** (2 * terms + 1) / (2 * terms + 1)
    return I(min(s, s + next_term), max(s, s + next_term))


PI = 16 * atan_point(F(1, 5)) - 4 * atan_point(F(1, 239))
n = 100
H = sum((F(1, j) for j in range(1, n + 1)), F(0))
gamma_base = H - log_i(n) - F(1, 2 * n) + F(1, 12 * n**2) - F(1, 120 * n**4)
GAMMA = gamma_base + I(0, F(1, 252 * n**6))
C0 = 2 * log_i(23) - 4 * GAMMA - 12 * LOG2 - 4 * log_i(PI)

sqrt2 = sqrt_i(2)
sqrt3 = sqrt_i(3)
root3 = sqrt_i(sqrt3)
w2 = LOG2 / sqrt2

# L0 = asinh(1)/2.  r = exp(L0/2) = (1+sqrt(2))^(1/4).
r = sqrt_i(sqrt_i(1 + sqrt2))
kappa0 = C0 - 4 * log_i((r - 1) / (r + 1)) + 4 * (r - 1 / r) - w2

# L1 = log(3)/2.  All hyperbolic quantities below are algebraic.
b = sqrt_i((sqrt2 - 1) / 2)  # sinh(asinh(1)/2)
c = sqrt_i((sqrt2 + 1) / 2)  # cosh(asinh(1)/2)
tanh_t_quarter = b / (c + 1)
tanh_l1_half = 2 - sqrt3
c_l1 = C0 - 4 * log_i((root3 - 1) / (root3 + 1)) + 4 * (root3 - 1 / root3)
d_l1 = 8 * (1 / sqrt3 - b) - 4 * log_i(tanh_l1_half / tanh_t_quarter)
kappa1 = c_l1 - w2 - d_l1

assert F(11913557514153, 10**13) < kappa0.lo
assert kappa0.hi < F(11913557514155, 10**13)
assert F(6352426850078, 10**13) < kappa1.lo
assert kappa1.hi < F(6352426850079, 10**13)
assert kappa0.lo > F(119, 100)
assert kappa1.lo > F(635, 1000)
family36 = kappa1 + 2 * log_i(F(36, 23)) - 3 * w2
assert family36.lo > F(6, 100)
comparison49 = 2 * log_i(F(49, 23)) - 3 * w2
assert F(422649491601, 10**13) < comparison49.lo
assert comparison49.hi < F(422649491602, 10**13)


def squarefree(n):
    return all(n % (p*p) for p in range(2, isqrt(n) + 1))


def fundamental_negative_discriminant(D):
    if (-D) % 4 == 1:
        return squarefree(D)
    return D % 4 == 0 and (-D // 4) % 4 in (2, 3) and squarefree(D // 4)


def reduced_forms(D):
    forms = []
    for a in range(1, isqrt(D // 3) + 1):
        for b in range(-a, a + 1):
            z = b*b + D
            if z % (4*a):
                continue
            c = z // (4*a)
            if c < a or gcd(gcd(a, b), c) != 1:
                continue
            if (abs(b) == a or a == c) and b < 0:
                continue
            forms.append((a, b, c))
    return forms


small_class_numbers = {D: len(reduced_forms(D)) for D in range(3, 49)
                       if fundamental_negative_discriminant(D)}
assert small_class_numbers == {
    3: 1, 4: 1, 7: 1, 8: 1, 11: 1, 15: 2, 19: 1, 20: 2,
    23: 3, 24: 2, 31: 3, 35: 2, 39: 4, 40: 2, 43: 1, 47: 5,
}
assert [D for D, h in small_class_numbers.items() if h % 3 == 0] == [23, 31]
assert reduced_forms(23) == [(1, 1, 6), (2, -1, 3), (2, 1, 3)]
assert reduced_forms(31) == [(1, 1, 8), (2, -1, 4), (2, 1, 4)]
for D in (23, 31):
    # (-D) == 1 mod 8 makes 2 split.  O_K=Z[(1+sqrt(-D))/2], so
    # N(x+y*(1+sqrt(-D))/2)=(x+y/2)^2+(D/4)*y^2.
    # D/4 > 2 rules out norm 2 when y != 0; when y=0, x^2=2
    # has no integer solution.  A prime above 2 is therefore nonprincipal.
    # Since the class group has order 3, either nontrivial character takes
    # values omega,omega^2 on the two primes above 2.  Their trace is -1,
    # and the folded logarithmic coefficient b_D(2,1) equals 1.
    assert (-D) % 8 == 1 and F(D, 4) > 2
    assert isqrt(2) ** 2 != 2
    assert small_class_numbers[D] == 3

print("Certified 1.1913557514153 < kappa0 < 1.1913557514155")
print("Certified 0.6352426850078 < kappa1 < 0.6352426850079")
print("Certified the uniform D >= 36 family bound exceeds 0.06")
print("Certified the uniform kappa1 bound for D >= 49 and classified all smaller discriminants")
print("Certified 0.0422649491601 < 2 log(49/23) - 3 log(2)/sqrt(2) < 0.0422649491602")
print("Checked the norm-2 principality obstruction giving b_D(2,1)=1 for D=23,31")
print("All assertions use exact rational arithmetic and explicit analytic remainders.")
