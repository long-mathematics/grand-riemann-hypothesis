# /// script
# requires-python = ">=3.10"
# dependencies = ["python-flint>=0.8,<1"]
# ///
"""Enclose the exponential-smoothing coefficients at s=1 and s=1/3.

Run with: uv run check_level23_conductor_constants.py

Write S={2,3,23}, chi=(-23/.), and H for the residual Euler product of
the abelian term of the squarefree cubic-field conductor count. The factors
at a good prime with t=p^(-s) are

    H_+(t) = (1+2t)(1-t^3)^2 / ((1-t)(1+t)^3),
    H_-(t) = (1-t^6) / (1-t^4),

according to chi(p). All logarithms below are of positive real numbers.
Superscript S on a zeta or L-value means deletion of all Euler factors
at S. All finite analytic evaluations, including Hurwitz zeta, use Arb.
"""

from math import isqrt

from flint import arb, ctx


PRIME_LIMIT = 10_000
SERIES_DEGREE = 12
ONE = arb(1)


def restricted_zeta(s):
    return s.zeta() * (1 - arb(2) ** -s) * (1 - arb(3) ** -s) * (1 - arb(23) ** -s)


def character(a):
    return 1 if pow(a, 11, 23) == 1 else -1


def restricted_l(s):
    # L(s,chi) = 23^-s sum_{a=1}^{22} chi(a) zeta(s,a/23).
    # Both 2 and 3 split. There is no Dirichlet Euler factor at 23.
    hurwitz_sum = sum(character(a) * s.zeta(arb(a) / 23) for a in range(1, 23))
    return hurwitz_sum * arb(23) ** -s * (1 - arb(2) ** -s) * (1 - arb(3) ** -s)


def residual_factor(t, chi):
    if chi == 1:
        return (1 + 2 * t) * (1 - t ** 3) ** 2 / ((1 - t) * (1 + t) ** 3)
    return (1 - t ** 6) / (1 - t ** 4)


def extract_exponents():
    """Match log H_chi through degree 12 using zeta(k s)^a L(k s,chi)^b.

    At degree n, multiply each logarithmic coefficient by n. The local
    terms of a lower extracted pair at k|n contribute k(a_k+b_k chi^(n/k)).
    For k=n the new coefficients satisfy n(a_n +/- b_n)=remaining targets.
    """
    a = [0] * (SERIES_DEGREE + 1)
    b = [0] * (SERIES_DEGREE + 1)
    for n in range(1, SERIES_DEGREE + 1):
        sign = (-1) ** (n - 1)
        split = sign * 2 ** n - 6 * (n % 3 == 0) + 1 - 3 * sign
        inert = -6 * (n % 6 == 0) + 4 * (n % 4 == 0)
        for k in range(1, n):
            if n % k == 0:
                split -= k * (a[k] + b[k])
                inert -= k * (a[k] + b[k] * (-1) ** (n // k))
        a[n], remainder_a = divmod(split + inert, 2 * n)
        b[n], remainder_b = divmod(split - inert, 2 * n)
        assert remainder_a == remainder_b == 0
    assert a[1:] == [0, 0, 0, -1, 3, -6, 9, -14, 28, -54, 93, -165]
    assert b[1:] == [0, 0, 0, -2, 3, -5, 9, -16, 28, -51, 93, -170]
    assert sum(map(abs, a)) + sum(map(abs, b)) == 750
    return a, b


def good_primes(limit):
    sieve = bytearray([1]) * (limit + 1)
    for p in range(2, isqrt(limit) + 1):
        if sieve[p]:
            sieve[p * p :: p] = bytes((limit - p * p) // p + 1)
    return (p for p in range(5, limit + 1) if p != 23 and sieve[p])


def residual_products():
    third = ONE / 3
    a, b = extract_exponents()
    log_h_third = sum(
        a[k] * restricted_zeta(k * third).log() + b[k] * restricted_l(k * third).log()
        for k in range(4, SERIES_DEGREE + 1)
    )
    log_h_one = arb(0)
    for p in good_primes(PRIME_LIMIT):
        chi = character(p)
        t = arb(p) ** -third
        log_h_third += residual_factor(t, chi).log()
        for k in range(4, SERIES_DEGREE + 1):
            log_h_third += a[k] * (1 - t ** k).log() + b[k] * (1 - chi * t ** k).log()
        log_h_one += residual_factor(ONE / p, chi).log()

    # For p>P=10000, t=p^(-1/3)<1/20. For n>=13 either n-th coefficient
    # of log H is bounded in magnitude by 2*2^n/n (see the two targets
    # inside extract_exponents). Its tail is <=2*(2t)^13/(13*(1-2t)).
    # For each log(1 +/- t^k), k>=4, the terms of degree >=13 sum in
    # magnitude to <=t^13/(1-t^4). All lower degrees cancel exactly.
    max_t = ONE / 20
    assert arb(PRIME_LIMIT) ** -third < max_t
    assert 2 * 2 ** 13 / (13 * (1 - 2 * max_t)) + 750 / (1 - max_t ** 4) < 2200
    # Bound the prime tail by an integral over all integers exceeding P.
    log_h_third += arb(0, 2200 * arb(3) / 10 * arb(PRIME_LIMIT) ** (-10 * third))

    # At s=1 put t=1/p. In H_+-1 the numerator over (1-t)(1+t)^3 is
    # -3t^4+t^6+2t^7, and the denominator is >=1 here.
    # Thus |log H_+|<=3t^4/(1-3t^4)<4t^4. For H_- use
    # 0<=log H_-<=H_--1=(t^4-t^6)/(1-t^4)<4t^4.
    log_h_one += arb(0, arb(4) / (3 * arb(PRIME_LIMIT) ** 3))
    return log_h_one.exp(), log_h_third.exp()


def main():
    ctx.prec = 160
    h_one, h_third = residual_products()
    third = ONE / 3
    pi = arb.pi()
    sqrt_23 = arb(23).sqrt()
    # h(-23)=3 gives residue 3*pi/sqrt(23). Deleting 2,3 (split) and
    # 23 (ramified) multiplies it by (1-1/2)^2(1-1/3)^2(1-1/23).
    residue = 22 * pi / (69 * sqrt_23)
    z2, z3 = restricted_zeta(arb(2)), restricted_zeta(arb(3))
    c_one = residue * z3 * restricted_l(arb(3)) * h_one / (6 * z2 ** 2 * restricted_l(arb(2)))

    # The completed imaginary quadratic zeta is (sqrt(23)/(2pi))^s
    # Gamma(s) zeta_K(s). Its reflection simplifies zeta_K(1/3)/
    # zeta_K(2/3), and splitting gives the deleted-factor ratio below.
    local_ratio = (1 + arb(2) ** -third) ** 2 * (1 + arb(3) ** -third) ** 2 * (1 + arb(23) ** -third)
    c_third = ((2 * third).gamma() / 18 * (sqrt_23 / (2 * pi)) ** third
               * residue * h_third / (restricted_zeta(2 * third) * local_ratio))

    assert arb("0.03115799309025") < c_one < arb("0.03115799309035")
    assert arb("-0.00291107580543") < c_third < arb("-0.00291107580457")
    print(f"H(1/3) = {h_third}")
    print(f"Coefficient of X = {c_one}")
    print(f"Coefficient of X^(1/3) = {c_third}")


if __name__ == "__main__":
    main()
