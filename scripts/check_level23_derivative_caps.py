# /// script
# requires-python = ">=3.10"
# dependencies = ["python-flint==0.9.0"]
# ///
"""Certify the low rectangle in the derivative-zero theorem at level 23."""

from math import factorial

from flint import acb, arb, ctx

from check_critical_zero import coefficients, scale


def fricke_coefficients(degree):
    """Enclose the even Taylor coefficients of Xi(1/2+z) through degree."""
    steps = 256
    end = arb(4).exp()
    # With v=e^u and u^k/k! <= e^u, each omitted moment is at most
    # 2*integral_end^infty v*exp(-v) dv. The eta product is positive
    # and at most its first q factor.
    tail = 2 * (end + 1) * (-end).exp()
    moments = [arb(0, tail.upper()) for _ in range(degree // 2 + 1)]
    for j in range(4 * steps):
        u = (arb(j) / steps).union(arb(j + 1) / steps)
        q = (-scale * u.exp()).exp()
        theta = arb(0)
        for coefficient in reversed(coefficients[1:33]):
            theta = (theta + coefficient) * q
        missing = q ** 33 * (33 - 32 * q) / (1 - q) ** 2
        weighted = 2 * (u / 2).exp() * (theta + arb(0, missing.upper())) / steps
        for k in range(len(moments)):
            moments[k] += weighted * u ** (2*k) / factorial(2*k)
    return moments


def derivative_factor(s, center, mesh, moments, value_tail, derivative_tail):
    """Remove the nonzero prefactor scale^s/Gamma(1+s) from A'(s)."""
    z = s - arb(1) / 2
    z_squared = z * z
    value, derivative = acb(0), acb(0)
    for coefficient in reversed(moments):
        value = value * z_squared + coefficient
    for k in reversed(range(1, len(moments))):
        derivative = derivative * z_squared + 2*k*moments[k]
    derivative *= z
    value += acb(value_tail, value_tail)
    derivative += acb(derivative_tail, derivative_tail)
    # For Re(1+s)>=1, |psi'(1+s)| <= zeta(2). Every point is within
    # sqrt(2)/(2*mesh) of the exact center, giving error <2/mesh.
    psi_error = arb(0, arb(2) / mesh)
    psi = (1 + center).digamma() + acb(psi_error, psi_error)
    return value * (1 + s * (scale.log() - psi)) + s * derivative


def main():
    ctx.prec = 96
    degree = 24
    moments = fricke_coefficients(degree)
    # Positive Fricke kernel gives |Xi(1/2+z)| <= Xi(9/2) on |z|=4.
    sigma = arb(9) / 2
    assert scale ** (-sigma) * sigma.gamma() * sigma.zeta() ** 2 < 20
    assert scale > 1 and arb("2.1") ** 2 > 4 + arb(1) / 4
    ratio = arb("2.1") / 4
    value_error = 20 * ratio ** (degree + 1) / (1 - ratio)
    derivative_error = 5 * ratio ** degree * ((degree + 1)/(1-ratio)
                                               + ratio/(1-ratio)**2)
    value_tail = arb(0, value_error.upper())
    derivative_tail = arb(0, derivative_error.upper())
    mesh = 32
    lower = arb(1)
    for j in range(mesh // 2):
        real = (arb(j) / mesh).union(arb(j + 1) / mesh)
        for k in range(2 * mesh):
            imag = (arb(k) / mesh).union(arb(k + 1) / mesh)
            center = acb(arb(2*j + 1)/(2*mesh), arb(2*k + 1)/(2*mesh))
            value = derivative_factor(acb(real, imag), center, mesh, moments,
                                      value_tail, derivative_tail)
            bound = abs(value).lower()
            assert bound > arb(".08")
            lower = min(lower, bound)
    high_gamma_margin = (2 / scale).log() - arb(1)/4 - arb(1)/16
    assert high_gamma_margin > 0
    # Numerical margins in the horizontal-slice proof, at its smallest v=2.
    assert arb(2).log() / 2**20 - arb(3)**-18 * (1 + arb(3)/17) > arb(2)**-21
    assert (120 + 21*arb(2).log()/arb(302).log()) / (arb(64)/53).log() < 700
    assert 360 + (2 + arb(74).log())*700 + 63*arb(2).log()/arb(302).log() < 5000
    assert arb(2)**94 < arb(302)**27
    print("Low rectangle: 1024 closed boxes; |Gamma(1+s) A'(s)/scale^s| >", lower)
    print("Lower bound for Re(psi(s)) + log(C) at |Im(s)|>=2:", high_gamma_margin)


if __name__ == "__main__":
    main()
