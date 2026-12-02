# /// script
# requires-python = ">=3.10"
# dependencies = ["python-flint==0.9.0"]
# ///
"""Enclose the first two residues of the sharp primitive parity series D(s)/s."""

from check_critical_zero import coefficients, completed, cutoff, scale
from flint import acb, arb, dirichlet_char

# The imported coefficient expansion uses c = 2*pi/sqrt(23) and Arb at
# 352 bits. The Fricke split gives Xi(s)=I(s)+I(1-s), where
# I(s)=sum a_n (cn)^(-s) Gamma(s,cn). On 0<=Re(s)<=1 both Mellin
# factors u^(s-1) and u^(-s) are bounded in modulus by 1 for u>=1.
# Integrating |a_n|<=d(n)<=n against exp(-cnu) gives this common tail.
tail = 2 * (-scale * (cutoff + 1)).exp() / (scale * (1 - (-scale).exp()))


def completed_complex(s):
    assert s.real >= 0 and s.real <= 1
    value = acb(0)
    for n, coefficient in enumerate(coefficients):
        if coefficient:
            z = acb(scale * n)
            value += coefficient * (
                z.gamma_upper(s) * z ** (-s) + z.gamma_upper(1 - s) * z ** (s - 1)
            )
    return value + acb(arb(0, tail), arb(0, tail))


def uncomplete(s):
    return acb(scale) ** s / s.gamma()


chi = dirichlet_char(23, 22)
for r in range(1, 23):
    symbol = 1 if pow(r, 11, 23) == 1 else -1
    assert chi(r) == symbol


def slope(t):
    # For F(t)=Xi(1/2+it), differentiate twice under the Fricke split.
    # As c>1 and log(u)^2/sqrt(u)<=u^2 on u>=1, the absolute value is
    # <=2*(1-exp(-1))^-2 * integral_1^infty u^2 exp(-u) du < 16.
    # A symmetric difference then differs from F'(t) by at most 8*h.
    h = arb(1) / 2**76
    return (completed(t + h) - completed(t - h)) / (2 * h) + arb(0, 8 * h)


def completed_interval(t):
    # Direct substitution can lose relative precision at the higher
    # combination frequencies. Taylor's formula uses the same |F''|<16.
    m = t.mid()
    delta = t - m
    return completed(m) + slope(m) * delta + arb(0, 8 * delta.abs_upper() ** 2)


def residue(center):
    radius = arb(1) / 10**50
    lower, upper = center - radius, center + radius
    assert completed(lower) * completed(upper) < 0
    t = lower.union(upper)
    s = acb(arb(1) / 2, t)

    derivative = slope(t)
    # Xi(s)=c^-s Gamma(s) A(s), and F'(t)=i Xi'(s). At a zero the
    # derivative of the gamma/conductor prefactor multiplies A(s)=0.
    a_prime = uncomplete(s) * acb(0, -derivative)
    assert not a_prime.contains(0)
    a_twice = uncomplete(2 * s) * completed_complex(2 * s)
    local = acb(2) ** (-s)
    factor = (1 - local + local**2) * (1 - acb(23) ** (-2 * s)) / (1 - local**2)
    l_twice = (2 * s).dirichlet_l(chi)
    # A second evaluation by its finite Hurwitz decomposition checks the
    # numerical normalization of the primitive quadratic character.
    hurwitz = acb(23) ** (-2 * s) * sum(
        chi(r) * (2 * s).zeta(arb(r) / 23) for r in range(1, 23)
    )
    assert l_twice.overlaps(hurwitz) and not l_twice.contains(0)
    return t, factor * a_twice / (s * l_twice * a_prime)


def check_theta_bounds():
    """Elementary constants for the uniform class-number-three theta comparison."""

    def theta_upper(t):
        return 1 + 2 * (-t).exp() / (1 - (-3 * t).exp())

    pi = arb.pi()
    ratio = theta_upper(pi**2 / 4) * theta_upper(pi * arb(3).sqrt() / 2) / arb(2).sqrt()
    assert ratio < arb("0.94")
    assert arb(2).exp() * (theta_upper(arb(4)) * theta_upper(arb(3)) - 1) < arb("1.04")
    assert arb(8).exp() * (theta_upper(arb(8)) ** 2 - 1) < 5
    assert (-arb(3)).exp() * (arb(3) / 2).log() / 4 > 5 * (-arb(8)).exp()


if __name__ == "__main__":
    check_theta_bounds()
    first, second = [
        residue(arb(center))
        for center in (
            "5.115683328815117598553356420378127305401315256275722",
            "7.159262290541703841292827820248017626651901232598883",
        )
    ]
    assert arb("0.06965279230") < abs(first[1]) < arb("0.06965279232")
    assert arb("0.03919417217") < abs(second[1]) < arb("0.03919417223")
    for ordinate, value in (first, second):
        print("Ordinate", ordinate)
        print("Residue of D(s)/s", value)
        print("Absolute value", abs(value))

    # A product of two nonnegative trigonometric polynomials of degree
    # d can be used for simultaneous one-sided bounds if all remaining
    # Fourier modes are regular on the boundary. By real symmetry we
    # check one representative of ±(j,k). At the origin A(1/2)>0.
    degree = 8
    checked = 0
    for j in range(degree + 1):
        for k in range(-degree, degree + 1):
            if (j == 0 and k <= 0) or (j, k) in ((0, 1), (1, 0)):
                continue
            frequency = j * first[0] + k * second[0]
            assert not frequency.contains(0)
            assert not completed_interval(frequency).contains(0), (j, k)
            checked += 1
    assert checked == ((2 * degree + 1) ** 2 - 1) // 2 - 2
    amplitude = 2 * (arb.pi() / (degree + 2)).cos() * (abs(first[1]) + abs(second[1]))
    print("Certified regular nonzero modes up to sign", checked)
    print("Two-frequency one-sided amplitude", amplitude)
    assert amplitude > arb("0.2070")
