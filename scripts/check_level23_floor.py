# /// script
# requires-python = ">=3.10"
# dependencies = ["python-flint==0.9.0"]
# ///
"""Enclose the archimedean constant in the level-23 liminf alternative."""
from math import comb, factorial

from flint import acb, arb, ctx

ctx.prec = 160
h = arb(2).log() / 16
scale = 2 * h * factorial(7)


def spline_coefficients(cell):
    """Integer coefficients of 2h 7! g(2hy) on cell <= y <= cell+1."""
    return [
        (-1)**j * comb(7, j) * sum(
            (-1)**k * comb(8, k) * (4-k)**(7-j) for k in range(4-cell)
        )
        for j in range(8)
    ]


def evaluate(coefficients, z):
    value = acb(0)
    for coefficient in reversed(coefficients):
        value = value * z + coefficient
    return value


def integrate_cell(cell, constant):
    delta = [-v for v in spline_coefficients(cell)]
    delta[0] += constant
    if cell == 0:
        assert delta[0] == 0

    def integrand(y, analytic):
        # Each polynomial piece extends meromorphically; sinc removes the
        # endpoint singularity. Arb detects complex boxes meeting a pole.
        quotient = evaluate(delta[1:], y) if cell == 0 else evaluate(delta, y) / y
        return 2 * quotient / (scale * (acb(0, 1)*h*y).sinc())

    return acb.integral(integrand, cell, cell+1)


def main():
    constant = spline_coefficients(0)[0]
    g0 = constant / scale
    gamma_scalar = (arb(23).log() - 2*arb.const_euler()
                    - 6*arb(2).log() - 2*arb.pi().log())
    integral = sum(integrate_cell(cell, constant) for cell in range(4))
    tail = -2*g0*(2*h).tanh().log()
    mass = gamma_scalar*g0 + integral.real + tail
    finite_alternative = -mass - arb(1)/2
    if not (arb("-19.512122718543") < finite_alternative < arb("-19.512122718542")):
        raise ArithmeticError(f"Failed to certify the finite alternative: {finite_alternative}")
    print("Certified -19.512122718543 < finite alternative < -19.512122718542.")
    print("The enclosure computes the constant. Selecting this alternative is equivalent to RH.")


if __name__ == "__main__":
    main()
