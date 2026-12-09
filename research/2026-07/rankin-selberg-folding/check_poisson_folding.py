"""Compare both expressions for the complex-place kernel in the July draft."""
from cmath import exp
from math import pi, sin, sinh


def kernels(t, parameters, samples=2048):
    r = exp(-t/2).real
    scale = 1/(2*sinh(t/2))
    expanded = sum(exp(-1j*(u-v)*t)*r**abs(m-n)
                   for m, u in parameters for n, v in parameters)
    integral = 0
    for k in range(samples):
        theta = 2*pi*k/samples
        poisson = (1-r*r)/((1-r)**2 + 4*r*sin(theta/2)**2)
        character = sum(exp(1j*(m*theta-u*t)) for m, u in parameters)
        integral += poisson*abs(character)**2
    return scale*expanded, scale*integral/samples


if __name__ == "__main__":
    examples = [[(0, 0)], [(2, 1), (-2, -1)],
                [(0, 1), (3, 2), (3, -0.5), (-1, 0)]]
    for params in examples:
        for t in (0.1, 0.5, 1, 3, 8):
            algebraic, quadrature = kernels(t, params)
            assert abs(algebraic.imag) < 1e-11
            assert quadrature >= 0
            assert abs(algebraic-quadrature) < 1e-11*max(1, quadrature)
    print("15 complex-place kernel comparisons passed")
