# /// script
# requires-python = ">=3.10"
# dependencies = ["python-flint==0.9.0"]
# ///
"""Count zeros of L(s, eta(6z) eta(18z)) in 0 < Im(s) <= T.

Run 'make level108-check' from the repository root to reproduce T=512.
Each stored pair [a,b] brackets a simple zero with ordinate in (a/grid,b/grid).
The zeros belong to the degree-two Artin factor of the splitting field of
x^3-2. Its exponent in the field's Dedekind zeta function is two.

Adapted from Long Mathematics' scripts/check_level23_zero_height.py at
grand-riemann-hypothesis revision 0d033655f99fcf93ecf8c9ce3098ed4eca1fca0f.
For level 108 the Mellin kernel is exp(u/2) eta(i exp(u)/sqrt(3))
eta(i sqrt(3) exp(u)). The eta transformation makes this an even function.
Its positivity implies strict positivity of the completion on the real axis.
The Euler factors have at most two eigenvalues of modulus at most one,
so |a_n| <= tau(n) <= n and |Im log L(2+it)| <= 2 log zeta(2) < pi/2.
These facts justify the quadrature bounds and the continuous Euler argument.
The contour count uses conjugation and the functional equation to recover
the whole rectangle from the right edge and half of the top edge.
"""
import argparse
import json
from fractions import Fraction
from pathlib import Path

from flint import acb, arb, ctx


def exact(q):
    return arb(q.numerator) / q.denominator


def integer(value):
    v = value.unique_fmpz()
    if v is None:
        raise ArithmeticError(f"Could not isolate an integer: {value}")
    return int(v)


def certify(height, grid):
    if not __debug__:
        raise RuntimeError("Enable Python assertions for the enclosure checks")
    if height < 4 or grid < 4:
        raise ValueError("height and grid must be integers at least four")
    ctx.prec = (5 * height + 1) // 2 + 192
    pi = arb.pi()
    m = 1 << (3 * height + 96).bit_length()
    step = 2 * pi / m
    conductor_root = arb(108).sqrt()
    c = 2*pi/conductor_root
    b = integer((arb(4*height+256)/c).log().ceil())
    jmax = integer((arb(b) / step).ceil())
    assert jmax * step >= b
    if 2 * jmax >= m * grid:
        raise ValueError("Increase the grid parameter to fit all Fourier samples")
    scale = arb(3).sqrt()
    nodes, weights = [], []
    for j in range(jmax + 1):
        u = j * step
        y = u.exp()
        eta1 = acb(0, y / scale).modular_eta()
        eta2 = acb(0, y * scale).modular_eta()
        w = step * (u / 2).exp() * eta1.real * eta2.real
        assert w > 0
        nodes.append(u)
        weights.append(w)
    # Same bound for every |Re(s)-1/2| <= 3/2 and |Im(s)| <= height.
    # For F(s) = (sqrt(108)/(2pi))^s Gamma(s)L(f,s): shift log y
    # by +/-i, use Fricke reflection and |a_n| <= n on both tails.
    # The resulting uniform bound is |F(sigma+it)| <= 20000 exp(-|t|).
    small = arb(".11")
    assert c*arb(1).cos() > small
    assert 2/(1-(-small).exp())**2/small**2 < 20000
    alias = 40000*arb(height).exp()/(arb(m).exp()-1)
    # Bound the omitted sum by the integral of its decreasing majorant.
    x = c*arb(b).exp()
    assert x > 2
    tail = 2*(1+x)*(-x).exp()/(c*(1-(-c).exp()))**2
    quadrature_error = alias + tail

    # At times k/grid the symmetric trapezoidal rule is a padded DFT.
    size = m * grid
    samples = [acb(0)] * size
    samples[0] = acb(weights[0])
    for j in range(1, jmax + 1):
        samples[j] = samples[-j] = acb(weights[j])
    transform = acb.dft(samples)
    critical_error = arb(0, quadrature_error)
    brackets = []
    previous = 0
    for k in range(height * grid + 1):
        interval = transform[k].real + critical_error
        sgn = 1 if interval > 0 else -1 if interval < 0 else 0
        if not sgn:
            raise ArithmeticError(f"Indeterminate critical-line sign at {k}/{grid}")
        if previous and sgn != previous:
            brackets.append([k - 1, k])
        previous = sgn

    # Uniform polynomial enclosure of exp(pi*T/2) Lambda(1/2+x+i*T).
    rescale = (pi * height / 2).exp()
    mass = 2 * sum(weights) - weights[0]
    w = 3 * nodes[-1] / 2
    discarded = mass * rescale * w.exp()
    degree = 0
    while True:
        discarded *= w / (degree + 1)
        if discarded < arb(2) ** -100:
            break
        degree += 1
    # The next unused Taylor term is of degree degree+1.
    top_error = rescale * quadrature_error + discarded
    assert top_error < arb(2) ** -80
    coeffs = [arb(0) for _ in range(degree + 1)]
    coeffs[0] = rescale * weights[0]
    for j in range(1, jmax + 1):
        u = nodes[j]
        sin, cos = (height * u).sin_cos()
        a = 2 * rescale * weights[j]
        even, odd = a * cos, a * sin * u
        u2 = u * u
        for k in range(0, degree + 1, 2):
            coeffs[k] += even
            if k + 1 <= degree:
                coeffs[k + 1] += odd
            even = even * u2 / ((k + 1) * (k + 2))
            odd = odd * u2 / ((k + 2) * (k + 3))

    # Even powers are real and odd powers are imaginary.
    top_ball = arb(0, top_error)
    def top(x):
        even, odd = arb(0), arb(0)
        x2 = x*x
        for c in reversed(coeffs[::2]):
            even = even*x2 + c
        for c in reversed(coeffs[1::2]):
            odd = odd*x2 + c
        return acb(even + top_ball, odd*x + top_ball)

    endpoints = {}
    def top_point(x):
        if x not in endpoints:
            endpoints[x] = top(exact(x))
        return endpoints[x]

    panels = []
    def variation(left, right):
        # The top is traversed from right to left.
        mid = (left + right) / 2
        x = arb(exact(mid), exact((right-left)/2))
        image = top(x)
        if (image.real > 0 or image.real < 0 or
                image.imag > 0 or image.imag < 0):
            panels.append((left, right))
            return (top_point(left) / top_point(right)).arg()
        if right-left < Fraction(1, 1 << 32):
            raise ArithmeticError("Unable to exclude a zero on the top edge")
        return variation(mid, right) + variation(left, mid)

    left, right = Fraction(0), Fraction(3, 2)
    top_variation = variation(left, right)
    arch_angle = acb(2, height).lgamma().imag + height * (conductor_root/(2*pi)).log()
    at_right = top_point(right) * acb(0, -arch_angle).exp()
    assert 2 * arb(2).zeta().log() < pi / 2
    assert at_right.real > 0
    count_ball = (arch_angle + at_right.arg() + top_variation)/pi
    count = integer(count_ball)
    if len(brackets) != count:
        raise ArithmeticError(f"{len(brackets)} brackets versus contour count {count}")
    return {
        'newform': '108.1.c.a',
        'height': height, 'grid_denominator': grid, 'positive_zeros': count,
        'working_precision_bits': ctx.prec, 'Fourier_period_parameter': m,
        'positive_quadrature_nodes': jmax, 'degree_top_polynomial': degree,
        'top_edge_panels': len(panels),
        'count_interval': count_ball.str(24),
        'argument_right_archimedean': arch_angle.str(18),
        'argument_right_euler_part': at_right.arg().str(18),
        'upper_half_edge_argument_change': top_variation.str(18),
        'bracket_numerators': brackets,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--height', type=int, default=512)
    parser.add_argument('--grid', type=int, default=64)
    parser.add_argument('--json', type=Path)
    parser.add_argument('--verify-json', type=Path,
                        help='compare the recomputed zero brackets with a saved certificate')
    args = parser.parse_args()
    result = certify(args.height, args.grid)
    if args.verify_json:
        saved = json.loads(args.verify_json.read_text())
        for field in ('newform', 'height', 'grid_denominator', 'positive_zeros',
                      'bracket_numerators'):
            if saved[field] != result[field]:
                raise ArithmeticError(f"Certificate mismatch in {field}")
    if args.json:
        args.json.write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps({k:v for k,v in result.items() if k != 'bracket_numerators'}, indent=2))
