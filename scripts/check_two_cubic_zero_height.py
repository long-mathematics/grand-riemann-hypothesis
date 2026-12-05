# /// script
# requires-python = ">=3.10"
# dependencies = ["python-flint==0.9.0"]
# ///
"""Count all zeros of the two cubic Artin factors through height 8192.

The horizontal contour is enclosed independently of the critical-line brackets.
The JSON stores the lower bracket numerators as successive differences: take
prefix sums for each field, then divide by its grid denominator. Each bracket
has width one over that denominator. The SHA-256 digest covers the original
lower numerators packed as unsigned four-byte little-endian integers.
"""
import argparse
import hashlib
import json
from pathlib import Path

from flint import acb, arb, arb_poly, ctx

from check_class_three_zero_height import top_variation
from check_cubic_laguerre_orders import EDGE, PERIOD, fourier_errors
from check_level23_zero_height import integer


def shifted_nodes(conductor, first, second, delta):
    step = 2*arb.pi()/PERIOD
    count = integer((arb(EDGE)/step).ceil())
    root = arb(conductor).sqrt()
    rotation = acb(0, delta).exp()
    nodes, weights = [], []
    for n in range(count+1):
        u = n*step
        w = acb(u, delta)
        tau = acb(0, 1)*u.exp()*rotation/root
        phi = (w/2).exp()*(first*tau).modular_eta()*(second*tau).modular_eta()
        if not n:
            assert phi.imag.contains(0)
        nodes.append(w)
        weights.append(step*phi)
    return nodes, weights


def top_polynomial(height, nodes, weights, delta, error):
    """Enclose exp(pi*T/2) Lambda(1/2+x+iT) on real |x|<=3/2."""
    scale = ((arb.pi()/2-delta)*height).exp()
    largest = (3*abs(nodes[-1])/2).upper()
    # Taylor remainder for e^(w*x) uniform up to x=3/2.
    remainder = 2*scale*sum(abs(v) for v in weights)*largest.exp()
    degree = 0
    while True:
        remainder *= largest/(degree+1)
        if remainder < arb(2)**-130:
            break
        degree += 1
    coefficients = [arb(0) for _ in range(degree+1)]
    for n, (w, weight) in enumerate(zip(nodes, weights)):
        term = weight*acb(0, height*w.real).exp()
        if n:
            term *= 2
        for j in range(degree+1):
            if j:
                term = term*w/j
            coefficients[j] += term.imag if j % 2 else term.real
    even = arb_poly([v*scale for v in coefficients[::2]])
    odd = arb_poly([v*scale for v in coefficients[1::2]])
    ball = arb(0, (error+remainder).upper())

    def top(x):
        return acb(even(x*x)+ball, x*odd(x*x)+ball)

    return top, degree


def bracket_grid(height, grid, weights, delta, error):
    """Interlaced small FFTs keep the peak memory independent of grid."""
    count = height*grid
    signs = bytearray(count+1)
    step = 2*arb.pi()/PERIOD
    delta_norm = arb.pi()/2-delta
    integer_scales = [(delta_norm*t).exp() for t in range(height+1)]
    for offset in range(grid):
        u = arb(offset)/grid
        twist = acb(0, u*step).exp()
        phase = acb(1)
        data = [acb(0)]*PERIOD
        for n, weight in enumerate(weights):
            term = weight*phase
            data[-n % PERIOD] += term
            if n:
                data[n % PERIOD] += term.conjugate()
            phase *= twist
        transform = acb.dft(data)
        offset_scale = (u*delta_norm).exp()
        for t in range(height+(offset == 0)):
            k = t*grid+offset
            value = transform[t].real*integer_scales[t]*offset_scale
            if value > error:
                signs[k] = 1
            elif value < -error:
                signs[k] = 2
            else:
                raise ArithmeticError(f"Unable to enclose critical sign at {k}/{grid}")
    assert all(signs)
    return [j for j in range(count) if signs[j] != signs[j+1]]


def certify(conductor, first, second, height, initial_grid, max_grid):
    pi = arb.pi()
    delta, outer = arb(154)/100, arb(156)/100
    c = 2*pi/arb(conductor).sqrt()
    nodes, weights = shifted_nodes(conductor, first, second, delta)
    # The same error as in the disk |v|<=1 also covers real |v|<=3/2.
    # In the proof, both half-line integrals use y^(|Re v|-1/2) <= y
    # for y>=1; on real v the extra factor arising from Im v is one.
    error = fourier_errors(c, delta, outer, height)
    assert error < arb("1e-80")
    top, degree = top_polynomial(height, nodes, weights, delta, error)
    variation, at_right, panels = top_variation(top)
    arch = acb(2, height).lgamma().imag-height*c.log()
    assert 2*arb(2).zeta().log() < pi/2
    euler = at_right*acb(0, -arch).exp()
    assert euler.real > 0
    number = (arch+euler.arg()+variation)/pi
    count = integer(number)
    print(f"D={conductor}: contour counts {count}; testing signed grids", flush=True)
    grid = initial_grid
    while True:
        brackets = bracket_grid(height, grid, weights, delta, error)
        print(f"D={conductor}: grid 1/{grid} gives {len(brackets)} sign pairs", flush=True)
        if len(brackets) == count:
            break
        if len(brackets) > count or grid*2 > max_grid:
            raise ArithmeticError("Critical-line brackets do not exhaust the contour count")
        grid *= 2

    if conductor == 23 and grid == 64 and height >= 4096:
        # Compare only after the new contour count and brackets are complete.
        directory = Path(__file__).resolve().parents[1]/"output"
        previous = json.loads((directory/"level23_zeros_4096.json").read_text())
        prefix = [[k, k+1] for k in brackets if k < 4096*grid]
        assert previous["height"] == 4096 and previous["grid_denominator"] == grid
        assert len(prefix) == 9188 and prefix == previous["bracket_numerators"]
        print("D=23: all 9188 earlier brackets through 4096 agree", flush=True)
    digest = hashlib.sha256(b"".join(k.to_bytes(4, "little") for k in brackets))
    return {
        "conductor": conductor, "height": height, "positive_zeros": count,
        "grid_denominator": grid, "precision_bits": ctx.prec,
        "fourier_period": PERIOD, "nonnegative_quadrature_nodes": len(nodes),
        "top_taylor_degree": degree, "top_edge_panels": panels,
        "normalized_quadrature_error_upper": error.upper().str(15),
        "count_interval": number.str(25), "right_arch_angle": arch.str(22),
        "right_euler_angle": euler.arg().str(22),
        "top_half_angle": variation.str(22),
        "brackets_sha256": digest.hexdigest(),
        "bracket_lower_deltas": [k-(brackets[j-1] if j else 0)
                                 for j, k in enumerate(brackets)],
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--height", type=int, default=8192)
    ap.add_argument("--grid", type=int, default=32)
    ap.add_argument("--max-grid", type=int, default=256)
    ap.add_argument("--conductor", type=int, choices=(23, 108))
    ap.add_argument("--json", type=Path)
    args = ap.parse_args()
    if not (4 <= args.height <= 8192 and 4 <= args.grid <= args.max_grid):
        raise ValueError("Require 4<=height<=8192 and 4<=grid<=max-grid")
    ctx.prec = 512
    fields = ((23, 1, 23), (108, 6, 18))
    results = [certify(*field, args.height, args.grid, args.max_grid)
               for field in fields if args.conductor in (None, field[0])]
    if args.json:
        lines = [json.dumps(result, separators=(",", ":")) for result in results]
        args.json.write_text("[\n"+",\n".join(lines)+"\n]\n")
    for result in results:
        print(json.dumps({k: v for k, v in result.items() if k != "bracket_lower_deltas"},
                         indent=2))


if __name__ == "__main__":
    main()
