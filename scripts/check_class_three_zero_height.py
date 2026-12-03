# /// script
# requires-python = ">=3.10"
# dependencies = ["python-flint==0.9.0"]
# ///
"""Count every zero through one height for the sixteen class-number-three fields.

The positive critical zeros are isolated by exact-grid sign pairs. The argument
principle counts the entire critical strip independently. All analytic errors
are enclosed in Arb; discriminants are absolute values of fundamental ones.
Reproduce the committed certificate from the repository root with
    uv run scripts/check_class_three_zero_height.py --workers 8 --json build/class_three_zeros.json
The worker count affects only runtime. The list of 16 is complete by Watkins,
Math. Comp. 73 (2004), 907--938; formula (8) of level23_primitive_parity.tex
supplies positivity along the real edge. On the top edge the functional
equation reflects the two half-edges. On the vertical sides conjugation and
reflection identify the changes, hence (right variation + top half)/pi
counts all positive-height zeros in the full strip with multiplicity.
"""
import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from math import gcd, isqrt
from pathlib import Path

from flint import acb, arb, arb_poly, ctx

from check_level23_zero_height import exact, integer

DISCRIMINANTS = (23, 31, 59, 83, 107, 139, 211, 283,
                  307, 331, 379, 499, 547, 643, 883, 907)


def reduced_forms(d):
    forms = []
    for a in range(1, isqrt(d//3)+1):
        for b in range(-a, a+1):
            c, rem = divmod(b*b+d, 4*a)
            if rem or c < a or gcd(gcd(a, b), c) != 1:
                continue
            if (abs(b) == a or c == a) and b < 0:
                continue
            forms.append((a, b, c))
    assert len(forms) == 3 and forms[0][0] == 1
    a, b, c = forms[1]
    assert forms[2] == (a, -b, c)
    return forms


def representations(form, limit):
    a, b, c = form
    d = 4*a*c-b*b
    counts = [0]*(limit+1)
    # 4aQ=(2au+bv)^2+dv^2. Both signs of both integer coordinates are counted.
    radius = isqrt(4*a*limit//d)
    for v in range(-radius, radius+1):
        span = isqrt(4*a*limit-d*v*v)
        left, right = -((b*v+span)//(2*a)), (span-b*v)//(2*a)
        n = a*left*left+b*v*left+c*v*v
        inc = a*(2*left+1)+b*v
        for _ in range(left, right+1):
            counts[n] += 1
            n += inc
            inc += 2*a
    return counts


def theta_coefficients(forms, limit):
    principal, other = [representations(q, limit) for q in forms[:2]]
    diff = [x-y for x, y in zip(principal, other)]
    assert all(v % 2 == 0 for v in diff)
    coeff = [v//2 for v in diff]
    assert coeff[:2] == [0, 1]
    assert all(abs(v) <= n for n, v in enumerate(coeff))
    return coeff


def fourier_nodes(d, height, grid, forms):
    pi = arb.pi()
    c = 2*pi/arb(d).sqrt()
    period = 1 << (3*height+96).bit_length()
    step = 2*pi/period
    budget = 4*height+256
    limit = integer((arb(budget)/c).ceil())
    coeffs = theta_coefficients(forms, limit)
    # Halve polynomial length when the Mellin spatial coordinate doubles.
    lengths = [limit]
    while lengths[-1] > 8:
        lengths.append((lengths[-1]+1)//2)
    polys = {n: arb_poly(coeffs[:n+1]) for n in lengths}

    edge = integer((arb(budget)/c).log().ceil())
    nodes = integer((arb(edge)/step).ceil())
    assert nodes*step >= edge and 2*nodes < period*grid
    values, locations = [], []
    for j in range(nodes+1):
        v = step*j
        y = v.exp()
        # A shorter cutoff is optional; each one has its own rigorous error.
        terms = next((n for n in reversed(lengths) if c*y*n >= budget), limit)
        q = (-c*y).exp()
        first = terms+1
        tail = (-c*y*first).exp()*(first/(1-q)+q/(1-q)**2)
        theta = polys[terms](q)+arb(0, tail.upper())
        w = step*(v/2).exp()*theta
        assert w > 0
        locations.append(v)
        values.append(w)

    # |Xi(sigma+it)| <= 20000 exp(-|t|) on -1<=sigma<=2. Translate the
    # Mellin line by +/-i; Fricke handles its negative half and |a_n|<=n
    # gives the bound 2/(1-exp(-q))^2 * int_1^infty r exp(-qr)dr.
    little = arb(".11")
    assert c*arb(1).cos() > little
    assert 2/(1-(-little).exp())**2/little**2 < 20000
    alias = 40000*arb(height).exp()/(arb(period).exp()-1)
    # Monotonicity beyond edge bounds the tail sum by the integral from
    # edge of 2 (1-exp(-c))^-2 exp(2v-c exp(v)) dv.
    x = c*arb(edge).exp()
    assert x > 2
    tail = 2*(1+x)*(-x).exp()/(c*(1-(-c).exp()))**2
    return locations, values, alias+tail, period, limit


def top_curve(height, locations, weights, error):
    # Symmetry makes the even Taylor coefficients real and the odd ones
    # imaginary. Rescaling keeps the top argument well-conditioned.
    rescale = (arb.pi()*height/2).exp()
    r = 3*locations[-1]/2
    remainder = (2*sum(weights)-weights[0])*rescale*r.exp()
    degree = 0
    while True:
        remainder *= r/(degree+1)
        if remainder < arb(2)**-100:
            break
        degree += 1
    ball = arb(0, (rescale*error+remainder).upper())
    assert ball.rad() < arb(2)**-80
    coeff = [arb(0) for _ in range(degree+1)]
    coeff[0] = rescale*weights[0]
    for v, w in zip(locations[1:], weights[1:]):
        si, co = (height*v).sin_cos()
        base = 2*rescale*w
        even, odd = base*co, base*si*v
        v2 = v*v
        for k in range(0, degree+1, 2):
            coeff[k] += even
            if k+1 <= degree:
                coeff[k+1] += odd
            even = even*v2/((k+1)*(k+2))
            odd = odd*v2/((k+2)*(k+3))
    even, odd = arb_poly(coeff[::2]), arb_poly(coeff[1::2])

    def value(x):
        return acb(even(x*x)+ball, x*odd(x*x)+ball)

    return value, degree


def top_variation(value):
    cache = {}
    panels = 0

    def endpoint(q):
        if q not in cache:
            cache[q] = value(exact(q))
        return cache[q]

    def traverse(left, right):
        nonlocal panels
        mid = (left+right)/2
        point = value(arb(exact(mid), exact((right-left)/2)))
        if (point.real > 0 or point.real < 0 or point.imag > 0 or point.imag < 0):
            panels += 1
            # The entire image is in a half-plane, hence the principal
            # argument of the quotient is the actual right-to-left change.
            return (endpoint(left)/endpoint(right)).arg()
        if right-left < Fraction(1, 1 << 32):
            raise ArithmeticError("Cannot exclude a zero on the top of the rectangle")
        return traverse(mid, right)+traverse(left, mid)

    right = Fraction(3, 2)
    return traverse(Fraction(0), right), endpoint(right), panels


def line_brackets(weights, period, grid, height, error, d):
    size = period*grid
    data = [acb(0)]*size
    data[0] = acb(weights[0])
    for j in range(1, len(weights)):
        data[j] = data[-j] = acb(weights[j])
    transform = acb.dft(data)
    brackets = []
    old = 0
    err = arb(0, error.upper())
    for j in range(height*grid+1):
        value = transform[j].real+err
        sign = 1 if value > 0 else -1 if value < 0 else 0
        if not sign:
            raise ArithmeticError(f"Indeterminate critical sign d={d}, t={j}/{grid}")
        if old and sign != old:
            brackets.append([j-1, j])
        old = sign
    return brackets


def certify(job):
    d, height, grid = job
    ctx.prec = (5*height+1)//2+192
    forms = reduced_forms(d)
    nodes, weights, error, period, limit = fourier_nodes(d, height, grid, forms)
    top, degree = top_curve(height, nodes, weights, error)
    variation, right, panels = top_variation(top)
    arch = acb(2, height).lgamma().imag+height*(arb(d).sqrt()/(2*arb.pi())).log()
    # log A(2+it) is its Euler branch and |Im log A| <= 2 log zeta(2) < pi/2.
    # The real (bottom) edge is positive by the class theta comparison.
    assert 2*arb(2).zeta().log() < arb.pi()/2
    euler = right*acb(0, -arch).exp()
    assert euler.real > 0
    count_ball = (arch+euler.arg()+variation)/arb.pi()
    count = integer(count_ball)
    initial_grid = grid
    while True:
        brackets = line_brackets(weights, period, grid, height, error, d)
        if len(brackets) == count:
            break
        if len(brackets) > count or grid >= initial_grid*8:
            raise ArithmeticError(f"d={d}: {len(brackets)} sign pairs, contour count {count}")
        grid *= 2
    return {"discriminant": -d, "nonprincipal_form": forms[1], "dft_grid": grid,
            "positive_zeros": count, "theta_coefficient_bound": limit,
            "working_precision_bits": ctx.prec, "fourier_period": period,
            "positive_quadrature_nodes": len(nodes)-1, "degree_top_polynomial": degree,
            "top_edge_panels": panels, "count_interval": count_ball.str(24),
            "bracket_numerators": brackets}


def bessel_bounds(field, grid):
    """Upper bounds at critical-line zeros of B=1, also for the square test and real tilts."""
    ctx.prec = 128
    d = -field["discriminant"]
    ordinates = [arb(a)/grid for a, _ in field["bracket_numerators"] if a < 24*grid]
    mass = 6+arb(d).log()
    denom = arb(2).bessel_k(0)
    bounds = {}
    for k, u, key, ceiling in [(1, 0, "prime", ".038"), (1, arb(".75"), "prime_tilt", ".190"),
                               (2, 0, "square", "1.121"), (2, arb(".75"), "square_tilt", "5.595")]:
        # |M(1/(2k)-1/2-u+it/k)| <= K0(c cosh(t/k))/K0(2). The maximum
        # over 0<=tilt<=u is at u. This positive-real function decreases in |t|.
        c = 2*(arb(1)/(2*k)-arb(".5")-u).cos()
        finite = 2*sum((c*(t/k).cosh()).bessel_k(0)/denom for t in ordinates)
        # Also cover all other verified ordinates above 24, via the global
        # reciprocal mass counted with both signs. For height >=24 and RH the
        # same tail covers absolutely every remaining ordinate. For T>=24 the logarithmic
        # derivative of (1+T²) exp(-c cosh(T/k)) is strictly negative.
        assert c*(arb(24)/k).sinh()/k > 1
        x = c*(arb(24)/k).cosh()
        assert x > 1 and (arb.pi()/2).sqrt()/denom < 12
        tail = mass*(1+24**2)*12*(-x).exp()
        assert tail < arb("1e-30")
        assert finite+tail < arb(ceiling)
        # Store an outward-rounded integer number of units of 10^(-12).
        scaled = ((finite+tail).upper()*10**12).ceil().unique_fmpz()
        if scaled is None:
            raise ArithmeticError("Cannot round the Bessel upper bound")
        bounds[key] = int(scaled)
    return bounds


def finalize(result):
    grid = result["grid_denominator"]
    for f in result["fields"]:
        f["bessel_upper_units_1e-12"] = bessel_bounds(f, grid)
    # Parallel independent level-23 eta-product verifier as a cross-check.
    other = Path(__file__).resolve().parents[1]/"output"/"level23_zeros_4096.json"
    if result["height"] <= 4096:
        eta = json.loads(other.read_text())
        assert eta["height"] == 4096 and eta["grid_denominator"] == 64
        expected = [pair for pair in eta["bracket_numerators"] if pair[1] <= result["height"]*64]
        observed = result["fields"][0]["bracket_numerators"]
        assert len(observed) == len(expected)
        assert all(max(64*a,grid*c) < min(64*b,grid*d)
                   for (a,b),(c,d) in zip(observed,expected))


def save(result, path):
    """Use rows of exact endpoint pairs to keep the published JSON compact."""
    lines = ["{", f'  "height": {result["height"]},',
             f'  "grid_denominator": {result["grid_denominator"]},', '  "fields": [']
    fields = result["fields"]
    for i, field in enumerate(fields):
        lines.append("    {")
        for key, value in field.items():
            if key != "bracket_numerators":
                lines.append("      "+json.dumps(key)+": "+json.dumps(value)+",")
        lines.append('      "bracket_numerators": [')
        pairs = field["bracket_numerators"]
        for j in range(0, len(pairs), 10):
            row = ",".join(json.dumps(pair, separators=(",", ":")) for pair in pairs[j:j+10])
            lines.append("        "+row+("," if j+10 < len(pairs) else ""))
        lines.extend(["      ]", "    }"+("," if i+1 < len(fields) else "")])
    lines.extend(["  ]", "}"])
    path.write_text("\n".join(lines)+"\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--height", type=int, default=2048)
    parser.add_argument("--grid", type=int, default=64)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--json", type=Path)
    args = parser.parse_args()
    if args.height < 4 or args.grid < 4 or args.workers < 1:
        parser.error("height and grid must be at least four; workers must be positive")
    jobs = [(d, args.height, args.grid) for d in DISCRIMINANTS]
    if args.workers == 1:
        fields = [certify(job) for job in jobs]
    else:
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            fields = list(pool.map(certify, jobs))
    grid = max(f["dft_grid"] for f in fields)
    for f in fields:
        multiplier = grid//f["dft_grid"]
        f["bracket_numerators"] = [[a*multiplier,b*multiplier] for a,b in f["bracket_numerators"]]
    result = {"height": args.height, "grid_denominator": grid, "fields": fields}
    finalize(result)
    if args.json:
        save(result, args.json)
    for f in fields:
        print(f'{f["discriminant"]:5}: {f["positive_zeros"]} simple positive zeros')
    print("Total:", sum(f["positive_zeros"] for f in fields), flush=True)


if __name__ == "__main__":
    main()
