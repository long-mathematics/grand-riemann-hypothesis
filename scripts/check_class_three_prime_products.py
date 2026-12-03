# /// script
# requires-python = ">=3.10"
# dependencies = ["python-flint==0.9.0"]
# ///
"""Enclose Nicolas zero masses, cubic residues and sextic prime witnesses.

Run from the repository with uv run scripts/check_class_three_prime_products.py.
The two high-phase checks also need PARI/GP's gp executable to suggest starting
points. Arb independently certifies their signs. Use --skip-phases to run the
mass and finite prime checks alone. All sign checks use Arb intervals. Each reported decimal in the paper's table
is certified by rounding the corresponding ball to six decimal places.
"""

import argparse
import json
import subprocess
from decimal import Decimal
from fractions import Fraction

from flint import acb, acb_poly, acb_series, arb, ctx, dirichlet_char

from check_class_three_zero_height import DISCRIMINANTS, fourier_nodes, reduced_forms, theta_coefficients
from check_level23_marked_transfer import prime_sieve


# One rational cutoff for each strict sextic sign certificate.
WITNESSES = {83: 2399, 107: 29, 139: 41, 211: 59, 283: 83, 307: 89,
             331: 113, 379: 137, 499: 3719, 547: 179, 643: 9151,
             883: 38833, 907: 193247}


def cubic_invariants(d, coefficients):
    """Evaluate A(1)=c Ξ(1) and 2Ξ'(1)/Ξ(1) via Fricke reflection."""
    cutoff = len(coefficients) - 1
    upper = 230
    c = 2*arb.pi()/arb(d).sqrt()
    q = (-c).exp()
    poly = acb_poly(coefficients)
    # Both weights are <=2y on y>=1. Integrate the bound n*2y*exp(-cny)
    # for each omitted coefficient and sum the geometric majorant over n.
    coeff_tail = 2/c*(1 + 1/(c*(cutoff + 1)))*q**(cutoff + 1)/(1 - q)
    # Sum n exp(-cny) = exp(-cy)/(1-exp(-cy))² and integrate over y>=upper.
    y_tail = 2*(upper/c + 1/c**2)*(-c*upper).exp()/(1 - q)**2
    error = arb(0, (coeff_tail + y_tail).upper())
    values = []
    for derivative in (False, True):
        def integrand(y, analytic):
            if derivative:
                weight = (1 - 1/y)*y.log(analytic=analytic)
            else:
                weight = 1 + 1/y
            return weight * poly((-c*y).exp())
        integral = acb.integral(integrand, 1, upper, abs_tol=arb("1e-24"),
                                rel_tol=arb("1e-24"))
        assert integral.imag.contains(0)
        values.append(integral.real + error)
    assert values[0] > 0
    return c*values[0], 2*values[1]/values[0]


def quadratic_mass(d):
    """Odd primitive quadratic Dirichlet character and its derivative at one."""
    char = dirichlet_char(d, d-1)
    assert char.order() == 2 and char.is_primitive()
    series = acb_series([1, 1], 2).dirichlet_l(char)
    ratio = series[1] / series[0]
    assert ratio.imag.contains(0)
    return (arb(d)/arb.pi()).log() - arb.const_euler() + 2*ratio.real


def sextic_witness(d, x, coefficients, mass):
    """Evaluate the explicit kernel using the Euler factors of ζ_H."""
    prime = prime_sieve(x)
    t = arb(0)
    for p in range(2, x + 1):
        if not prime[p]:
            continue
        if p == d:
            # Inertia is a transposition, equal to its own normalizer in S3.
            step, coefficient = p, 3
        else:
            degree = {2: 1, -1: 3, 0: 2}[coefficients[p]]
            step, coefficient = p**degree, 6
        if step > x:
            continue
        power = step
        weight = arb(0)
        while power <= x:
            weight += arb(x)/power - 1
            power *= step
        t += coefficient*arb(p).log()*weight
    y = arb(x)
    euler_kronecker = ((mass - 2 - 3*arb(d).log()
                       + 6*(arb.const_euler() + (2*arb.pi()).log())) / 2)
    value = (t - y*y.log() + (1 + euler_kronecker)*(y - 1) - 2*y.log()
             + mass + 3*(y - 1)*(-1/y).log1p())
    return value / y.sqrt()


def rounded(value, places):
    scale = 10**places
    unit = (value*scale + arb(1)/2).floor().unique_fmpz()
    if unit is None:
        raise ArithmeticError(f"Uncertain decimal rounding at {value}")
    sign = "-" if unit < 0 else ""
    integer, fractional = divmod(abs(int(unit)), scale)
    return f"{sign}{integer}.{fractional:0{places}d}"


# Candidate phases located by inhomogeneous lattice reduction. Verification only
# uses these integers, the total mass and disjoint certified zero brackets.
PHASE_CASES = {
    59: ("x^3+2*x-1", 68,
         58661381482600567455331816463879406449761312804009493927724823268513668791802136666),
    211: ("x^3-2*x-3", 65, 4593262),
}


def candidate_ordinates(d, polynomial, height):
    """PARI's guesses have no role until the independent Arb signs verify them."""
    commands = f"""
default(parisize,300000000);
default(realprecision,125);
B=lfundiv(lfuncreate({polynomial}),lfuncreate(1));
print(lfunzeros(lfuncreate(znchar(-{d})),{height}));
print(lfunzeros(B,{height}));
print(lfunzeros(1,{height}));
"""
    result = subprocess.run(["gp", "-q", "-f"], input=commands, text=True,
                            capture_output=True, check=True)
    rows = [json.loads(line, parse_float=Decimal) for line in result.stdout.splitlines()]
    if len(rows) != 3:
        raise ArithmeticError(f"Unexpected GP output for discriminant -{d}")
    return rows


def phase_witness(d, mass):
    polynomial, height, multiplier = PHASE_CASES[d]
    candidates = candidate_ordinates(d, polynomial, height)
    # The imported Poisson certificate at height 128 applies to each endpoint
    # here. All endpoints lie below 69. We evaluate the individual transforms
    # directly; neither a phase interpolation nor an FFT sign is used.
    locations, weights, error, _, _ = fourier_nodes(d, 128, 4, reduced_forms(d))
    error_ball = arb(0, error.upper())
    char = dirichlet_char(d, d - 1)

    def hardy(t, factor):
        if factor == "cubic":
            real = sum(w*(v*t).cos() for w, v in zip(weights[1:], locations[1:]))
            return weights[0] + 2*real + error_ball
        s = acb(arb(1)/2, t)
        if factor == "quadratic":
            a = (s + 1)/2
            value = ((d/arb.pi()).log()*a).exp()*a.gamma()*s.dirichlet_l(char)
        else:
            a = s/2
            value = (-arb.pi().log()*a).exp()*a.gamma()*s.zeta()
        assert value.imag.contains(0)
        return value.real

    scale = 10**(len(str(multiplier)) + 12)
    upper = mass
    phase = 2*arb.pi()*multiplier
    cardinalities = []
    for factor, raw in zip(("quadratic", "cubic", "zeta"), candidates):
        previous = 0
        for candidate in raw:
            center = round(Fraction(candidate)*scale)
            assert previous < center - 1 and center + 1 < 69*scale
            previous = center + 1
            lo, hi = arb(center-1)/scale, arb(center+1)/scale
            assert hardy(lo, factor)*hardy(hi, factor) < 0
            gamma = lo.union(hi)
            pair_weight = 4 if factor == "cubic" else 2
            upper -= pair_weight*(1 - (phase*gamma).cos())/(arb(1)/4 + gamma**2)
        cardinalities.append(len(raw))
    threshold = arb("-2.0106") if d == 59 else arb("-4.1672")
    assert upper < threshold
    print(f"d={d}: {cardinalities} disjoint brackets by factor; K_H(2πm) <= {upper}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--skip-phases", action="store_true",
                        help="check the table without running the separate GP/Arb phase checks")
    args = parser.parse_args()
    ctx.prec = 140
    phase_masses = {}
    rational_mass = 2 + arb.const_euler() - (4*arb.pi()).log()
    print("d  residue_E  S_A  S_E  S_H  witness_x  K_H(log x)")
    for d in DISCRIMINANTS:
        x = WITNESSES.get(d)
        coefficients = theta_coefficients(reduced_forms(d), max(x or 0, 230))
        residue, hecke_mass = cubic_invariants(d, coefficients[:231])
        cubic_mass = rational_mass + hecke_mass
        sextic_mass = cubic_mass + hecke_mass + quadratic_mass(d)
        if d in PHASE_CASES:
            phase_masses[d] = sextic_mass
        assert cubic_mass < arb("1.64829987")
        if d <= 31:
            assert sextic_mass < 2
        else:
            assert sextic_mass > 2
        if d <= 107:
            assert sextic_mass < 4
        else:
            assert sextic_mass > 4
        row = [rounded(value, 6) for value in (residue, hecke_mass, cubic_mass, sextic_mass)]
        if x:
            k = sextic_witness(d, x, coefficients, sextic_mass)
            assert k < (-4 if d >= 283 else -2)
            row.extend([str(x), rounded(k, 6)])
        else:
            row.extend(["-", "-"])
        print(d, *row)
    if not args.skip_phases:
        ctx.prec = 650
        for d, mass in phase_masses.items():
            phase_witness(d, mass)


if __name__ == "__main__":
    main()
