# /// script
# requires-python = ">=3.10"
# dependencies = ["python-flint==0.9.0"]
# ///
"""Enclose the first midpoint-mark residues and their two-frequency oscillation bound."""

import json
from pathlib import Path

from flint import acb, acb_poly, arb, ctx

from check_critical_zero import coefficients, completed, cutoff, scale
from check_level23_parity_residue import completed_interval, slope, uncomplete


def fourier_derivative(ordinate):
    """Differentiate the symmetric Fricke integral in the ordinate variable."""
    upper = 100
    poly = acb_poly(coefficients)

    def integrand(u, analytic):
        log_u = u.log(analytic=analytic)
        theta = poly((-scale*u).exp())
        return -2 * theta * log_u * (ordinate*log_u).sin() * (-log_u/2).exp()

    integral = acb.integral(integrand, 1, upper,
                            abs_tol=arb("1e-39"), rel_tol=arb("1e-39"))
    assert integral.imag.contains(0)
    ratio = (-scale).exp()
    # For the omitted n>N use log(u)/sqrt(u) <= u-1, |a_n|<=n.
    coeff_tail = 2*ratio**(cutoff+1)/(scale**2*(cutoff+1)*(1-ratio))
    # For u>=upper use log(u)/sqrt(u)<=u and
    # sum n exp(-cnu) <= exp(-cu)/(1-exp(-c))^2.
    length_tail = 2*ratio**upper*(upper/scale+1/scale**2)/(1-ratio)**2
    return integral.real + arb(0, (coeff_tail+length_tail).upper())


def residue(center, bracket):
    radius = arb(1)/10**50
    lower, upper = arb(center)-radius, arb(center)+radius
    assert arb(bracket[0])/64 < lower < upper < arb(bracket[1])/64
    assert completed(lower)*completed(upper) < 0
    ordinate = lower.union(upper)
    derivative = fourier_derivative(ordinate)
    assert not derivative.contains(0) and slope(ordinate).overlaps(derivative)
    rho = acb(arb(1)/2, ordinate)
    # Xi(s)=c^-s Gamma(s) A(s), where c=2*pi/sqrt(23).
    # At a zero A'(rho)=c^rho Xi'(rho)/Gamma(rho), with Xi'(rho)=-i dXi/dt.
    return ordinate, uncomplete(rho) * acb(0, -derivative) / (rho*(rho+1))


def main():
    ctx.prec = 352
    path = Path(__file__).resolve().parents[1] / "output" / "level23_zeros_4096.json"
    record = json.loads(path.read_text())
    brackets = record["bracket_numerators"]
    assert (record["height"], record["grid_denominator"], len(brackets)) == (4096, 64, 9188)
    assert brackets[:2] == [[327, 328], [458, 459]]
    centers = (
        "5.115683328815117598553356420378127305401315256275722",
        "7.159262290541703841292827820248017626651901232598883",
    )
    data = [residue(center, bracket) for center, bracket in zip(centers, brackets)]
    for i, (_, value) in enumerate(data, 1):
        print(f"K_2(rho_{i}) A'(rho_{i}):", value)
        print("Absolute value:", abs(value))
    assert arb(".1162187920699073397371793505577248443") < abs(data[0][1])
    assert abs(data[0][1]) < arb(".1162187920699073397371793505577248445")

    # In the 9-by-9 product of frequency paths, only the nearest-neighbor
    # coefficients should survive. Verify every other difference up to sign.
    degree = 8
    checked = 0
    for j in range(degree+1):
        for k in range(-degree, degree+1):
            if (j == 0 and k <= 0) or (j, k) in ((1, 0), (0, 1)):
                continue
            frequency = j*data[0][0] + k*data[1][0]
            assert not frequency.contains(0)
            assert not completed_interval(frequency).contains(0), (j, k)
            checked += 1
    assert checked == 142
    amplitude = 2*(arb.pi()/(degree+2)).cos() * (abs(data[0][1])+abs(data[1][1]))
    assert arb(".3375836168536399540381851337825763955") < amplitude
    assert amplitude < arb(".3375836168536399540381851337825763957")
    print("Regular difference frequencies up to sign:", checked)
    print("Two-frequency one-sided amplitude:", amplitude)


if __name__ == "__main__":
    main()
