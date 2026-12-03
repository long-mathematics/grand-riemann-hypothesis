# /// script
# requires-python = ">=3.10"
# dependencies = ["python-flint==0.9.0"]
# ///
"""Verify the derivative bounds for monotonicity after deleting any real zero pair."""

import json
from pathlib import Path

from flint import arb, arb_poly, ctx

from check_critical_zero import coefficients, scale


def derivative_polynomials():
    """Phi^(k)(v) = exp(v/2) sum a_n exp(-nX) P_k(nX), X=scale*exp(v)."""
    x = arb_poly([0, 1])
    polynomials = [arb_poly([1])]
    for _ in range(5):
        p = polynomials[-1]
        polynomials.append((arb_poly([arb(1)/2])-x)*p + x*p.derivative())
    return polynomials


def main():
    ctx.prec = 96
    data = json.loads((Path(__file__).resolve().parents[1] / "output"
                       / "level23_zeros_4096.json").read_text())
    assert data["grid_denominator"] == 64 and data["bracket_numerators"][:2] == [
        [327, 328], [458, 459]]
    gamma = (arb(327)/64).union(arb(328)/64)
    polynomials = derivative_polynomials()
    cap = max(sum(abs(t) for t in p.coeffs()).upper() for p in polynomials)
    # |P_k(y)| <= cap*y^5 <= cap*2^5*5!*exp(y/2) for y>=1, k<=5.
    cap *= 2**5 * 120
    count = 80
    ratio = (-scale/2).exp()
    coeff_tail = arb(2).exp()*cap*ratio**(count+1)*(count+1-count*ratio)/(1-ratio)**2
    coeff_error = arb(0, coeff_tail.upper())
    terms = [(n, a) for n, a in enumerate(coefficients[:count+1]) if a]
    x_end = scale*arb(4).exp()
    tail = 2*cap*(-x_end/2).exp()/(1-(-x_end/2).exp())**2
    # exp(v/2)<=X, dv=dX/X, so tail bounds the half-line L1 norm past v=4.
    assert tail < arb("0.00001") and coeff_tail < arb("0.00001")
    # For X>=scale*exp(2), P_2(X)>X^2/2, |P_2(nX)|<=2(nX)^2.
    x_large = scale*arb(2).exp()
    r = (-x_large).exp()
    assert x_large > 8 and (2*((1+4*r+r*r)/(1-r)**4-1)) < arb(1)/2

    def derivatives(panel, orders):
        x = scale*panel.exp()
        prefactor = (panel/2).exp()
        values = {k: arb(0) for k in orders}
        for n, a in terms:
            y = n*x
            weight = a*(-y).exp()
            for k in orders:
                values[k] += weight*polynomials[k](y)
        return {k: prefactor*v+coeff_error for k, v in values.items()}

    steps = 2000
    width = arb(1)/steps
    sup = {3: arb(0), 4: arb(0)}
    integrals = {4: arb(0), 5: arb(0)}
    first_integral = arb(0)
    core = []
    for i in range(4*steps):
        panel = (i*width).union((i+1)*width)
        values = derivatives(panel, (0, 1, 2, 3, 4, 5) if i < steps else
                              ((0, 2, 3, 4, 5) if i < 2*steps else (0, 3, 4, 5)))
        for k in integrals:
            integrals[k] += width*abs(values[k]).upper()
        # Only suprema on [0,1] occur in the integrations by parts.
        if i < steps:
            for k in sup:
                sup[k] = max(sup[k], abs(values[k]).upper())
            if i < steps//5:
                assert values[2] < -arb("0.35")
            else:
                assert values[1] < -arb("0.08")
            core.append((panel, values[1]))
        if steps <= i < 2*steps:
            assert values[2] > 0
        first_integral += width*values[0]*(gamma*panel).sin()
    norm3 = sup[3]+integrals[4]+tail
    norm4 = sup[4]+integrals[5]+tail
    assert norm3 < arb("3.715") and norm4 < arb("12.040")
    # For gamma>=7 these are smaller than the corresponding shape margins.
    assert norm3/49 < arb("0.08") and norm4/49 < arb("0.35")
    print("Derivative error numerators for j=1 and j=2 <", norm3.upper(), norm4.upper())

    # At the exceptional root use k''(0)=gamma^2(Phi(0)-k(0)).
    # For k(0)=gamma*int Phi sin, the omitted absolute tail uses k=0 above.
    value0 = derivatives(arb(0), (0,))[0]
    k0 = gamma*(first_integral+arb(0, tail.upper()))
    slope0 = gamma**2*(value0-k0)
    assert slope0 < -arb("0.6")
    cos_int, sin_int = arb(0), arb(0)
    for i, (panel, derivative) in enumerate(core):
        angle = gamma*panel
        cos_part = derivative*angle.cos()
        sin_part = derivative*angle.sin()
        if i >= steps//2:
            # For variable endpoints inside this panel the final segment has
            # length between 0 and width. All preceding panels are already integrated.
            part = arb(0).union(width)
            cos_u = cos_int + part*cos_part
            sin_u = sin_int + part*sin_part
            y = (slope0/gamma)*angle.sin() + gamma*(angle.sin()*cos_u-angle.cos()*sin_u)
            assert y < -arb("0.1"), (i, y)
        cos_int += width*cos_part
        sin_int += width*sin_part
    assert gamma/2 < arb.pi()
    print("First root: k''(0) =", slope0, "and k'(v)<-0.1 on [1/2,1].")


if __name__ == "__main__":
    main()
