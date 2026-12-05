# /// script
# requires-python = ">=3.10"
# dependencies = ["python-flint==0.9.0"]
# ///
"""Certify low generalized Laguerre expressions of the full two cubic factors.

Sample the level-23 and level-108 eta products on a translated Fricke contour.
Poisson summation and Cauchy bound every Taylor coefficient error on |v| <= 1.
No previously computed zeros or hypotheses on them enter the test.
"""
from math import factorial

from flint import acb, arb, ctx


MAX_HEIGHT = 8192
REPORT_HEIGHTS = (0, 32, 2049, 4097, MAX_HEIGHT)
ORDER = 6
PERIOD = 16384
EDGE = 11


def fourier_errors(c, delta, outer, height):
    """Uniform error for e^(pi*t/2) H(t+iv) throughout |v|<=1."""
    pi = arb.pi()
    eta = c*outer.cos()
    # Bound |H(t+iv)| on the translated contour by K exp(-outer*|t|).
    # On each half use y=e^|u|, |a_n|<=n and sqrt(y)<=y for y>=1.
    k = 2*outer.exp()*(1+eta)*(-eta).exp() / (eta*(1-(-eta).exp()))**2
    pos = (-(outer-delta)*PERIOD).exp()
    neg = (-(outer+delta)*PERIOD).exp()
    assert PERIOD > height+1
    alias = k*(((pi/2-outer)*height).exp()*pos/(1-pos)
               + ((pi/2+outer)*height).exp()*neg/(1-neg))
    eta = c*delta.cos()
    x = eta*arb(EDGE).exp()
    assert x > 2
    tail = (2*((pi/2-delta)*height+delta).exp()*(1+x)*(-x).exp()
            / (eta*(1-(-eta).exp()))**2)
    return alias+tail


def certify(conductor, first, second):
    pi = arb.pi()
    width = 2*pi/PERIOD
    nodes = int((arb(EDGE)/width).ceil().unique_fmpz())
    delta = arb(154)/100
    outer = arb(156)/100
    c = 2*pi/arb(conductor).sqrt()
    root = arb(conductor).sqrt()
    rotated = acb(0, delta).exp()
    locations, terms = [], []
    for n in range(nodes+1):
        u = n*width
        w = acb(u, delta)
        tau = acb(0, 1)*u.exp()*rotated/root
        phi = (w/2).exp()*(first*tau).modular_eta()*(second*tau).modular_eta()
        if n == 0:
            assert phi.imag.contains(0)
        locations.append(w)
        terms.append(width*phi)

    # Fold the Poisson sum onto the FFT residues. Reflection about u=0
    # makes even Taylor coefficients real and odd ones purely imaginary.
    coeffs = [[] for _ in range(MAX_HEIGHT+1)]
    for j in range(2*ORDER+1):
        data = [acb(0)]*PERIOD
        for n, w in enumerate(locations):
            if j:
                terms[n] = terms[n]*(-w)/j
            term = terms[n]
            data[-n % PERIOD] += term
            if n:
                reflected = term.conjugate()
                data[n % PERIOD] += -reflected if j % 2 else reflected
        transform = acb.dft(data)
        for t, coeff in enumerate(coeffs):
            coeff.append(transform[t].imag if j % 2 else transform[t].real)

    # The separate real bounds making up the analytic error are increasing in t.
    error = fourier_errors(c, delta, outer, MAX_HEIGHT)
    assert error < arb("1e-80")
    ball = arb(0, error.upper())
    for t, coeff in enumerate(coeffs):
        scale = ((pi/2-delta)*t).exp()
        values = [v*scale+ball for v in coeff]
        ratios = []
        for j in range(ORDER+1):
            # The minus sign for an odd coefficient from F(-v) cancels i*i.
            moment = sum(values[n]*values[2*j-n] for n in range(2*j+1))
            assert moment > 0, (conductor, t, j, moment)
            if t in REPORT_HEIGHTS:
                logscale = 1+arb(2+t).log()
                ratios.append(factorial(2*j)*moment/(values[0]**2*logscale**(2*j)))
        if ratios:
            cut = 10**8
            minimum = min(v.lower() for v in ratios)
            maximum = max(v.upper() for v in ratios)
            print(f"conductor={conductor} height={t} orders=0..{ORDER} "
                  f"scaled ratios in [{int((minimum*cut).floor().unique_fmpz())}/{cut}, "
                  f"{int((maximum*cut).ceil().unique_fmpz())}/{cut}]")
    print(f"conductor={conductor}: {(MAX_HEIGHT+1)*(ORDER+1)} strict "
          f"positive signs on the integer grid 0..{MAX_HEIGHT}")


if __name__ == "__main__":
    ctx.prec = 512
    certify(23, 1, 23)
    certify(108, 6, 18)
