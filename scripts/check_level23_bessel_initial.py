# /// script
# requires-python = ">=3.10"
# dependencies = ["python-flint==0.9.0"]
# ///
"""Enclose both fixed Bessel prime sums at every real center from 0 through 30."""
from math import factorial

from flint import acb, acb_series, arb, ctx, dirichlet_char

from check_critical_zero import coefficients, scale
from check_level23_marked_transfer import prime_sieve, principal_primes

ctx.prec = 160
PERIOD = 256
MODES = 208
DEGREE = 20
RADIUS = arb(1)/8
DELTA = 2*arb.pi()/PERIOD
K0 = arb(2).bessel_k(0)


def box(radius):
    return acb(arb(0, radius), arb(0, radius))


def kernel_bound(theta):
    return theta.cos().bessel_k(0)**2/(2*arb.pi()*K0)


def fricke_samples(scale=scale, coefficients=coefficients, end=5):
    """Enclose theta values from exact Fourier coefficients on the Fricke half-mesh."""
    out = []
    for j in range(16*end+1):
        v = arb(j)/16
        r = (-scale*v.exp()).exp()
        poly = arb(0)
        for a in reversed(coefficients):
            poly = poly*r+a
        n = len(coefficients)
        error = r**n*(n/(1-r)+r/(1-r)**2)
        out.append((v, poly+arb(0, error)))
    return out


def hecke(s, samples, scale=scale, shifted_bound=201):
    """Value and negative logarithmic derivative of A on Re s=1.5 or 3."""
    factor = (s/16).exp()
    other = ((1-s)/16).exp()
    a = b = acb(1)
    value, derivative = acb(samples[0][1]), acb(0)
    for v, theta in samples[1:]:
        a *= factor
        b *= other
        value += theta*(a+b)
        derivative += theta*v*(a-b)
    # Poisson for e^{sv}theta(b exp(v)) and v times that function.
    # The transforms are Xi(s+it), Xi'(s+it); the strip shift by 1 bounds
    # either by shifted_bound exp(-|t|) for 1.5<=Re s<=3, using Fricke.
    alias = 2*shifted_bound*(-32*arb.pi()+abs(s.imag)).exp()/(1-(-32*arb.pi()).exp())
    # Beyond the final node, both integrands at mesh points are bounded by
    # 4 exp(4v-b exp(v)); their successive ratio decreases from the last node.
    v = samples[-1][0]
    ratio = (arb(1)/4-scale*v.exp()*((arb(1)/16).exp()-1)).exp()
    assert ratio < 1 and (-scale*v.exp()).exp() < arb(".001")
    tail = (4*v-scale*v.exp()).exp()/4*ratio/(1-ratio)
    value = value/16+box(alias+tail)
    derivative = derivative/16+box(alias+tail)
    answer = value*(scale.log()*s).exp()/s.gamma()
    neg_log_deriv = s.digamma()-scale.log()-derivative/value
    return answer, neg_log_deriv


def prime_data():
    bound = 2000
    prime = prime_sieve(bound)
    principal = principal_primes(bound, prime)
    rows = []
    for p in range(2, bound+1):
        if prime[p] and p != 23 and pow(p, 11, 23) == 1:
            rows.append((arb(p).log(), 2 if principal[p] else -1))

    return rows, omitted_prime_powers(bound)


def omitted_prime_powers(bound):
    # Omitted p>bound: bound both 1/j and log(p) by log p here.
    # Sum of all powers j>=5 bounded by p^(-7.5)/(1-2^(-1.5)).
    integral = arb(bound)**arb("-6.5")*(arb(bound).log()+arb(2)/13)*2/13
    tail_p = 2*integral/(1-arb(2)**arb("-1.5"))
    # j>48: bound 1/j and log(n) simultaneously by log(n) for j>=49,n>=2.
    exponent = arb("73.5")
    integral = arb(2)**(1-exponent)*(arb(2).log()+1/(exponent-1))/(exponent-1)
    tail_j = 2*(arb(2).log()*arb(2)**(-exponent)+integral)/(1-arb(2)**arb("-1.5"))
    assert tail_p+tail_j < arb("1e-20")
    return tail_p+tail_j


def quadratic_or_zeta(s, chi=None):
    series = acb_series([s, 1], 2)
    val = series.zeta() if chi is None else series.dirichlet_l(chi)
    return val[0].log(), -val[1]/val[0]


def prime_transforms(s, chi, rows, truncation, samples, conductor=23,
                     scale=scale, shifted_bound=201):
    """Adams subtraction at 2 and 3 leaves powers j>=5 coprime to 6."""
    # All individual Euler logarithms use the principal branch:
    # 2 log zeta(1.5) < pi. Logarithms of virtual products are added.
    a, da = hecke(s, samples, scale, shifted_bound)
    a2, da2 = hecke(2*s, samples, scale, shifted_bound)
    z2, dz2 = quadratic_or_zeta(2*s)
    d2, dd2 = quadratic_or_zeta(2*s, chi)
    z3, dz3 = quadratic_or_zeta(3*s)
    d3, dd3 = quadratic_or_zeta(3*s, chi)
    z6, dz6 = quadratic_or_zeta(6*s)
    lp = arb(conductor).log()
    f = (-lp*s).exp()
    log_sum = acb(0)
    deriv_sum = acb(0)
    for j, sign, degree, logf, deriv in [
            (1, 1, 1, a.log(), da), (2, -1, 2, z2+a2.log()-d2, dz2+da2-dd2),
            (3, -1, 1, z3+d3, dz3+dd3), (6, 1, 2, 2*z6, 2*dz6)]:
        t = f**j
        log_sum += (sign*(logf+degree*(1-t).log()))/j
        deriv_sum += sign*(deriv-degree*lp*t/(1-t))

    for logp, trace in rows:
        t = (-logp*s).exp()
        gap = t**6
        # j=5,7 mod 6 through 48. The trace here is the first Frobenius trace.
        for start in [5, 7]:
            v = t**start
            for j in range(start, 49, 6):
                log_sum -= trace*v/j
                deriv_sum -= trace*logp*v
                v *= gap
    return log_sum+box(truncation), deriv_sum+box(truncation)


def alias_bound():
    # For f=e^-U P_j(U), use k(v)<=B_theta exp(theta v), and majorize
    # sum_p 2 max(1,log p) p^(-.5-theta) by a sum over all integers.
    # Its first two terms and integral from 3 bound the decreasing tail.
    for theta in [arb(".75"), arb("1.4")]:
        sig = theta+arb(".5")
        majorant = 2*(arb(2)**(-sig)+arb(3).log()*arb(3)**(-sig)
                      +arb(3)**(1-sig)*(arb(3).log()+1/(sig-1))/(sig-1))
        assert kernel_bound(theta)*majorant < 100
    positive = 100*(-arb(PERIOD)/4).exp()/(1-(-arb(PERIOD)/4).exp())
    negative = 100*(arb(".4")*(30-PERIOD)).exp()/(1-(-arb(".4")*PERIOD).exp())
    # Fourier tail: 2cos(1)cosh(t)>=cos(1)e^t. Successive exponentials
    # decrease by at least the indicated ratio beyond the first omitted mode.
    t = DELTA*(MODES+1)
    y = arb(1).cos()*t.exp()
    ratio = (-y*DELTA).exp()
    spectral = 240*(-y).exp()/(PERIOD*(1-ratio))
    assert positive+negative+spectral < arb("1e-24")
    return positive+negative+spectral


def panel_bounds(chi, rows, truncation, samples, conductor, scale, shifted_bound):
    assert 2*arb("1.5").zeta().log() < arb.pi()
    # The absolute prime transforms on Re(s)=1.5 are below 10.
    assert 2*(arb(2)**arb("-1.5")+arb(3).log()*arb(3)**arb("-1.5")
              +arb(3)**arb("-.5")*(2*arb(3).log()+4)) < 10
    spectra = [[], []]
    for j in range(MODES+1):
        z = acb(1, DELTA*j)
        vals = prime_transforms(z+arb(".5"), chi, rows, truncation, samples,
                                conductor, scale, shifted_bound)
        # Complex K_0 may use a cancellation-prone hypergeometric series at
        # intermediate arguments. Re-create its input at the extra precision.
        with ctx.workprec(512):
            high_z = acb(1, 2*arb.pi()*j/PERIOD)
            moment = (2*high_z.cos()).bessel_k(0)/arb(2).bessel_k(0)
        for a, val in zip(spectra, vals):
            a.append((1 if j == 0 else 2)*moment*val/PERIOD)

    err = alias_bound()
    bounds = []
    for j, spec in enumerate(spectra):
        # At each center evaluate signed Taylor coefficients before taking
        # absolute values. The remainder uses the real-axis derivative of exp(itU).
        powers = [[t*(acb(0,DELTA*k)*RADIUS)**m/factorial(m)
                   for k,t in enumerate(spec)] for m in range(DEGREE+1)]
        taylor_tail = (sum(abs(v) for v in spec)*(DELTA*MODES*RADIUS)**(DEGREE+1)
                       /factorial(DEGREE+1))
        worst = arb(-10)
        from_one = arb(-10)
        for panel in range(120):
            left = arb(panel)/4
            mid = left+RADIUS
            shift = acb(0, DELTA*mid).exp()
            rot = [acb(1)]
            for k in range(MODES):
                rot.append(rot[-1]*shift)
            coeffs = [sum((w*r).real for w,r in zip(row,rot)) for row in powers]
            upper = coeffs[0]+sum(abs(c) for c in coeffs[1:])+taylor_tail+err
            assert upper < 0, (j, panel, upper)
            # Coefficients enclose f=e^-U P_j. For a negative upper bound
            # take e^left, which is the smallest multiplier on the panel.
            scaled = upper*left.exp()
            worst = worst.max(scaled)
            if panel >= 4:
                from_one = from_one.max(scaled)
        bounds.append((worst, from_one))
    return bounds


def main():
    rows, truncation = prime_data()
    bounds = panel_bounds(dirichlet_char(23, 22), rows, truncation, fricke_samples(),
                          23, scale, 201)
    for j, (worst, from_one) in enumerate(bounds):
        target = arb("-.01282") if j == 0 else arb("-.38424")
        assert from_one < target
        assert worst < (arb("-.01282") if j == 0 else arb("-.29639"))
        print(f"P_{j} upper bound over every real 0 <= U <= 30: {worst}", flush=True)


if __name__ == "__main__":
    main()
