# /// script
# requires-python = ">=3.10"
# dependencies = ["python-flint==0.9.0"]
# ///
"""Certify the fully split residue and the perturbed marked excess at ten million."""

from check_critical_zero import coefficients, cutoff, scale
from check_level23_marked_transfer import prime_sieve, principal_primes, product_counts
from flint import acb, acb_series, arb, ctx, dirichlet_char


def hecke_value(s):
    """Evaluate A(s) at 1, 2 or 3 by the exponentially convergent Fricke split."""
    assert 1 <= s <= 3
    completed = arb(0)
    for n, coefficient in enumerate(coefficients):
        if coefficient:
            z = scale * n
            completed += coefficient * (
                z.gamma_upper(s) * z ** (-s) + z.gamma_upper(1 - s) * z ** (s - 1)
            )
    # Both integral weights on [1,infinity) are at most y^2. For c*n>=1,
    # integral y^2 exp(-c*n*y) dy <= 5 exp(-c*n)/(c*n). Use |a_n|<=n.
    tail = 10 * (-scale * (cutoff + 1)).exp() / (scale * (1 - (-scale).exp()))
    return (completed + arb(0, tail)) * scale**s / arb(s).gamma()


def quadratic_value(s):
    if s == 1:
        return 3 * arb.pi() / arb(23).sqrt()
    hurwitz = acb(0)
    for r in range(1, 23):
        character = 1 if pow(r, 11, 23) == 1 else -1
        hurwitz += character * acb(s).zeta(arb(r) / 23)
    return hurwitz.real / arb(23) ** s


def correction_at_prime(p, is_principal):
    """Remove the degree-two and degree-three logarithmic Euler terms of V."""
    t = 1 / arb(p)
    if p == 23:
        epsilon, trace = 0, 1
        v = (1 - t) ** 3
    elif is_principal:
        epsilon, trace = 1, 2
        v = (1 + 6 * t) * (1 - t) ** 6
    elif pow(p, 11, 23) == 1:
        epsilon, trace = 1, -1
        v = (1 - t**3) ** 2
    else:
        epsilon, trace = -1, 0
        v = (1 - t**2) ** 3

    def hecke_inverse(x):
        return 1 - trace * x + epsilon * x**2

    t2, t3 = t**2, t**3
    second = (1 - t2) ** 5 * (1 - epsilon * t2) ** 2 * hecke_inverse(t2) ** 7
    third = (1 - t3) ** 11 * (1 - epsilon * t3) ** 11 * hecke_inverse(t3) ** 24
    return v * third / second


def hecke_at_shift(s):
    """A(s), A'/A(s) at 1+i from a Fricke integral and symmetric difference."""
    tail = 10 * (-scale * (cutoff + 1)).exp() / (scale * (1 - (-scale).exp()))

    def completed_at(z):
        value = acb(0)
        for n, coefficient in enumerate(coefficients):
            if coefficient:
                v = acb(scale * n)
                value += coefficient * (
                    v.gamma_upper(z) * v ** (-z) + v.gamma_upper(1 - z) * v ** (z - 1)
                )
        return value + acb(arb(0, tail), arb(0, tail))

    h = arb(1) / 2**48
    completed_value = completed_at(s)
    # On 0<=Re(s)<=2, |completed''(s)| is at most
    # 2/(1-exp(-1))^2 * integral_1^infty u^3 exp(-u)du < 32.
    # This uses |a_n|<=n, scale>1, and log(u)^2<=u^2 in the Fricke integral.
    derivative = (completed_at(s + h) - completed_at(s - h)) / (2 * h)
    derivative += acb(arb(0, 16 * h), arb(0, 16 * h))
    return (
        completed_value * acb(scale) ** s / s.gamma(),
        derivative / completed_value + scale.log() - s.digamma(),
    )


def marked_sum(primes, bound, prime_mark):
    """Sum an additive prime mark directly over all unordered squarefree products."""
    marks = [prime_mark(arb(p).log()) for p in primes]

    def visit(start, cutoff, weight, mark):
        total = weight * mark
        for index in range(start, len(primes)):
            p = primes[index]
            if p > cutoff:
                break
            total += visit(index + 1, cutoff // p, 6 * weight, mark + marks[index])
        return total

    return visit(0, bound, 1, arb(0))


def modulation_constants(prime, principal, limit):
    """F(1+i) and B=E(1)-Re F'/F(1+i) for the positive cosine mark."""
    assert limit >= 10000
    shifted_product, shifted_derivative, correction = acb(1), acb(0), arb(0)
    for p in range(2, limit + 1):
        if not prime[p]:
            continue
        logp = arb(p).log()
        t = 1 / arb(p)
        unit = acb(0, -logp).exp()
        z = t * unit
        if p == 23:
            local, derivative = (1 - z) ** 3, 3 * logp * z / (1 - z)
        elif principal[p]:
            local = (1 + 6 * z) * (1 - z) ** 6
            derivative = 42 * logp * z**2 / ((1 - z) * (1 + 6 * z))
            correction += logp * (
                6 * t * unit.real / (1 + 6 * t) - (6 * z / (1 + 6 * z)).real
            )
        elif pow(p, 11, 23) == 1:
            local, derivative = (1 - z**3) ** 2, 6 * logp * z**3 / (1 - z**3)
        else:
            local, derivative = (1 - z**2) ** 3, 6 * logp * z**2 / (1 - z**2)
        shifted_product *= local
        shifted_derivative += derivative

    # For p>limit and t=1/p the omitted log V, logarithmic derivative and
    # cosine correction have modulus at most 22t^2, 43 log(p)t^2 and
    # 73 log(p)t^2, respectively. For I these follow by summing the log
    # terms of degree >=2, the explicit derivative above, and the two tails
    # of v/(1+v) after cancelling the linear term. C and T are smaller.
    # Integral comparison gives sum_{n>limit} log(n)/n^2 <=(log(limit)+1)/limit.
    # Any block of 2310 consecutive integers has 480 residues coprime to
    # 2*3*5*7*11. For either decreasing majorant f, sum only those residues:
    # the tail is at most 480*(f(limit)+integral_limit^infty f(t)dt/2310).
    # In both cases f(limit)/integral_limit^infty f(t)dt <= 1/limit.
    wheel = (arb(480) / 2310) * (1 + arb(2310) / limit)
    log_radius = arb(22) * wheel / limit
    tail = wheel * (arb(limit).log() + 1) / limit
    shifted_product *= acb(arb(0, log_radius), arb(0, log_radius)).exp()
    shifted_derivative += acb(arb(0, 43 * tail), arb(0, 43 * tail))
    correction += arb(0, 73 * tail)

    s = acb(1, 1)
    jet = acb_series([s, 1], 2)
    zeta = jet.zeta()
    quadratic = jet.dirichlet_l(dirichlet_char(23, 22))
    a, a_log_derivative = hecke_at_shift(s)
    value = shifted_product * zeta[0] * quadratic[0] * a**2
    log_derivative = (
        shifted_derivative
        + zeta[1] / zeta[0]
        + quadratic[1] / quadratic[0]
        + 2 * a_log_derivative
    )
    return value, correction - log_derivative.real


def main():
    ctx.prec = 224
    bound, euler_limit = 10_000_000, 100_000
    prime = prime_sieve(bound)
    principal = principal_primes(bound, prime)
    split_primes = [p for p, represented in enumerate(principal) if represented]
    counts = product_counts(split_primes, bound)
    total = sum(6**k * count for k, count in enumerate(counts))

    # For the classes I, T and C, the logs of the factors V_p have coefficients
    # (-21,-3,0) at t^2 and (70,0,-2) at t^3. In 1, epsilon, trace coordinates
    # these triples are (-5,-2,-7) and (11,11,24), respectively.
    partial = arb(1)
    for p in range(2, euler_limit + 1):
        if prime[p]:
            partial *= correction_at_prime(p, principal[p])
    second = arb(2).zeta() ** 5 * quadratic_value(2) ** 2 * hecke_value(2) ** 7
    third = arb(3).zeta() ** 11 * quadratic_value(3) ** 11 * hecke_value(3) ** 24
    leading = quadratic_value(1) * hecke_value(1) ** 2 * third / second

    # For p>100 and t=1/p the log residual beyond t^3 in absolute value is at
    # most t^4 times 324/(1-6t) + 1.5/(1-t) + 21/(1-t^2) + 70t^2/(1-t^3).
    # The four terms bound the squarefree, degree-six, doubled, and tripled
    # Euler log tails, using unit-modulus unramified eigenvalues. This is <400.
    radius = arb(400) / (3 * euler_limit**3)
    kappa = leading * partial * arb(0, radius).exp()
    excess = total - bound * kappa
    assert arb("0.12883080700967") < kappa < arb("0.12883080700973")
    assert total == 1_286_959
    assert arb("-1349.0700973") < excess < arb("-1349.0700967")
    print("Residue kappa", kappa)
    print("U(10^7)", total)
    print("U(10^7) - 10^7 kappa", excess)
    b = arb(1) / 100
    shifted, constant = modulation_constants(prime, principal, 1_000_000)
    logx = arb(bound).log()
    marked = marked_sum(split_primes, bound, lambda t: t * (1 + b * t.cos()))
    main_term = (
        kappa * bound * (logx - 1 + b * constant)
        + b * bound * (shifted * acb(0, logx).exp() / acb(1, 1)).real
    )
    centered = marked - main_term
    print("F(1+i)", shifted)
    print("B", constant)
    print("Marked count at 10^7", marked)
    print("Explicit main term T_b", main_term)
    print("Marked count minus T_b", centered)
    ordinary = marked_sum(split_primes, bound, lambda t: t)
    unmodulated = ordinary - kappa * bound * (logx - 1)
    # Integrating the cosine mark in frequency from 1 to 2 gives this
    # bounded change per represented prime. These totals precede centering.
    sine_change = marked_sum(
        split_primes, bound, lambda t: b * ((2 * t).sin() - t.sin())
    )
    interval_mark = ordinary + sine_change
    assert arb("-295.366239810553824") < sine_change < arb("-295.366239810553823")
    assert (
        arb("19454802.7075092760229414")
        < interval_mark
        < arb("19454802.7075092760229415")
    )
    print("Uncentered sine addition", sine_change)
    print("Interval-averaged marked count before centering", interval_mark)
    change = centered - unmodulated
    print("Unmodulated marked excess", unmodulated)
    print("Change from the cosine modulation", change)
    normalized = centered / arb(bound).sqrt()
    print("Normalized marked excess", normalized)
    assert arb("19385930.02774356928") < marked < arb("19385930.02774356930")
    assert -21276 < centered < -21263
    assert arb("-6.7280") < normalized < arb("-6.7240")
    assert 390 < change < 404


if __name__ == "__main__":
    main()
