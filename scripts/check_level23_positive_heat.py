# /// script
# requires-python = ">=3.10"
# dependencies = ["python-flint==0.9.0"]
# ///
"""Certify a negative interval for J and positive Gaussian heat at ten million."""

from check_critical_zero import coefficients, scale
from check_level23_marked_transfer import prime_sieve, principal_primes
from flint import acb, arb, ctx, dirichlet_char

EULER_LIMIT = 5_000
DEGREE = 56
PANELS = 16
LEFT = 9_500_000
CENTER = 10_000_000
RIGHT = 10_500_000
STEP = 100


def symmetric_error(radius):
    return arb(0, abs(radius).upper())


def euler_data():
    prime = prime_sieve(EULER_LIMIT)
    principal = principal_primes(EULER_LIMIT, prime)
    data = []
    for p in range(2, EULER_LIMIT + 1):
        if not prime[p]:
            continue
        if p == 23:
            kind = "ramified"
        elif principal[p]:
            kind = "principal"
        elif pow(p, 11, 23) == 1:
            kind = "three-cycle"
        else:
            kind = "transposition"
        data.append((kind, arb(p).log(), 1 / arb(p)))
    return data


def shifted_series(t, factors, quadratic):
    """Enclose F(1+it) by its local correction and the Fricke integral."""
    s = acb(1, t)
    completed = acb(0)
    cutoff = 35
    for n, coefficient in enumerate(coefficients[: cutoff + 1]):
        if coefficient:
            z = acb(scale * n)
            completed += coefficient * (
                z.gamma_upper(s) * z ** (-s) + z.gamma_upper(1 - s) * z ** (s - 1)
            )
    tail = 10 * (-scale * (cutoff + 1)).exp() / (scale * (1 - (-scale).exp()))
    completed += acb(symmetric_error(tail), symmetric_error(tail))
    hecke = completed * acb(scale) ** s / s.gamma()

    correction = acb(1)
    for kind, logp, inverse in factors:
        z = acb(0, -t * logp).exp() * inverse
        if kind == "ramified":
            local = (1 - z) ** 3
        elif kind == "principal":
            local = (1 + 6 * z) * (1 - z) ** 6
        elif kind == "three-cycle":
            local = (1 - z**3) ** 2
        else:
            local = (1 - z * z) ** 3
        correction *= local
    finite = correction * s.zeta() * s.dirichlet_l(quadratic) * hecke**2
    # The tail of log V has modulus <= 22 sum_{n>P} n^-2 <= 22/P.
    radius = abs(finite) * ((arb(22) / EULER_LIMIT).exp() - 1)
    return finite + acb(symmetric_error(radius), symmetric_error(radius))


def integrated_euler_correction(factors):
    result = arb(0)
    for kind, logp, inverse in factors:
        if kind != "principal":
            continue
        v = 6 * inverse
        delta_sine = (2 * logp).sin() - logp.sin()
        argument_1 = (1 + v * acb(0, logp).exp()).arg()
        argument_2 = (1 + v * acb(0, 2 * logp).exp()).arg()
        result += v * delta_sine / (1 + v) - (argument_2 - argument_1)
    # The linear terms cancel, leaving <= 2v^2 + v^2/(1-v) <= 110/p^2.
    return result + symmetric_error(arb(110) / EULER_LIMIT)


def spectral_data():
    """Certify F on all panels and accumulate weights for g and g'."""
    degree = DEGREE
    cosine = [(arb.pi() * j / degree).cos() for j in range(2 * degree + 1)]
    weights = []
    for j in range(degree + 1):
        bracket = 1 - cosine[(degree * j) % (2 * degree)] / (degree**2 - 1)
        for k in range(1, degree // 2):
            bracket -= 2 * cosine[(2 * k * j) % (2 * degree)] / (4 * k * k - 1)
        weight = 2 * bracket / degree
        weights.append(weight / 2 if j in (0, degree) else weight)
    assert all(w > 0 for w in weights) and sum(weights).contains(2)

    # See the proof for the common sup bound on every complex disk of radius 1/5.
    ratio = arb(5) / (2 * PANELS)
    taylor_error = arb(60).exp() * ratio ** (degree + 1) / (1 - ratio)
    interpolation_error = (2 * degree + 2) * taylor_error
    quadrature_error = 2 * taylor_error
    assert interpolation_error < arb("1e-7") and quadrature_error < arb("1e-7")

    factors = euler_data()
    quadratic = dirichlet_char(23, 22)
    nodes = []
    previous_right = None
    first = None
    for panel in range(PANELS):
        midpoint = 1 + arb(2 * panel + 1) / (2 * PANELS)
        values = []
        for j in range(degree + 1):
            t = midpoint + cosine[j] / (2 * PANELS)
            if j == degree and previous_right is not None:
                value = previous_right
            else:
                value = shifted_series(t, factors, quadratic)
            values.append(value)
            nodes.append((t, weights[j] * value / (acb(1, t) * 2 * PANELS)))
        if panel == 0:
            first = values[-1]
        previous_right = values[0]

        # Coefficients of the interpolating Chebyshev polynomial on this panel.
        coefficients_t = []
        for k in range(degree + 1):
            total = acb(0)
            for j, value in enumerate(values):
                weighted = value / 2 if j in (0, degree) else value
                total += weighted * cosine[(k * j) % (2 * degree)]
            coefficient = 2 * total / degree
            if k in (0, degree):
                coefficient /= 2
            coefficients_t.append(coefficient)
        real_lower = coefficients_t[0].real - sum(
            abs(v.real) for v in coefficients_t[1:]
        )
        assert real_lower - interpolation_error > arb("0.63")
        assert sum(abs(v) for v in coefficients_t) + interpolation_error < arb("1.72")

    # Re F remains positive on every panel, making both arguments unambiguous.
    integrated_B = integrated_euler_correction(factors) - (
        previous_right.arg() - first.arg()
    )
    assert abs(integrated_B) < 1
    u = arb(CENTER).log()
    value = arb(0)
    derivative = arb(0)
    for t, weighted in nodes:
        integrand = weighted * acb(0, t * u).exp()
        value += integrand.real
        derivative += (acb(0, t) * integrand).real
    return (
        integrated_B,
        value + symmetric_error(quadrature_error),
        derivative + symmetric_error(quadrature_error),
    )


def arithmetic_cells():
    """Cumulative sharp marks at LEFT, LEFT+STEP, ..., RIGHT."""
    prime = prime_sieve(RIGHT)
    principal = principal_primes(RIGHT, prime)
    split = [p for p, yes in enumerate(principal) if yes]
    marks = []
    for p in split:
        logp = arb(p).log()
        marks.append(logp + ((2 * logp).sin() - logp.sin()) / 100)
    cells = [arb(0) for _ in range((RIGHT - LEFT) // STEP + 1)]

    def visit(start, product, weight, mark):
        cell = max(0, (product - LEFT + STEP - 1) // STEP)
        cells[cell] += weight * mark
        for j in range(start, len(split)):
            p = split[j]
            if p > RIGHT // product:
                break
            visit(j + 1, product * p, weight * 6, mark + marks[j])

    visit(0, 1, 1, arb(0))
    for j in range(1, len(cells)):
        cells[j] += cells[j - 1]
    return cells


def main():
    ctx.prec = 88
    integrated_B, g0, derivative = spectral_data()
    # Proved separately by check_level23_marked_residue.py.
    kappa = arb("0.12883080700970") + symmetric_error(arb("3.1e-14"))
    u = arb(CENTER).log()
    cells = arithmetic_cells()

    def integrated_center(x):
        logx = arb(x).log()
        difference = logx - u
        # |g''| <= 4 sup |F| < 8. Use a nonnegative radius even at difference zero.
        g = (
            g0
            + difference * derivative
            + symmetric_error(4 * abs(difference).upper() ** 2)
        )
        return kappa * x * (logx - 1 + integrated_B / 100) + x * g / 100

    # The derivative of the center is kappa(log x+B/100)+(g+g')/100.
    assert kappa * (arb(LEFT).log() - arb("0.01")) - arb("0.06") > 0
    for j in range(len(cells) - 1):
        assert cells[j + 1] < integrated_center(LEFT + j * STEP)
    j_center = (CENTER - LEFT) // STEP
    excess = cells[j_center] - integrated_center(CENTER)
    assert -22563 < excess < -20817
    print("J(10^7) lies between -22563 and -20817")
    print(f"J(x) is strictly negative on [{LEFT}, {RIGHT}]")

    t = arb(3) * u / 10**8
    distance = (arb(RIGHT) / CENTER).log()
    assert u - arb(LEFT).log() > distance
    gaussian_tail = (
        ((distance - 5 * t) / (2 * t.sqrt())).erfc()
        + ((distance + 5 * t) / (2 * t.sqrt())).erfc()
    ) / 2
    heat_bound = 3 * (5 * u / 2 + 25 * t / 4).exp() * gaussian_tail
    assert 0 < heat_bound < arb("4.78e-519")
    print("Upper bound for positive heat at eta=3e-8", heat_bound)


if __name__ == "__main__":
    main()
