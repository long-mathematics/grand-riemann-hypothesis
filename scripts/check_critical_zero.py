# /// script
# requires-python = ">=3.10"
# dependencies = ["python-flint==0.9.0"]
# ///
"""Certify a sign change for the level-23 eta product and its carry multiplier."""

from flint import acb, arb, ctx

ctx.prec = 352
cutoff = 125
scale = 2 * arb.pi() / arb(23).sqrt()
coefficients = [0] * (cutoff + 1)
coefficients[1] = 1
for stride in (1, 23):
    for degree in range(stride, cutoff, stride):
        for n in range(cutoff, degree, -1):
            coefficients[n] -= coefficients[n - degree]


def completed(t):
    """Mellin integral split at the fixed point of the Fricke involution."""
    s = acb(arb(1) / 2, t)
    value = acb(0)
    for n, coefficient in enumerate(coefficients):
        if coefficient:
            z = acb(scale * n)
            value += coefficient * z.gamma_upper(s) * z ** (-s)
    # |a_n| <= d(n) <= n, from the ideal-counting interpretation.
    # Integrating 2*n*exp(-scale*n*u) on u >= 1 cancels the n.
    tail = 2 * (-scale * (cutoff + 1)).exp() / (scale * (1 - (-scale).exp()))
    return 2 * value.real + arb(0, tail)


def carry_multiplier(t):
    s = acb(arb(1) / 2, t)
    return abs((acb(2) ** s - 2) * s.zeta() / s)


if __name__ == "__main__":
    center = arb("5.115683328815117598553356420378127305401315256275722")
    radius = arb(1) / 10**50
    lower, upper = center - radius, center + radius
    enclosure = lower.union(upper)
    left_value = completed(lower)
    right_value = completed(upper)
    multiplier = carry_multiplier(enclosure)
    assert left_value > 0 and right_value < 0
    assert multiplier > arb("0.49230229194")
    assert multiplier < arb("0.49230229196")
    print("Completed value at lower endpoint", left_value)
    print("Completed value at upper endpoint", right_value)
    print("Modulus of carry multiplier on interval", multiplier)

    degree = 12
    for harmonic in range(2, degree + 1):
        value = completed(harmonic * enclosure)
        assert value > 0 or value < 0
        print("Harmonic", harmonic, "completed value", value)

    kappa = (arb(2).sqrt() - 2) * (arb(1) / 2).zeta()
    amplitude = 2 * (arb.pi() / (degree + 2)).cos() * multiplier
    assert arb("0.85545586538") < kappa < arb("0.85545586540")
    assert kappa - amplitude < arb("-0.10446262592")
    assert kappa + amplitude > arb("1.81537435670")
    print("Square-prime shift", kappa)
    print("Amplified modulus", amplitude)
    print("Lower and upper oscillation thresholds", kappa - amplitude, kappa + amplitude)

    # A product of degree-four nonnegative trigonometric polynomials
    # uses frequencies j*gamma_1 + k*gamma_2 with |j|, |k| <= 4.
    second_center = arb("7.159262290541703841292827820248017626651901232598883")
    second_lower, second_upper = second_center - radius, second_center + radius
    assert completed(second_lower) < 0 and completed(second_upper) > 0
    second = second_lower.union(second_upper)
    checked = 0
    for j in range(5):
        for k in range(-4, 5):
            if (j == 0 and k <= 0) or (j, k) in ((0, 1), (1, 0)):
                continue
            frequency = j * enclosure + k * second
            assert not frequency.contains(0)
            assert not completed(frequency).contains(0)
            checked += 1
    assert checked == 38
    two_amplitude = arb(3).sqrt() * (multiplier + carry_multiplier(second))
    assert kappa - two_amplitude < arb("-0.58080440362")
    assert kappa + two_amplitude > arb("2.29171613440")
    print("Second zero interval", second)
    print("Regular frequencies up to sign", checked)
    print("Two-frequency oscillation thresholds",
          kappa - two_amplitude, kappa + two_amplitude)
