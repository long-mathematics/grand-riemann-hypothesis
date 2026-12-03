# /// script
# requires-python = ">=3.10"
# dependencies = ["python-flint==0.9.0"]
# ///
"""Certify the constants for the level-23 heat-flow exterior probe."""

import json
from pathlib import Path

from flint import arb, ctx


def main():
    ctx.prec = 128
    conductor_scale = arb(23).sqrt() / (2 * arb.pi())
    assert arb(3) / 4 < conductor_scale < 1
    assert arb(2).digamma() + conductor_scale.log() > 0
    assert arb(3) * (arb(4) / 3) ** 6 < 17

    # On Re(s)>=8 and u>=-2, the Euler-factor error is bounded at sigma=6.
    euler_error = (1 + arb(2) ** -6 + arb(2) ** -5 / 5) ** 2 - 1
    assert euler_error < arb(".045")
    radius = arb(8)
    moment = (arb(".4") / radius).exp() / (1 - arb(".55") / radius).sqrt()
    moment *= (arb("1.1") * radius.log() ** 2 / (16 * (radius - arb(".55")))).exp()
    phase_loss = (arb.pi() ** 2 / 32).exp()
    assert radius.log() > 2  # the logarithmic moment bound decreases for R>=8
    retained = ((1 + arb(".045")) * moment - 1) * phase_loss
    # The central reflected strip costs at most 17, the omitted model has
    # translated Gaussian tail <=e^-8, and the far reflection costs <=e^-330.
    omitted = (17 + phase_loss) * arb(-8).exp()
    omitted += arb(-330).exp() * (1 + arb(".045")) * moment * phase_loss
    assert retained + omitted < arb(".262")

    probe = arb(10)
    sigma = probe + arb(1) / 2
    error = arb(".262")
    source = (arb(3) * sigma / 4).log() - arb(".525") / sigma
    source -= error / ((1 - error) * arb("2.5"))
    assert source > arb("1.86")
    log_error = arb(".525") / sigma + error / ((1 - error) * arb("2.5"))
    own = 2 * probe / (probe ** 2 - arb(1) / 4)
    assert log_error + own < arb(".4")
    coefficient = 4 * (source - own) / (probe + arb(1) / 2)
    rate = arb(5) / 8
    assert coefficient > rate
    print("Uniform relative probe error <", retained + omitted)
    print("Poisson source >", source, "; squared-height damping >", coefficient)

    # The time-zero probe uses 2*sum Lambda(n)/n^2. Sieve the prime powers
    # and bound the omitted sum above by 2*integral_N^infty log(x)/x^2 dx.
    limit = 10000
    composite = bytearray(limit + 1)
    partial = arb(0)
    for prime in range(2, limit + 1):
        if composite[prime]:
            continue
        for multiple in range(prime * prime, limit + 1, prime):
            composite[multiple] = 1
        power = prime
        while power <= limit:
            partial += arb(prime).log() / power ** 2
            power *= prime
    euler_log = 2 * (partial + (arb(limit).log() + 1) / limit)
    assert euler_log + arb(".501") / 4096 + arb("1.5") < arb("2.65")
    print("Time-zero Euler log-derivative majorant <", euler_log)
    initial_rate = 2 * ((4096 * conductor_scale).log() - arb("2.65"))
    assert initial_rate > arb("10.7952")
    print("Coefficient of initial squared-height contraction >", initial_rate)

    cert = Path(__file__).resolve().parents[1] / "output" / "level23_zeros_4096.json"
    data = json.loads(cert.read_text())
    brackets = data["bracket_numerators"]
    assert (data["height"], data["grid_denominator"], data["positive_zeros"]) == (4096, 64, 9188)
    assert len(brackets) == 9188
    assert all(0 < lo < hi <= 64 * 4096 for lo, hi in brackets)
    assert all(brackets[j][1] <= brackets[j+1][0] for j in range(len(brackets)-1))
    # For 4096<=x<=4096.25, use the largest possible distance to each certified
    # signed ordinate and the largest possible squared zero height, 1/4.
    x = arb(4096) + arb(1) / 4
    head = sum(1 / ((x - arb(lo) / 64) ** 2 + arb(1) / 4)
               + 1 / ((x + arb(hi) / 64) ** 2 + arb(1) / 4)
               for lo, hi in brackets)
    assert head > arb("4.13107")
    print("Certified head kernel throughout [4096,4096.25] >", head)

    for width, ceiling in [(".5", ".120357474"), (".375", ".068811369"),
                           (".373332637445906", ".068213649")]:
        result = (1 + rate * arb(width) ** 2 / 2).log() / rate
        assert result < arb(ceiling)
        print("Width", width, "gives a Newman bound of", result)


if __name__ == "__main__":
    main()
