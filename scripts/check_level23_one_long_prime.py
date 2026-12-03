# /// script
# requires-python = ">=3.10"
# dependencies = ["python-flint>=0.8,<1"]
# ///
"""Check the central square bias, interpolation weights, and local layers.

Run with uv run scripts/check_level23_one_long_prime.py.
"""
from fractions import Fraction
from math import comb, factorial, isqrt

from flint import arb, ctx


def quadratic_counts(a, b, c, limit):
    values = [0] * (limit + 1)
    radius = isqrt(2 * limit)
    for x in range(-radius, radius + 1):
        for y in range(-radius, radius + 1):
            # The two forms used here are >=(x^2+y^2)/2.
            n = a * x * x + b * x * y + c * y * y
            if 1 <= n <= limit:
                values[n] += 1
    return values


def trace(p):
    return sum((x ** 3 - x - 1) % p == 0 for x in range(p)) - 1


def central_value():
    limit = 96
    principal = quadratic_counts(1, 1, 6, limit)
    other = quadratic_counts(2, 1, 3, limit)
    scale = arb(23).sqrt() / (2 * arb.pi())
    central = arb(0)
    for n in range(1, limit + 1):
        assert (principal[n] - other[n]) % 2 == 0
        an = (principal[n] - other[n]) // 2
        central += 2 * an / arb(n).sqrt() * (arb(n) / scale).sqrt().erfc()
    tail = 2 * (scale / arb.pi()).sqrt() * (-(limit + 1) / scale).exp() / (1 - (-1 / scale).exp())
    central += arb(0, tail)
    assert arb("0.17403632698793418") < central < arb("0.17403632698793419")
    deleted = central
    local_types = {}
    for p in [2, 3, 5, 7, 11, 13, 17, 19, 23]:
        t = 1 / arb(p).sqrt()
        if p == 23:
            deleted *= 1 - t
        else:
            ap = trace(p)
            eps = 1 if pow(p, 11, 23) == 1 else -1
            local_types[p] = (ap, eps)
            deleted *= 1 - ap * t + eps * t ** 2
    assert local_types == {
        2: (-1, 1), 3: (-1, 1), 5: (0, -1), 7: (0, -1),
        11: (0, -1), 13: (-1, 1), 17: (0, -1), 19: (0, -1),
    }
    assert arb("0.43726205811769931") < deleted < arb("0.43726205811769932")
    return central, deleted


def verify_interpolation(u):
    max_j = 40
    stirling = [[0] * (max_j + 2) for _ in range(max_j + 2)]
    stirling[0][0] = 1
    for j in range(1, max_j + 2):
        for b in range(1, j + 1):
            stirling[j][b] = b * stirling[j - 1][b] + stirling[j - 1][b - 1]
    for k in range(1, 16):
        lam = ((1 - u) ** (-k) - 1) / u
        assert lam > 0
        # Store separately the coefficients of 1 and lambda in w(t).
        first = [0] + [(-1) ** (b + 1) * comb(k, b) for b in range(1, k + 1)] + [0]
        second = [0] + [(-1) ** b * comb(k, b - 1) for b in range(1, k + 2)]
        assert (sum((first[b] + lam * second[b]) * u ** b for b in range(k + 2))).contains(0)
        for j in range(max_j + 1):
            d1 = sum(a * b ** j for b, a in enumerate(first))
            d2 = sum(a * b ** j for b, a in enumerate(second))
            if j < k:
                assert (d1, d2) == ((1, 0) if j == 0 else (0, 0))
            else:
                sign = (-1) ** (k + 1)
                assert d1 == sign * factorial(k) * stirling[j][k]
                assert d2 == sign * factorial(k) * stirling[j + 1][k + 1]


def multiply(left, right, degree):
    return [sum(left[j] * right[i - j] for j in range(i + 1)) for i in range(degree + 1)]


def verify_prime_power_layers():
    degree = 16
    for p in (29, 59, 61):
        ap = trace(p)
        eps = 1 if pow(p, 11, 23) == 1 else -1
        power_traces = [2, ap]
        ideal_coefficients = [1, ap]
        for h in range(2, degree + 1):
            power_traces.append(ap * power_traces[-1] - eps * power_traces[-2])
            ideal_coefficients.append(ap * ideal_coefficients[-1] - eps * ideal_coefficients[-2])
        assert power_traces[2] == 1 - eps + ap
        logarithm = [0] + [Fraction(power_traces[h], h) for h in range(1, degree + 1)]
        identity = [1] + [0] * degree
        log_powers = [identity]
        for j in range(1, degree + 1):
            log_powers.append(multiply(log_powers[-1], logarithm, degree))
        local = identity
        for b in range(1, 9):
            local = multiply(local, ideal_coefficients, degree)
            for h in range(degree + 1):
                expanded = sum(Fraction(b ** j, factorial(j)) * log_powers[j][h] for j in range(h + 1))
                assert expanded == local[h], (p, b, h)


if __name__ == "__main__":
    ctx.prec = 192
    central, restricted = central_value()
    verify_interpolation(restricted)
    verify_prime_power_layers()
    print(f"A(1/2) = {central}")
    print(f"A with primes through 23 removed at 1/2 = {restricted}")
    print("All 15 interpolation orders through moment 40 and all three local types through degree 16 passed.")
