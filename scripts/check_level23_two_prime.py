# /// script
# requires-python = ">=3.10"
# dependencies = ["python-flint==0.9.0"]
# ///
"""Uniform signed two-prime bound for a smoothed tent on the cofactor prime."""

import json
import sys
from math import factorial, isqrt
from pathlib import Path

from flint import acb, arb, ctx

ctx.prec = 112
bracket_file = (
    Path(sys.argv[1])
    if len(sys.argv) > 1
    else Path(__file__).resolve().parents[1] / "output/level23_zeros_2048.json"
)
data = json.loads(bracket_file.read_text())
assert (
    all(0 < l < r <= 2048 * 64 for l, r in data["bracket_numerators"])
    and all(
        a[1] <= b[0]
        for a, b in zip(data["bracket_numerators"], data["bracket_numerators"][1:])
    )
    and data["height"] == 2048
    and data["grid_denominator"] == 64
    and len(data["bracket_numerators"]) == 4143
)
B = arb(2).log() / 2
shape = arb(5) / 4
h1 = B / shape.zeta()
widths = [h1 / arb(i) ** shape for i in range(1, 57)]
grid_scale = 2**36
tent_half_width_grid = grid_scale // 4
reference_prime_scale = 40000
# Over 64 <= log(2X) <= 96, centers log(M/p0)-1/3+[-1/100,1/100].
mmin = arb(64) ** (arb(5) / 2)
mmax = arb(96) ** (arb(5) / 2)
assert (mmin / reference_prime_scale).log() - arb(1) / 3 - arb(1) / 100 > arb("-0.55")
assert (mmax / reference_prime_scale).log() - arb(1) / 3 + arb(1) / 100 < arb("0.5")
lo, hi = -grid_scale * 55 // 100, grid_scale // 2 + 1
assert (
    reference_prime_scale * (arb(lo) / grid_scale - arb(1) / 4).exp() > 17000
    and reference_prime_scale * (arb(hi) / grid_scale + arb(1) / 4).exp() < 85000
)


def fixed(x):
    """Return a fixed-point integer and certify its rounding error."""
    n = int((x * grid_scale).mid().floor().unique_fmpz())
    assert abs(x - arb(n) / grid_scale) < arb(2) / grid_scale
    return n


def trace(p):
    # If p splits in the quadratic subfield, Frobenius is either a
    # 3-cycle or identity. X^p=X mod (X^3-X-1,p) detects identity.
    if pow(p, 11, 23) != 1:
        return 0

    def mul(t, u):
        a, b, c = t
        d, e, f = u
        g, h = a * f + b * e + c * d, b * f + c * e
        return ((a * d + h) % p, (a * e + b * d + h + c * f) % p, (g + c * f) % p)

    base = (0, 1, 0)
    v = (1, 0, 0)
    n = p
    while n:
        if n % 2:
            v = mul(v, base)
        base = mul(base, base)
        n //= 2
    return 2 if v == (0, 1, 0) else -1


sieve = bytearray([1]) * 85001
for d in range(2, isqrt(85000) + 1):
    if sieve[d]:
        sieve[d * d :: d] = bytes((85000 - d * d) // d + 1)
# Independently recover the cubic character from the difference of the two
# norm-form representation numbers. Both forms dominate (x^2+y^2)/2.
limit = 85000
radius = isqrt(2 * limit) + 1
difference = [0] * (limit + 1)
for x in range(-radius, radius + 1):
    for y in range(-radius, radius + 1):
        principal = x * x + x * y + 6 * y * y
        nonprincipal = 2 * x * x + x * y + 3 * y * y
        if principal <= limit:
            difference[principal] += 1
        if nonprincipal <= limit:
            difference[nonprincipal] -= 1

prime_traces = {p: trace(p) for p in range(17000, limit + 1) if sieve[p]}
assert all(difference[p] == 2 * a for p, a in prime_traces.items())
primes = [p for p, a in prime_traces.items() if a]
traces = [prime_traces[p] for p in primes]
print("Checked both arithmetic descriptions at", len(prime_traces), "primes.")
logp = [(arb(p) / reference_prime_scale).log() for p in primes]
logs = [fixed(t) for t in logp]
prime_amplitudes = [arb(a) / arb(p).sqrt() for p, a in zip(primes, traces)]
errors = (
    len(primes) * arb(4) / grid_scale
    + sum(abs(a) for a in prime_amplitudes) * 8 / grid_scale
)
assert errors < arb("0.000001")
events = sorted(
    [
        (l + h * tent_half_width_grid, i, 1 if h else -2)
        for i, l in enumerate(logs)
        for h in (-1, 0, 1)
    ]
    + [(lo, -1, 0), (hi, -1, 0)]
)


def knot_bounds(re, im):
    """Upper bounds for weighted absolute values at every eligible knot."""
    value_real = value_imag = slope_real = slope_imag = 0
    old = events[0][0]
    for loc, i, s in events:
        delta = loc - old
        value_real += slope_real * delta
        value_imag += slope_imag * delta
        if lo <= loc <= hi:
            yield isqrt(value_real * value_real + value_imag * value_imag) + 1
        slope_real += s * re[i]
        slope_imag += s * im[i]
        old = loc


zeros = [0] * len(primes)
absolute_mass_bound = (
    max(knot_bounds([fixed(abs(a)) for a in prime_amplitudes], zeros))
    / (arb(tent_half_width_grid) * grid_scale)
    + errors
)
signed_mass_bound = (
    max(knot_bounds([fixed(a) for a in prime_amplitudes], zeros))
    / (arb(tent_half_width_grid) * grid_scale)
    + errors
)
print(
    "Unsigned and signed prime mass", absolute_mass_bound, signed_mass_bound, flush=True
)
# All tents have the same breakpoints after quantization. The sum of
# positive multiples of absolute values is convex between breakpoints.
zero_bounds_at_knots = None
unrefined_zero_weight = arb(0)
phase_and_grid_error = arb(0)
for left, right in data["bracket_numerators"]:
    mid = arb(left + right) / 128
    radius = arb(right - left) / 128
    gamma = arb(mid, radius)
    product = arb(1)
    for h in widths:
        u = h * gamma
        product *= (u.sin() / u).abs_upper()
    mass = 2 * product
    if left >= 150 * 64:
        unrefined_zero_weight += mass
        continue
    re = []
    im = []
    for w, t in zip(prime_amplitudes, logp):
        si, co = (mid * t).sin_cos()
        re.append(fixed(w * co))
        im.append(fixed(w * si))
    weight = int((mass.upper() * grid_scale).ceil().unique_fmpz())
    vals = knot_bounds(re, im)
    if zero_bounds_at_knots is None:
        zero_bounds_at_knots = [weight * v for v in vals]
    else:
        for i, v in enumerate(vals):
            zero_bounds_at_knots[i] += weight * v
    # A global phase translates the reference frequency for bounding
    # the error due to the initial zero bracket's width. Each supported
    # p has |log(p/p_center)| <= 1/4 for the unsmoothed tent.
    phase_and_grid_error += mass * (errors + absolute_mass_bound * radius / 4)
low = (
    max(zero_bounds_at_knots) / (arb(tent_half_width_grid) * grid_scale * grid_scale)
    + phase_and_grid_error
    + unrefined_zero_weight * absolute_mass_bound
)
print("Uniform oscillatory low part", low, flush=True)
# Absolute high-zero coefficient times y^(1/2) for each p.
weight = (
    10 * (4 + 2048**2) * (B / 2).exp() * arb(factorial(56)) ** shape / (2048 * h1) ** 56
)
# X log X / p, uniformly. y=x/p is at least X/85000.
ymax = arb(96).exp() * 96 / (2 * 17000)
ymin = arb(64).exp() / (2 * 85000)
high = weight * ymax.sqrt() * absolute_mass_bound
trivial = ((B.exp() / ymin).sqrt()) / (1 - B.exp() / ymin) * absolute_mass_bound
print("High and trivial parts", high, trivial, flush=True)
# For prime squares use trace(Frob_p^2)=1-epsilon(p)+a_p. All
# three functions have their zeros on the line through height 2048.
# The three individual reciprocal-height masses are each <10.
sq_from_low = (
    (arb(30) / 2)
    * ymin ** (-arb(1) / 4)
    * (B / 4).exp()
    * (4 + 4 / (widths[0] * widths[1]))
)
sq_from_high = 3 * weight * 2**56 / 2
sq_from_trivial = (arb(3) / 2) * (B.exp() / ymin).sqrt() / (1 - (B.exp() / ymin).sqrt())
# Bounds use theta(t)<=4t, first power isolated in each sum and the
# remaining number of possible exponents bounded by log(R)/log 2.
# Write the factors in terms of R=e^B*y or R=sqrt(e^B*y);
# R^(-b) and log(R)R^(-b) decrease on the whole interval.
R = (ymin * B.exp()).sqrt()
gmax = 1 / (2 * h1)
sq_higher = (
    16 * gmax * B.exp() * (1 / R.sqrt() + R.log() / arb(2).log() * R ** (-arb(2) / 3))
)
R = ymin * B.exp()
cubes = (
    8
    * gmax
    * B.exp()
    * (R ** (-arb(1) / 6) + R.log() / arb(2).log() * R ** (-arb(1) / 4))
)
extra = (
    absolute_mass_bound
    * (sq_from_low + sq_from_high + sq_from_trivial + sq_higher + cubes)
    + signed_mass_bound / 2
)
bound = low + high + trivial + extra
print("Square and higher-power corrections, including square drift", extra)
print("Uniform absolute bound for the actual two-prime sum", bound)
print(
    "If estimating the short-prime signs separately, low-zero triangle constant",
    absolute_mass_bound * arb("33.690336"),
)
assert (
    low < arb("5.516")
    and absolute_mass_bound < arb("3.782")
    and signed_mass_bound < arb("0.096")
)
assert high < arb("0.069") and extra < arb("0.378239") and bound < arb("5.963")
# Two actual signs at the single frozen shell M=32768, with a smaller
# (still arbitrary) smoothing displacement radius 10^-5.
height = 150
m = 1024
ctx.prec = 576
step = 2 * arb.pi() / m
jmax = int((arb(7) / step).ceil().unique_fmpz())
scale = arb(23).sqrt()
nodes, weights = [], []
for j in range(jmax + 1):
    node = j * step
    y = node.exp()
    wt = (
        step
        * (node / 2).exp()
        * acb(0, y / scale).modular_eta().real
        * acb(0, y * scale).modular_eta().real
    )
    nodes.append(node)
    weights.append(wt)
alias = 34 * arb(height).exp() / (arb(m).exp() - 1)
expb = arb(7).exp()
tail = 8 * (1 + expb) * (-expb).exp()


def completed_sign(n, d):
    t = arb(n) / d
    xi = (
        weights[0]
        + 2 * sum(w * (u * t).cos() for u, w in zip(nodes[1:], weights[1:]))
        + arb(0, alias + tail)
    )
    assert xi > 0 or xi < 0
    return 1 if xi > 0 else -1


refined_brackets = []
for l, r in data["bracket_numerators"]:
    if l >= height * 64:
        break
    sig = completed_sign(l, 64)
    assert completed_sign(r, 64) == -sig
    den = 64
    for j in range(4):
        den *= 2
        mid = l + r
        if completed_sign(mid, den) == sig:
            l, r = mid, 2 * r
        else:
            l, r = 2 * l, mid
    refined_brackets.append((l, r, den))
assert len(refined_brackets) == 179
ctx.prec = 112
witness_centers = [arb("64.540"), arb("64.795")]
main = [arb(0), arb(0)]
unrefined_witness_bound = arb(0)
M0 = arb(32768)
center = (M0 / reference_prime_scale).log() - arb(1) / 3
witness_prime_weights = []
for frequency, coefficient in zip(logp, prime_amplitudes):
    tent_value = 1 - 4 * abs(frequency - center)
    assert tent_value > 0 or tent_value < 0
    witness_prime_weights.append(tent_value * coefficient if tent_value > 0 else arb(0))
count = 0
widths = [h1 / arb(i) ** shape for i in range(1, 257)]
for left, right in data["bracket_numerators"]:
    if left >= height * 64:
        gamma = arb(arb(left + right) / 128, arb(right - left) / 128)
        z = arb(1)
        for h in widths[:56]:
            u = gamma * h
            z *= (u.sin() / u).abs_upper()
        unrefined_witness_bound += 2 * z * absolute_mass_bound
        continue
    l, r, den = refined_brackets[count]
    count += 1
    gamma = arb(arb(l + r) / (2 * den), arb(r - l) / (2 * den))
    z = arb(1)
    for h in widths:
        u = gamma * h
        z *= u.sin() / u
    e = gamma.abs_upper() ** 2 * h1**2 / (9 * arb(256) ** (arb(3) / 2))
    z *= arb(1, e)
    real, imag = arb(0), arb(0)
    for w, t in zip(witness_prime_weights, logp):
        if w != 0:
            si, co = (gamma * t).sin_cos()
            real += w * co
            imag += w * si
    for j, v in enumerate(witness_centers):
        si, co = (gamma * (v - arb(reference_prime_scale).log())).sin_cos()
        main[j] -= 2 * z * (co * real + si * imag)
# When restricting to eta<=10^-5, the small change in the low oscillatory
# contribution is bounded from the 4-Lipschitz tent and total prime mass.
assert count == len(refined_brackets)
smoothing_error = (
    arb("33.691") * 4 * arb("0.00001") * sum(abs(a) for a in prime_amplitudes)
)
witness_error = unrefined_witness_bound + high + trivial + extra + smoothing_error
negative_upper = (main[0] + witness_error).upper()
positive_lower = (main[1] - witness_error).lower()
print("Actual two-prime witnesses at v=64.540, 64.795:", negative_upper, positive_lower)
assert negative_upper < -arb("1.18") and positive_lower > arb("1.13")
