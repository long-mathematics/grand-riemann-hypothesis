# /// script
# requires-python = ">=3.10"
# dependencies = ["python-flint==0.9.0"]
# ///
"""Enclose the combined cofactor limit and check the pointwise range exponents."""

from fractions import Fraction as Q
from math import isqrt

from flint import arb, ctx


ctx.prec = 192
terms = 96
# The coefficients of q*prod(1-q^n)(1-q^(23n)) through q^terms.
eta = [0, 1] + [0] * (terms - 1)
for step in (1, 23):
    for degree in range(step, terms + 1, step):
        for n in range(terms, degree - 1, -1):
            eta[n] -= eta[n - degree]

# Both reduced forms are at least (x^2+y^2)/2.
radius = isqrt(2 * terms) + 1
representation_difference = [0] * (terms + 1)
for x in range(-radius, radius + 1):
    for y in range(-radius, radius + 1):
        for n, sign in ((x*x + x*y + 6*y*y, 1), (2*x*x + x*y + 3*y*y, -1)):
            if n <= terms:
                representation_difference[n] += sign
assert representation_difference == [2 * a for a in eta]

C = arb(23).sqrt() / (2 * arb.pi())
central = sum(2 * eta[n] * (arb(n) / C).sqrt().erfc() / arb(n).sqrt()
              for n in range(1, terms + 1))
ratio = (-1 / C).exp()
tail = 2 * (C / arb.pi()).sqrt() * ratio**(terms + 1) / (1 - ratio)
central += arb(0, tail)
kappa = (arb(2).sqrt() - 2) * arb('0.5').zeta()
bias = -(arb(2).sqrt() - 1) * kappa * central
print('A(1/2):', central)
print('Prime-only cofactor limit:', bias)
assert arb('0.17403632698793418') < central < arb('0.17403632698793419')
assert arb('-0.061668279489765') < bias < arb('-0.061668279489764')
assert tail < arb('1e-54')
assert (arb(6) / 32).cos() > arb('0.98')

# Compute Dirichlet inverse and verify that preconditioning leaves only m=1
# below the cutoff. The added coefficient at L+1 has no effect on this range.
inverse = [0] * (terms + 1)
inverse[1] = 1
for d in range(1, terms + 1):
    for m in range(2, terms // d + 1):
        inverse[d*m] -= inverse[d] * eta[m]
for n in range(1, terms + 1):
    assert sum(inverse[d] * eta[n//d] for d in range(1, n+1) if n%d == 0) == int(n == 1)

# Check a * Lambda_A = a(n) log(n) coefficient by coefficient in log(p).
# For p != 23 the trace is obtained from the roots of the cubic and the
# determinant is the quadratic character mod 23. Inertia leaves one
# trivial line at 23.
for p in range(2, terms + 1):
    if any(p % d == 0 for d in range(2, isqrt(p) + 1)):
        continue
    trace = sum((x**3 - x - 1) % p == 0 for x in range(p)) - 1 if p != 23 else 1
    determinant = (1 if pow(p, 11, 23) == 1 else -1) if p != 23 else 0
    prime_powers = []
    power = p
    previous, current = 2, trace
    while power <= terms:
        prime_powers.append((power, current))
        previous, current = current, trace * current - determinant * previous
        power *= p
    for n in range(p, terms + 1, p):
        divisors = [(q, tr) for q, tr in prime_powers if n % q == 0]
        assert sum(eta[n // q] * tr for q, tr in divisors) == eta[n] * len(divisors)

# All exponents in these comparisons are exact powers of the dyadic scale.
saving = Q(101, 1000)
max_amplitude = Q(903, 1000)
min_length = Q(399, 1000)
assert (1 - saving) * Q(500, 899) == Q(1, 2)
assert Q(500, 901) < Q(5, 9) < Q(500, 899)
assert max_amplitude / 8 - Q(1, 4) <= -saving
assert (max_amplitude + 3*saving) / 3 == Q(402, 1000)
assert min_length - 2*saving == Q(197, 1000)
assert max_amplitude + saving - 2*min_length == Q(206, 1000)
assert min_length - 3*Q(206, 1000) == Q(-219, 1000)
assert Q(402, 1000) - 3*Q(197, 1000) == Q(-189, 1000)
assert (Q(-189,1000) + Q(75,1000)) / 2 < -Q(1,20)
assert -Q(197,1000) + Q(219,2000) < -Q(1,20)
assert max_amplitude + saving - 3*min_length - Q(1,80) < -2*saving
print('Verified coefficient identities, cutoff cancellation and exponent arithmetic.')
