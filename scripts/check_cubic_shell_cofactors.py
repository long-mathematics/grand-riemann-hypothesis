# /// script
# requires-python = ">=3.10"
# dependencies = ["numpy==2.5.5", "python-flint==0.9.0"]
# ///
"""Certify the secondary constants and sample the signed shell cofactor sums."""
from bisect import bisect_right
from itertools import chain

from flint import acb, arb, ctx, dirichlet_char

from check_level23_marked_transfer import prime_sieve
from check_level23_one_long_prime import central_value
from check_level23_principal_crossings import represented_primes
from check_pure_cubic_local_deficit import eta_coefficients, split_primes


def pure_central():
    cutoff = 160
    scale = arb(108).sqrt() / (2 * arb.pi())
    coefficients = eta_coefficients(cutoff)
    value = sum(2 * a / arb(n).sqrt() * (arb(n) / scale).sqrt().erfc()
                for n, a in enumerate(coefficients) if a)
    # |a_n| <= n; erfc(sqrt(t)) <= exp(-t)/sqrt(pi*t).
    tail = 2 * (scale/arb.pi()).sqrt() * (-(cutoff+1)/scale).exp() / (1 - (-1/scale).exp())
    return value + arb(0, tail.upper())


def constants(level, ratio):
    critical = arb(1)/2
    modulus = 23 if level == 23 else 3
    quadratic = acb(critical).dirichlet_l(dirichlet_char(modulus, modulus-1))
    assert quadratic.imag.contains(0)
    artin = central_value()[0] if level == 23 else pure_central()
    q_half = critical.zeta() * quadratic.real * artin
    coefficient = 8 * ((ratio+1)/arb(ratio).sqrt() - 2) * q_half
    dilation_coefficient = (1-arb(13).sqrt()) * coefficient
    assert coefficient < 0 < dilation_coefficient
    return coefficient, dilation_coefficient


def local_rule(level, p, split):
    """Each pair consists of a local generator degree and its multiplicity."""
    if level == 23 and p == 23:
        return ((1, 2),)
    if level == 108 and p == 2:
        return ((2, 1),)
    if level == 108 and p == 3:
        return ((1, 1),)
    if p in split:
        return ((1, 4),)
    inert = pow(p, 11, 23) == 22 if level == 23 else p % 3 == 2
    return ((2, 2),) if inert else ((1, 1), (3, 1))


def coefficients(level, limit, split):
    d = [1] * (limit + 1)
    primes = prime_sieve(limit)
    for p in range(2, limit+1):
        if not primes[p]:
            continue
        degree = 0
        power = 1
        while power <= limit//p:
            power *= p
            degree += 1
        local = [1] + [0] * degree
        for step, multiplicity in local_rule(level, p, split):
            for _ in range(multiplicity):
                for k in range(step, degree+1):
                    local[k] += local[k-step]
        power = 1
        for k in range(1, degree+1):
            power *= p
            for j in range(1, limit//power+1):
                if j % p:
                    d[j*power] *= local[k]
    assert local_rule(level, 13, split) == ((1, 1), (3, 1))
    for n in range(13, limit+1, 13):
        v, m = 0, n
        while m % 13 == 0:
            m //= 13
            v += 1
        assert d[n] == d[m] * (1 + v//3)
        assert d[n] - 13*d[n//13] == d[m] * (1 + v//3 - 13*(1+(v-1)//3))
    return d


def sample(level, ratio, points):
    limit = max(points)
    split = (list(chain.from_iterable(represented_primes(ratio**2*limit)))
             if level == 23 else split_primes(ratio**2*limit))
    d = coefficients(level, limit, set(split))
    totals, weighted = [arb(0)], [arb(0)]
    for p in split:
        lp = arb(p).log()
        totals.append(totals[-1]+lp)
        weighted.append(weighted[-1]+lp/p)
    main = (ratio-1)*arb(ratio).log()
    results = []
    for x in points:
        value = arb(0)
        for n in range(1, x+1):
            weight = d[n] - (13*d[n//13] if n % 13 == 0 else 0)
            if not weight:
                continue
            lo = bisect_right(split, x//n)
            mid = bisect_right(split, ratio*x//n)
            hi = bisect_right(split, ratio**2*x//n)
            y = arb(x)/n
            count = (totals[mid]-totals[lo] - y*(weighted[mid]-weighted[lo])
                     + ratio*y*(weighted[hi]-weighted[mid]) - (totals[hi]-totals[mid])/ratio)
            value += weight * (main*(y-1)-6*count)
        results.append(value/arb(x).sqrt())
    return results, knot_certificate(ratio, limit, split, d, results[-1])


def knot_certificate(ratio, limit, split, d, final_normalized):
    """Propagate the slope balls at every corner on the integer grid t=R²x."""
    grid = ratio**2
    events = {}

    def add(t, jump):
        if t <= grid*limit:
            events[t] = events.get(t, 0) + jump

    main = (ratio-1)*arb(ratio).log()
    weights = [0] + [d[n]-(13*d[n//13] if n % 13 == 0 else 0) for n in range(1,limit+1)]
    for n in range(1, limit+1):
        if weights[n]:
            add(grid*n, weights[n]*main/(grid*n))
    for p in split:
        factor = 6*arb(p).log()/(grid*p)
        for n in range(1, grid*limit//p+1):
            if weights[n]:
                t = n*p
                delta = weights[n]*factor/n
                add(t, -ratio*delta)
                add(ratio*t, (ratio+1)*delta)
                add(grid*t, -delta)
    slope, value, previous = arb(0), arb(0), 0
    negative = 0
    last_negative = 0
    first_good_after = 0
    for t in sorted(set(events) | {grid*100, grid*limit}):
        value += (t-previous)*slope
        previous = t
        slope += events.get(t, 0)
        if t >= 100*grid:
            if value < 0:
                negative += 1
                last_negative, first_good_after = t, 0
            elif value > 0:
                if not first_good_after:
                    first_good_after = t
            else:
                raise ArithmeticError(f"Uncertain sign at {t}/{grid}")
    assert (value / arb(limit).sqrt()).overlaps(final_normalized)
    return negative, last_negative, first_good_after


if __name__ == "__main__":
    ctx.prec = 150
    points = [100, 1000, 10000, 100000]
    table = {23: [-79870, 1211534, 927201, 754332],
             108: [1006976, 605870, 534822, 588785]}
    expected = {23: ("6.50389380", (293, 4567, 4602)),
                108: ("5.40293132", (0, 0, 2500))}
    for level, ratio in [(23,4), (108,5)]:
        secondary, positive_limit = constants(level, ratio)
        print(f"Level {level}, secondary constant {secondary}, normalized dilation limit {positive_limit}",flush=True)
        floor = arb(expected[level][0])
        assert floor < positive_limit < floor + arb("1e-8")
        results, knots = sample(level, ratio, points)
        assert knots == expected[level][1]
        print("Negative knots at x>=100, last negative and next positive grid indices:", knots, flush=True)
        for x, result, reported in zip(points, results, table[level]):
            assert (result*10**5 + arb(1)/2).floor().unique_fmpz() == reported
            print(f"x={x}, normalized signed cofactor sum {result.str(13)}",flush=True)
