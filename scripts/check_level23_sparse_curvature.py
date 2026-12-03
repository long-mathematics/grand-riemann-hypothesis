# /// script
# requires-python = ">=3.10"
# dependencies = ["python-flint==0.9.0"]
# ///
"""Enclose the original signed cofactor curvature on finite integer grids."""
from math import factorial, isqrt

from flint import arb, ctx

from check_level23_pell_ranks import cubic_root_count, prime_sieve


def cofactor_coefficients(limit):
    """Independent norm-form and cubic calculations; represent log(p) symbolically."""
    a = [0] * (limit + 1)
    radius = isqrt(2 * limit) + 1
    for u in range(-radius, radius + 1):
        for v in range(-radius, radius + 1):
            for m, sign in ((u*u + u*v + 6*v*v, 1), (2*u*u + u*v + 3*v*v, -1)):
                if 0 < m <= limit:
                    a[m] += sign
    assert all(c % 2 == 0 for c in a)
    a = [c // 2 for c in a]
    inverse = [0] * (limit + 1)
    inverse[1] = 1
    for j in range(1, limit + 1):
        if inverse[j]:
            for m in range(2, limit // j + 1):
                inverse[j*m] -= inverse[j] * a[m]

    sieve = prime_sieve(limit)
    powers = {}
    for p in range(2, limit + 1):
        if not sieve[p]:
            continue
        tr = cubic_root_count(p) - 1 if p != 23 else 1
        det = (1 if pow(p, 11, 23) == 1 else -1) if p != 23 else 0
        power, prev, curr = p, 2, tr
        while power <= limit:
            if curr:
                powers[power] = (p, curr)
            power *= p
            prev, curr = curr, tr*curr - det*prev

        # The coefficient of log(p) at each integer n divisible by p.
        length = limit // p
        coeffs = [0] * (length + 1)
        for j in range(1, length + 1):
            m, exponent = p*j, 1
            rest = j
            while rest % p == 0:
                rest //= p
                exponent += 1
            weight = exponent * a[m]
            if weight:
                for k in range(1, length // j + 1):
                    coeffs[j*k] += weight * inverse[k]
        for j in range(1, length + 1):
            prime, expected = powers.get(j*p, (p, 0))
            assert prime == p and coeffs[j] == expected
    return powers


def window():
    """Certified periodic Fourier series for the q=2 compact window."""
    B = arb(2).log()/2
    scale = arb.pi() / (arb.pi()**2 / 6)
    modes, boxes, degree = 128, 512, 14
    coeff = []
    for k in range(1, modes + 1):
        s = scale*k
        partial = arb(1)
        for j in range(1, boxes + 1):
            partial *= (s/(j*j)).sinc()
        # |1-prod(sinc)| <= sum |1-sinc| <= s²/(18 J³).
        coeff.append(partial * (1 + arb(0, s*s/(18*boxes**3))))
    remainder = (factorial(degree)**2 / scale**degree *
                 arb(modes)**(1-degree)/(degree-1))
    assert remainder < arb('1e-8')

    def value(m, x):
        assert x*x < 2*m*m and m*m < 2*x*x
        angle = (arb(m)/x).log() * arb.pi()/B
        cosine = angle.cos()
        prev, curr = arb(1), cosine
        terms = arb(0)
        for factor in coeff:
            terms += factor*curr
            prev, curr = curr, 2*cosine*curr-prev
        return (arb(1)/2 + terms + arb(0, remainder))/B

    return value


def main():
    ctx.prec = 320
    grids = {3: range(2, 14), 4: range(2, 10)}
    log_square = [None]
    for n in range(1, 31):
        x = (arb(n).log()**2).exp().floor().unique_fmpz()
        assert x is not None
        log_square.append(int(x))
    centers = sorted({j**d for d, grid in grids.items() for i in grid
                      for j in (i-1, i, i+1)} | set(log_square[1:]))
    limit = isqrt(2*centers[-1]**2)
    assert centers[-1] <= 10**6 and limit < 10**6
    powers = cofactor_coefficients(limit)
    density = window()
    sums = {}
    for x in centers:
        value = arb(0)
        for m, (p, trace) in powers.items():
            if x*x < 2*m*m and m*m < 2*x*x:
                value += trace * arb(p).log()/arb(m).sqrt() * density(m, x)
        sums[x] = value
    gamma_lo, gamma_hi = arb('5.11'), arb('5.12')
    B = arb(2).log()/2
    assert (gamma_hi*B).sinc() > arb('.55')
    assert arb('.55')*gamma_lo**2/2 > 7
    expected_positive = {3: [3, 4, 7, 9, 10, 12], 4: [4, 8]}
    for d, grid in grids.items():
        positive, negative = [], []
        for n in grid:
            curve = sums[n**d] - (sums[(n+1)**d] + sums[(n-1)**d])/2
            if curve > 0:
                positive.append(n)
            elif curve < 0:
                negative.append(n)
            else:
                raise AssertionError((d, n, curve))
            print(f"d={d} n={n} D={curve.str(12)}")
        assert positive == expected_positive[d]
        assert negative == sorted(set(grid) - set(positive))
        print(f"d={d}: positive {positive}, negative {negative}")

    # These are the actual rounded cutoffs in the sparse-mesh criterion.
    above, below = [], []
    for n in range(2, 30):
        left, center, right = log_square[n-1:n+2]
        curve = sums[center] - (sums[left]+sums[right])/2
        if curve > 1:
            above.append(n)
        elif curve < -1:
            below.append(n)
        else:
            assert -1 < curve < 1
        print(f"log-square n={n} x={center} D={curve.str(10)}")
    assert above == [4, 6, 10, 11, 13, 17, 18, 20, 22, 24, 27]
    assert below == [3, 5, 7, 9, 12, 14, 15, 19, 23, 26, 29]
    assert log_square[29] == 84009
    print("Log-square indices above 1 and below -1:", above, below)


if __name__ == "__main__":
    main()
