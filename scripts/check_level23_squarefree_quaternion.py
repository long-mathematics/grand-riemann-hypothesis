"""Compare signed Gram counts against the exact squarefree Brandt formula."""

from collections import Counter
from math import isqrt

from check_level23_oriented_theta import LIMIT, embeddings_by_plane, eta_coefficients


def squarefree_factors(n):
    primes = []
    for p in range(2, isqrt(n) + 1):
        if n % p == 0:
            n //= p
            if n % p == 0:
                return None
            primes.append(p)
    if n > 1:
        primes.append(n)
    return primes


def cusp_coefficients(limit):
    # x*x+x*y+6*y*y >= (x*x+y*y)/2, so this covers both coordinates.
    radius = isqrt(2 * limit)
    theta = Counter(x*x + x*y + 6*y*y
                    for x in range(-radius, radius + 1)
                    for y in range(-radius, radius + 1))
    f = eta_coefficients(limit)
    u = [sum(f[j] * theta[k-j] for j in range(k + 1)) for k in range(limit + 1)]
    v = [sum(f[j] * f[k-j] for j in range(k + 1)) for k in range(limit + 1)]
    return u, v


def predicted_count(primes, u, v):
    # In Z[tau], tau=(1+sqrt(5))/2 and tau**2=tau+1.
    x, y = 1, 0
    trace_product = 1
    for p in primes:
        if p == 23:
            continue
        a = p + 1 + u[p] - 2*v[p]
        b = v[p]
        x, y = x*a + y*b, x*b + y*a + y*b
        trace_product *= 2*u[p] - 3*v[p]
    # The two conjugate weighted products sum to (9*(2*x+y)+3*y)/22.
    numerator = 9*(2*x + y) + 3*y + 4*trace_product
    quotient, remainder = divmod(numerator, 22)
    assert remainder == 0
    return quotient


def main():
    u, v = cusp_coefficients(LIMIT)
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 29, 31):
        # Multiply p+1+min(c+,c-)-|c++c-| by two and eliminate sqrt(5).
        trace = 2*u[p] - 3*v[p]
        rational = 2*(p + 1) + trace - 2*abs(trace)
        assert rational >= 0 and rational*rational >= 5*v[p]*v[p]
    checked = 0
    ramified = 0
    for n in range(1, LIMIT + 1):
        factors = squarefree_factors(n)
        if factors is None:
            continue
        frames = embeddings_by_plane(n, n)
        prediction = predicted_count(factors, u, v)
        assert prediction > 0
        assert frames[1] - frames[-1] == 8*prediction, (n, frames, prediction)
        checked += 1
        ramified += 23 in factors
    print(f"Exact spectral and Gram counts agree at all {checked} squarefree n <= {LIMIT}.")
    print(f"Included {ramified} multiples of 23. All small-prime inequalities passed.")


if __name__ == "__main__":
    main()
