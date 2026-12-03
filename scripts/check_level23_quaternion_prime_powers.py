"""Certify the 630 finite local cases and compare all signed Gram counts through 128.

We represent both conjugates of a mixed local factor by x+y*tau with integer
x,y and tau=(1+sqrt(5))/2. To prove two real inequalities simultaneously,
test the integer trace and its square against 5*y*y. No floating-point
approximation to sqrt(5) enters the finite proof.
"""

from functools import cache

from check_level23_oriented_theta import LIMIT, embeddings_by_plane
from check_level23_squarefree_quaternion import cusp_coefficients


U, V = cusp_coefficients(LIMIT)


def multiply(z, w):
    """Product in Z[tau], tau=(1+sqrt(5))/2."""
    a, b = z
    c, d = w
    return a*c + b*d, a*d + b*c + b*d


def totally_nonnegative(z):
    a, b = z
    trace = 2*a + b
    return trace >= 0 and trace*trace >= 5*b*b


@cache
def local_factors(p, limit):
    """Return coefficients of the mixed and the conjugate-cusp local factors."""
    u, v = U[p], V[p]
    c = (u - 2*v, v)
    trace = 2*u - 3*v
    norm = u*u - 3*u*v + v*v
    # The two cusp factors have denominator
    # 1 - trace*z + (norm+2p)*z**2 - p*trace*z**3 + p**2*z**4.
    coefficients = (trace, -norm - 2*p, p*trace, -p*p)
    cusp_pair = [1]
    hecke_previous, hecke = (0, 0), (1, 0)
    mixed = [(1, 0)]
    for k in range(1, limit + 1):
        conjugate = sum(coeff*cusp_pair[k-j]
                        for j, coeff in enumerate(coefficients, 1) if j <= k)
        cusp_pair.append(conjugate - int(k == 2))
        x, y = multiply(c, hecke)
        new_hecke = (x - p*hecke_previous[0], y - p*hecke_previous[1])
        last = mixed[-1]
        mixed.append(tuple(p*last[i] + new_hecke[i] + hecke[i] for i in (0, 1)))
        hecke_previous, hecke = hecke, new_hecke
    return mixed, cusp_pair


def prediction(n):
    mixed = (1, 0)
    cusp_pair = 1
    for p in range(2, n + 1):
        k = 0
        while n % p == 0:
            k += 1
            n //= p
        if k and p != 23:
            factors, trace_factors = local_factors(p, k)
            mixed = multiply(mixed, factors[k])
            cusp_pair *= trace_factors[k]
        if n == 1:
            break
    x, y = mixed
    quotient, remainder = divmod(9*(2*x + y) + 3*y + 4*cusp_pair, 22)
    assert not remainder
    return quotient


def main():
    exceptions = []
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 29, 31):
        mixed, cusp_pair = local_factors(p, 63)
        for k in range(1, 64):
            x, y = mixed[k]
            assert totally_nonnegative((5*x - 2*p**k, 5*y))
            if not totally_nonnegative((x - abs(cusp_pair[k]), y)):
                exceptions.append((p, k))
                assert totally_nonnegative((2*x - abs(cusp_pair[k]), 2*y))
    assert exceptions == [(2, 2)]
    for n in range(1, LIMIT + 1):
        frames = embeddings_by_plane(n, n)
        predicted = prediction(n)
        assert predicted > 0 and frames[1] - frames[-1] == 8*predicted, (n, predicted)
    print("630 exact local checks passed. Sole ordinary dominance exception: 2^2.")
    print(f"All {LIMIT} signed Gram enumerations agree with the prime-power formula.")


if __name__ == "__main__":
    main()
