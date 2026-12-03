"""Check the two harmonic coefficients against direct cubic root counts."""

from math import isqrt

from check_level23_mod_four import pentagonal_eta


def is_square(n):
    return isqrt(n)**2 == n


def primes(limit):
    sieve = [True] * (limit + 1)
    sieve[:2] = [False, False]
    for p in range(2, isqrt(limit) + 1):
        if sieve[p]:
            for n in range(p*p, limit + 1, p):
                sieve[n] = False
    return [p for p in range(2, limit + 1) if sieve[p]]


def convolve(a, b):
    assert len(a) == len(b)
    result = [0] * len(a)
    for r, x in enumerate(a):
        if not x:
            continue
        for s in range(1, len(a)-r):
            result[r+s] += x*b[s]
    return result


def main():
    limit = 3000
    f = pentagonal_eta(limit)
    cube = convolve(f, convolve(f, f))
    g = [0] * (limit + 1)
    h = [0] * (limit + 1)
    support = [0] * (limit + 1)
    for y in range(1, isqrt(8*limit // 23) + 1, 2):
        for x in range(1, isqrt(8*limit - 23*y*y) + 1, 2):
            n, rem = divmod(x*x + 23*y*y, 8)
            assert not rem
            support[n] += 1
            h[n] += x*x - 23*y*y
            g[n] += (-1)**((x+y-2)//2)*x*y
    assert cube == g

    checked = 0
    irreducible = 0
    for p in primes(limit):
        if p in (2, 23):
            continue
        roots = sum((x*x*x - x - 1) % p == 0 for x in range(p))
        eps = 1 if pow(p, 11, 23) == 1 else -1
        assert f[p] == roots - 1
        assert support[p] == int(roots == 0)
        assert h[p]**2 + 92*g[p]**2 == 64*p*p*int(roots == 0)
        assert 64*p*p*(1+eps-f[p]) == 3*(h[p]**2 + 92*g[p]**2)
        checked += 1
        irreducible += roots == 0
    for n in range(1, limit + 1, 2):
        odd_pair_count = sum((f[k] % 2)*(f[n-2*k] % 2) for k in range(1, n//2 + 1))
        fixed = is_square(n) or n % 23 == 0 and is_square(n//23)
        assert (odd_pair_count-support[n]) % 2 == 0
        assert (odd_pair_count-f[n]-fixed) % 2 == 0
    print(f"All {checked} odd good primes through {limit} passed, including {irreducible} three-cycle primes.")
    print(f"Both harmonic coefficients and all odd-index parity checks passed through {limit}.")


if __name__ == "__main__":
    main()
