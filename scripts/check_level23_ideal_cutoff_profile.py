# /// script
# requires-python = ">=3.10"
# dependencies = ["python-flint==0.9.0"]
# ///
"""Enclose the sharp-cutoff integral of the squarefree level-23 trace."""

from math import gcd

from flint import arb, ctx


def squarefree_trace(n):
    if gcd(n, 138) > 1:
        return 0
    weight, remaining = 1, n
    for p in range(2, n+1):
        if remaining % p:
            continue
        remaining //= p
        if remaining % p == 0:
            return 0
        roots = sum((a**3-a-1) % p == 0 for a in range(p))
        weight *= roots-1
    return weight


def cutoff_integral(denominator):
    # t>=c implies t^2 >= c^2+2*c*(t-c). Termwise integration against
    # |v(n)|<=n leaves a geometric tail of ratio exp(-c^2).
    c = arb(1)/denominator
    cutoff = 64*denominator**2
    total = arb(0)
    for f in range(1, cutoff+1):
        w = squarefree_trace(f)
        if w:
            root = arb(f).sqrt()
            total += w*(c*root).erfc()/root
    total *= arb.pi().sqrt()/2
    tail = (-(cutoff+1)*c*c).exp()/(2*c*(1-(-c*c).exp()))
    return total + arb(0, tail.upper())


def main():
    ctx.prec = 144
    weights = [(f, squarefree_trace(f)) for f in range(1, 65)]
    assert [(f, w) for f, w in weights if w] == [
        (1, 1), (13, -1), (29, -1), (31, -1), (41, -1), (47, -1), (59, 2)]
    one, quarter, eighth = (cutoff_integral(k) for k in (1, 4, 8))
    assert arb("0.13940270872160410167") < one < arb("0.13940270872160410168")
    shell = eighth-quarter
    assert -arb("0.09337427618802604624") < shell < -arb("0.09337427618802604622")
    print("Sharp cutoff, T(1):", one)
    print("Annular coefficient, T(1/8)-T(1/4):", shell)


if __name__ == "__main__":
    main()
