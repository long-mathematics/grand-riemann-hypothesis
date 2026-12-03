"""Certify the five ray-class witnesses and the two field discriminants."""

from fractions import Fraction
from itertools import permutations
from math import prod


def determinant(matrix):
    n = len(matrix)
    total = 0
    for perm in permutations(range(n)):
        inv = sum(x > y for i, x in enumerate(perm) for y in perm[i+1:])
        total += (-1)**inv * prod(matrix[i][j] for i, j in enumerate(perm))
    return total


def discr(coeffs):
    n = len(coeffs)-1
    differential = [(n-i)*coeffs[i] for i in range(n)]
    rows = []
    for vector, count in [(coeffs,n-1), (differential,n)]:
        for i in range(count):
            rows.append([0]*i + vector + [0]*(count-i-1))
    return (-1)**(n*(n-1)//2) * determinant(rows)


def eta(limit):
    a = [0]*(limit+1)
    a[1] = 1
    for stride in [1,23]:
        for k in range(stride,limit,stride):
            for n in range(limit,k,-1):
                a[n] -= a[n-k]
    return a


def main():
    assert discr([1,0,-1,-1]) == -23
    assert discr([1,-2,2,0,-2]) == -1472
    assert 24*4*39 < 5*256*3  # Minkowski, using pi>3, sqrt(1472)<39.
    # f'(alpha) norm is 23. The repeated and simple roots modulo 23 are distinct.
    roots23 = [x for x in range(23) if (x**3-x-1)%23 == 0]
    assert len(roots23)==2 and sum((3*x*x-1)%23 == 0 for x in roots23)==1
    ps = [5,7,11,19,43]
    a = eta(max(ps))
    rows = []
    for p in ps:
        (r,) = [x for x in range(p) if (x**3-x-1)%p == 0]
        row = [int(pow(u%p,(p-1)//2,p)!=1) for u in (-1,r,2,3*r*r-1,23)]
        v = sum(a[i]*a[p-i] for i in range(1,p))
        assert v%4 == 2*row[1]
        quartic = [x for x in range(p) if (x**4-8*x+4)%p == 0]
        assert len(quartic)==2*(1-row[1])
        print(p, r, ''.join(map(str,row)), v, len(quartic))
        rows.append(row)
    assert determinant(rows)%2 == 1
    assert len({x for x in range(3) if (x**4-2*x**3+2*x*x-2)%3==0}) == 1
    # Character at each cycle type, using class sizes and residual sign.
    signed = 0
    for size, eps, fixed in [(1,1,4),(6,-1,2),(3,1,0),(8,1,1),(6,-1,0)]:
        signed += Fraction(size*(1-eps)*(fixed-1),48)
    assert signed==0


if __name__=="__main__":
    main()
