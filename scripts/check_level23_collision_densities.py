#!/usr/bin/env python3
"""Exact coefficient witnesses and finite image counts for J_0(23). Python 3, no packages."""
from collections import Counter
from fractions import Fraction
from itertools import product
from math import isqrt


def coefficient_witnesses():
    limit = 43
    eta = [0]*(limit+1)
    eta[1] = 1
    for stride in (1, 23):
        for m in range(stride, limit, stride):
            for n in range(limit, m, -1):
                eta[n] -= eta[n-m]
    theta = [0]*(limit+1)
    # 8 Q(x,y) = (4x+y)^2 + 23 y^2.
    radius = isqrt(8*limit)
    for y in range(-radius, radius+1):
        for x in range(-radius, radius+1):
            norm = 2*x*x+x*y+3*y*y
            if norm <= limit:
                theta[norm] += 1
    expected = {3: (1,-2), 7: (0,2), 11: (-2,-2), 13: (3,0), 19: (-2,0), 43: (0,0)}
    for p, values in expected.items():
        u = sum(eta[i]*theta[p-i] for i in range(1, p+1))
        v = sum(eta[i]*eta[p-i] for i in range(1, p))
        assert (u, v) == values
    assert eta[13] == -1 and pow(13,11,23) == 1
    assert all(p % 4 == 3 and pow(p,11,23) == 22 for p in (7,11,19,43))
    assert pow(5,11,23) == 22 and 13**3 % 8 == 5
    print('Hecke coefficient witnesses:', expected)


def add(z,w):
    return (z[0]+w[0], z[1]+w[1])


def mul(z,w):
    a,b = z
    c,d = w
    return (a*c+b*d, a*d+b*c+b*d)


def matmul(x,y):
    return tuple(add(mul(x[2*i],y[j]),mul(x[2*i+1],y[j+2]))
                 for i in range(2) for j in range(2))


def integer_lift(x):
    return tuple((n,0) for n in x)


def reduced(x, modulus):
    return tuple((a%modulus,b%modulus) for a,b in x)


def determinant(x):
    a,b = mul(x[0],x[3]); c,d = mul(x[1],x[2]); return a-c,b-d


def images():
    identity = integer_lift((1,0,0,1))
    cycle = integer_lift((0,-1,1,-1))
    trans = integer_lift((0,1,1,0))
    positive = [identity, cycle, matmul(cycle,cycle)]
    section = positive+[matmul(x,trans) for x in positive]
    assert len(set(section)) == 6 and all(matmul(x,y) in section for x in section for y in section)
    bits = list(product(range(2),repeat=2))
    matrices = list(product(bits,repeat=4))
    kernel = []
    for x in matrices:
        tr = add(x[0],x[3]); tmp = matmul(cycle,x); tr_cx = add(tmp[0],tmp[3])
        if tr[1]%2==0 and tr[0]%2==tr_cx[1]%2:
            kernel.append(tuple((u+2*a,v+2*b) for (u,v),(a,b) in zip(identity,x)))
    assert len(kernel)==64
    group = {reduced(matmul(s,k),4) for s in section for k in kernel}
    assert len(group)==384
    assert all(reduced(matmul(k,s),4) in group for k in kernel for s in section)
    counts = Counter()
    for g in group:
        assert determinant(g)[1]%4 == 0
        for x in matrices:
            lift = tuple((a+4*c,b+4*d) for (a,b),(c,d) in zip(g,x))
            det, irrational = determinant(lift)
            if irrational%8:
                continue
            v = lift[0][1]+lift[3][1]
            counts[(det%4,v%8)] += 1
    size = sum(counts.values())
    assert size==384*128
    for determinant_class, expected in [(1,Fraction(3,4)),(3,Fraction(5,12))]:
        row = {v:counts[determinant_class,v] for v in range(8)}
        assert Fraction(row[0]+row[4],sum(row.values()))==expected
    assert Fraction(8*sum(counts[det,0] for det in (1,3)),size)==Fraction(5,2)
    print(f'Residual lift sizes modulo 4 and 8: {len(group)}, {size}.')


def principal_counts():
    for m in [1,2,3]:
        modulus=2**m
        good=total=0
        for b,u,r,f,d,e in product(range(modulus),repeat=6):
            if (u-d-f)%2:
                continue
            total+=1
            good+=(b*u+r*f+d*e)%modulus==0
        assert modulus*Fraction(good,total)==Fraction(4,3)-Fraction(1,3*4**m)
    for k in (2,3,4,5):
        value=Fraction(23,9)-Fraction(2,9*4**(k-2))
        print(f'k={k}: scaled divisibility density {value}')


if __name__=='__main__':
    coefficient_witnesses()
    images()
    principal_counts()
