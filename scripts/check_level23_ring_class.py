#!/usr/bin/env python3
"""Exact enumeration of ordinary ring class groups of Q(sqrt(69)).

The real Minkowski bound is sqrt(69)/2. The prime 2 is inert, while
(9+sqrt(69))/2 has norm 3, hence the maximal order has class number one.
A norm -1 unit is impossible modulo 3. The least norm-one unit >1 is
E=(25+3sqrt(69))/2: solve t^2=4+69b^2 for b=1,2,3 in that order.
Thus the standard order class sequence gives Pic(O_f)=G_f/<E> with
G_f=(O/fO)^*/(Z/fZ)^*. We enumerate this quotient by its finite elements.
The right side of the identity uses only direct counts of polynomial roots
and the Legendre symbol. Run with --pari to cross-check the samples with GP.
"""

import argparse
import ast
from collections import Counter
from dataclasses import dataclass
from functools import cache
from itertools import combinations, product
from math import gcd, lcm, prod
from shutil import which
import subprocess


def factor(n):
    """Return the ordered list of prime/exponent pairs of n >= 1."""
    factors = []
    p = 2
    while p * p <= n:
        exponent = 0
        while n % p == 0:
            n //= p
            exponent += 1
        if exponent:
            factors.append((p, exponent))
        p = 3 if p == 2 else p + 2
    if n > 1:
        factors.append((n, 1))
    return factors


@cache
def root_count(f):
    return sum((x * x * x - x - 1) % f == 0 for x in range(f))


def split_in_imaginary_field(p):
    # -23 is fundamental; its quadratic character is (p/23).
    return pow(p % 23, 11, 23) == 1


@dataclass(frozen=True)
class LocalGroup:
    p: int
    modulus: int
    elements: tuple
    cubes: tuple
    unit_powers: tuple

    def multiply(self, x, y):
        return multiply(x, y, self.p, self.modulus)

    def power(self, x, n):
        result = 0  # code of 1+0w
        while n:
            if n % 2:
                result = self.multiply(result, x)
            x = self.multiply(x, x)
            n //= 2
        return result


def normalize(a, b, p, m):
    # A projective unit is (1,c) or (c,1) with p|c in the second chart.
    if a % p:
        return b * pow(a, -1, m) % m
    assert b % p
    return m + a * pow(b, -1, m) % m


def multiply(x, y, p, m):
    a, b = (1, x) if x < m else (x - m, 1)
    c, d = (1, y) if y < m else (y - m, 1)
    # In the basis 1,w, one has w^2=w+17.
    return normalize(a * c + 17 * b * d, a * d + b * c + b * d, p, m)


@cache
def local_group(p, exponent):
    m = p ** exponent
    codes = [b for b in range(m) if (1 + b - 17 * b * b) % p]
    codes.extend(m + a for a in range(0, m, p) if (a * a + a - 17) % p)
    cubes = tuple(multiply(multiply(x, x, p, m), x, p, m) for x in codes)
    unit = normalize(11, 3, p, m)
    unit_powers = [0]
    value = unit
    while value:
        unit_powers.append(value)
        value = multiply(value, unit, p, m)
    assert len(codes) % len(unit_powers) == 0
    return LocalGroup(p, m, tuple(codes), cubes, tuple(unit_powers))


def quotient(f):
    groups = [local_group(p, e) for p, e in factor(f)]
    period = lcm(*(len(g.unit_powers) for g in groups))
    orbit = {
        tuple(g.unit_powers[t % len(g.unit_powers)] for g in groups)
        for t in range(period)
    }
    assert len(orbit) == period
    order, remainder = divmod(prod(len(g.elements) for g in groups), period)
    assert remainder == 0
    return groups, orbit, order


def kernel_size(local_images, orbit):
    count = sum(image in orbit for image in product(*local_images))
    answer, remainder = divmod(count, len(orbit))
    assert remainder == 0
    return answer


@cache
def class_data(f):
    groups, orbit, order = quotient(f)
    return order, kernel_size([g.cubes for g in groups], orbit)


def invariant_factors(f):
    groups, orbit, order = quotient(f)
    elementary = []
    for ell, exponent in factor(order):
        columns = []  # column i counts cyclic factors of order at least ell^i
        previous = 1
        for i in range(1, exponent + 1):
            torsion = kernel_size(
                [tuple(g.power(x, ell ** i) for x in g.elements) for g in groups],
                orbit,
            )
            ratio = torsion // previous
            width = 0
            while ratio > 1 and ratio % ell == 0:
                ratio //= ell
                width += 1
            assert ratio == 1 and torsion == previous * ell ** width
            columns.append(width)
            previous = torsion
            if previous == ell ** exponent:
                break
        assert previous == ell ** exponent
        columns.append(0)
        elementary.append(
            [ell ** i for i in range(1, len(columns))
             for _ in range(columns[i - 1] - columns[i])]
        )
    width = max(map(len, elementary), default=0)
    padded = [[1] * (width - len(row)) + row for row in elementary]
    result = tuple(map(prod, zip(*padded)))
    assert prod(result) == order
    assert prod(gcd(3, n) for n in result) == class_data(f)[1]
    return result


def check_identity(f):
    assert gcd(f, 138) == 1
    _, h = class_data(f)
    k = sum(split_in_imaginary_field(p) for p, _ in factor(f))
    assert 3 * h == 3 ** k + 2 * root_count(f), (f, h, k, root_count(f))


def multiply_series(left, right, degree=3):
    return [sum(left[i] * right[k - i] for i in range(k + 1)
                if i < len(left) and k - i < len(right)) for k in range(degree + 1)]


def check_cubic_euler(p):
    # Distinct factor degrees determine det(1-t Frob | permutation).
    r = root_count(p)
    a = r - 1
    degrees = {0: (3,), 1: (1, 2), 3: (1, 1, 1)}[r]
    perm = [1]
    double = [1]
    for d in degrees:
        perm = multiply_series(perm, [1] + [0] * (d - 1) + [-1])
        double = multiply_series(double, [1] + [0] * (2 * d - 1) + [-1])
    roots = [root_count(p ** e) for e in range(4)]
    # R * det(1-t Frob | perm) * det(1-t^3 Frob | standard)
    # agrees with det(1-t^2 Frob | perm) through degree three.
    assert multiply_series(multiply_series(roots, perm), [1, 0, 0, -a]) == double
    # Convolution with Liouville leaves alternating local coefficients 1,a.
    assert multiply_series(roots, [1, -1, 1, -1]) == [1, a, 1, a]


def pari_check(structures):
    gp = which("gp")
    if gp is None:
        raise SystemExit("--pari requires PARI/GP's gp executable")
    program = "\n".join(
        f"q=quadclassunit(69*{f}^2);print([{f},q[1],q[2]])"
        for f in structures
    )
    result = subprocess.run(
        [gp, "-fq"], input=program + "\n", text=True, capture_output=True, check=True
    )
    rows = [ast.literal_eval(line) for line in result.stdout.splitlines()]
    assert len(rows) == len(structures), (rows, result.stderr)
    for f, order, cyclic in rows:
        assert tuple(sorted(cyclic)) == structures[f], (f, cyclic, structures[f])
        assert order == class_data(f)[0]

    # Independent enumeration by exact field discriminant, without ray class data.
    program = """
    d=69*(13*29)^2;
    v=nflist("S3",d);print([#v,nfdisc(v[1]),nfisisom(v[1],x^3-x^2-251*x+1494)!=0])
    d=69*(13*59)^2;print(#nflist("S3",d))
    """
    result = subprocess.run(
        [gp, "-fq"], input=program, text=True, capture_output=True, check=True
    )
    fields = [ast.literal_eval(line) for line in result.stdout.splitlines()]
    assert fields == [[1, 69 * (13 * 29) ** 2, 1], 0], (fields, result.stderr)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pari", action="store_true", help="also run PARI/GP on sample groups")
    args = parser.parse_args()
    limit = 600
    prefix = {f for f in range(1, limit + 1) if gcd(f, 138) == 1}
    primes = [p for p in range(5, 102) if gcd(p, 138) == 1 and factor(p) == [(p, 1)]]
    pairs = list(combinations(primes, 2))
    power_representatives = (5, 13, 59)
    examples = (1, 5, 13, 59, 101, 13 * 29, 13 * 29 * 31, 13 * 59,
                59 * 101, 5 * 59 * 101, 13 ** 2 * 29 ** 2)
    tests = prefix | set(examples) | {p * q for p, q in pairs}
    tests |= {p ** e for p in power_representatives for e in (1, 2, 3)}
    tests |= {101 ** 2, 13 * 29 * 59, 13 ** 2 * 59, 13 * 59 ** 2}
    for f in sorted(tests):
        check_identity(f)

    pair_types = Counter()
    for p, q in pairs:
        a, b = root_count(p) - 1, root_count(q) - 1
        delta = class_data(p * q)[1] - class_data(p)[1] * class_data(q)[1]
        assert delta == (2 if a == b == -1 else 0), (p, q, delta)
        pair_types[tuple(sorted((a, b)))] += 1
    assert len(pair_types) == 6

    # Through z^3, the two multiplicative components of 3h have constant
    # positive-degree coefficients B(p) and r(p), respectively.
    types = set()
    for p in power_representatives:
        check_cubic_euler(p)
        r = root_count(p)
        b = 3 if split_in_imaginary_field(p) else 1
        for e in range(1, 4):
            assert root_count(p ** e) == r
            assert 3 * class_data(p ** e)[1] == b + 2 * r
        types.add((b, r))
    assert types == {(3, 0), (1, 1), (3, 3)}

    print(f"Identity passed at {len(tests)} conductors, including all "
          f"{len(prefix)} coprime to 138 up to {limit}.")
    print(f"Connected difference passed for {len(pairs)} distinct prime pairs; "
          f"counts by trace pair {dict(sorted(pair_types.items()))}.")
    print("Prime-power and cubic Euler coefficient checks through degree 3 passed at 5, 13 and 59.")
    structures = {f: invariant_factors(f) for f in examples}
    for f, cyclic in structures.items():
        print(f"f={f:6d}  invariant factors={str(cyclic):15s}  "
              f"h_3={class_data(f)[1]:2d}  cubic roots={root_count(f)}")
    if args.pari:
        pari_check(structures)
        print(f"PARI/GP matched all {len(structures)} group decompositions and both cubic field counts.")


if __name__ == "__main__":
    main()
