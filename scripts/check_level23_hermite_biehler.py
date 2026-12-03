# /// script
# requires-python = ">=3.10"
# dependencies = ["python-flint==0.9.0"]
# ///
"""Certify the eta translation determinant, vertical bounds and finite Pick ranks."""
import json
from fractions import Fraction
from math import prod
from pathlib import Path

from flint import arb, arb_mat, ctx

ROOT = Path(__file__).resolve().parents[1]
RANK_112 = [*range(35), 36, 38, 40, 42, 44, 47, 51, 53, 60, 61, 82, 103, 107,
            138, 221, 235, 331, 403, 559, 896, 1619]
RANK_128 = [*range(41), 43, 45, 47, 49, 52, 54, 55, 59, 66, 69, 86, 101, 107,
            117, 162, 187, 345, 368, 484, 582, 784, 1169, 1619]


def eta_sample(j):
    t = arb(j)/8
    q = (-2*arb.pi()*t.exp()/arb(23).sqrt()).exp()
    factor = (t/2).exp()*q
    finite = factor*prod((1-q**n)*(1-q**(23*n)) for n in range(1, 33))
    error = factor*(q**33/(1-q)+q**(23*33)/(1-q**23))
    return finite+arb(0, error)


def translation():
    values = [eta_sample(j) for j in range(5)]
    minors = [arb_mat([[values[abs(i-j)] for j in range(n)] for i in range(n)]).det()
              for n in range(1, 6)]
    form = sum(c*h for c, h in zip([3156, -5076, 2578, -756, 98], values))
    assert all(v > 0 for v in minors[:4])
    assert arb('-8.152e-18') < minors[4] < arb('-8.151e-18')
    assert arb('-1.3864e-6') < form < arb('-1.3863e-6')
    print('Translation determinant and quadratic form:', minors[4], form)


def check_field(d, height, grid, brackets, indices):
    assert all(0 <= a < b <= grid*height for a, b in brackets)
    assert all(b <= c for (_, b), (c, _) in zip(brackets, brackets[1:]))
    first = Fraction(brackets[0][1], grid)
    gaps = max(Fraction(c-a, 2*grid) for (a, _), (_, c) in zip(brackets, brackets[1:]))
    last = height-Fraction(brackets[-1][0], grid)
    assert first <= Fraction(41, 8) and max(gaps, last) <= Fraction(7, 5)
    # A separated set below T/2 also certifies high derivative shifts.
    last_right = None
    selected = 0
    for a, b in brackets:
        if 2*b > height*grid:
            break
        if last_right is None or a > last_right:
            assert a >= 1
            selected += 1
            last_right = b
    high_rank = 8284 if height == 4096 else 3690
    assert 2*selected >= high_rank and grid <= 128 and height <= 4096
    shift = 200000
    assert arb(2)**(20*high_rank+1-shift)*(high_rank+shift+2)*arb(high_rank).sqrt() < 1
    positive = [(arb(brackets[i][0])/grid, arb(brackets[i][1])/grid) for i in indices]
    nodes = positive+[(-b, -a) for a, b in positive]
    n = len(nodes)
    h = arb(height)
    upper = [b for _, b in positive]
    radius = max(upper)
    assert 2*radius < h
    # Pair the symmetric zeros in the interpolation numerator and remove one.
    pair_bound = prod(1+(r/h)**2 for r in upper)/(1-radius/h)/(1-1/h)**n
    derivative = 1+sum(2*r*r/(h*h-r*r) for r in upper)+radius/(h-radius)+n/(h-1)
    norms = []
    for j, (a, b) in enumerate(nodes):
        separation = [max(c-b, a-e) for i, (c, e) in enumerate(nodes) if i != j]
        assert min(separation) > 0
        norms.append((1+max(abs(a),abs(b)))**n/prod(separation))
    s = h+arb(1)/2
    mass = (1+(1+1/(2*h))**2)/(h-arb(1)/2)*(1+(s*arb(d).sqrt()/(2*arb.pi())).log())
    assert mass/(2*h*h) < 1
    loss = (pair_bound*derivative)**2*sum(v*v for v in norms)*mass/(2*h*h)
    print(f'-{d}, height {height}, Pick rank {n}, loss {loss.str(12)}', flush=True)
    return loss


if __name__ == '__main__':
    ctx.prec = 180
    translation()
    single = json.loads((ROOT/'output/level23_zeros_4096.json').read_text())
    assert single['height'] == 4096 and single['positive_zeros'] == 9188
    loss = check_field(23, 4096, single['grid_denominator'], single['bracket_numerators'], RANK_128)
    assert loss < arb('.062')
    family = json.loads((ROOT/'output/class_three_zeros.json').read_text())
    assert family['height'] == 2048 and len(family['fields']) == 16
    for field in family['fields']:
        loss = check_field(-field['discriminant'], 2048, family['grid_denominator'],
                           field['bracket_numerators'], RANK_112)
        assert loss < arb('.45')
