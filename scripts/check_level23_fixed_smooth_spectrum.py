# /// script
# requires-python = ">=3.10"
# dependencies = ["numpy==2.5.5", "python-flint==0.9.0"]
# ///
"""Verify the conditional uniform sign margins for fixed smoothness cutoffs at level 23."""

import json
from fractions import Fraction
from math import comb, factorial
from pathlib import Path

from flint import acb, arb, ctx

from check_critical_zero import completed
from check_level23_eta_prime_sign import eta_coefficients


def real(value):
    return arb(value.numerator)/value.denominator


def zero_brackets():
    record = Path(__file__).resolve().parents[1]/'output/level23_zeros_4096.json'
    data = json.loads(record.read_text())
    pairs = data['bracket_numerators']
    assert data['height'] == 4096 and data['grid_denominator'] == 64
    assert len(pairs) == data['positive_zeros'] == 9188
    assert all(0 < a < b <= 64*4096 for a, b in pairs)
    assert all(pairs[j][1] <= pairs[j+1][0] for j in range(len(pairs)-1))
    brackets = []
    for a, b in pairs:
        low, high = arb(a)/64, arb(b)/64
        if high < 80:
            sign = completed(low)
            assert sign*completed(high) < 0
            for _ in range(6):
                middle = (low+high)/2
                value = sign*completed(middle)
                if value < 0:
                    high = middle
                else:
                    assert value > 0
                    low = middle
        brackets.append((low, high))
    return brackets


def tail_mass(brackets):
    # Under RH, sum (d^2+t^2)^-1 over signed ordinates is Xi'(1/2+d)/(d Xi(1/2+d)).
    d = 32
    s = arb(d)+arb(1)/2
    C = arb(23).sqrt()/(2*arb.pi())
    # Bound |A'/A| by twice the first term and the remaining integral
    # of (log n)/n^s, decreasing from n=2 onwards.
    log2 = arb(2).log()
    remainder = 2*(arb(2)**(-s)*log2 +
                   arb(2)**(1-s)*(log2/(s-1)+1/(s-1)**2))
    mass = (C.log()+s.digamma()+remainder)/d
    remaining = mass-2*sum(1/(d*d+high**2) for _, high in brackets)
    bound = remaining*(1+arb(d*d)/4096**2)
    assert 0 < bound < arb('.001409740')
    return bound


def window_data(order, cutoff):
    terms = [(n, int(a)) for n, a in enumerate(eta_coefficients(int(cutoff))) if a]
    edge = [sum(Fraction((-1)**j*comb(order-1,j)*a, factorial(order-1))*(n/cutoff)**j
                for n, a in terms) for j in range(order)]
    assert sum(edge) == 0
    return terms, [real(value) for value in edge]


def check_quadratic_window(brackets, mass):
    cutoff = Fraction(27, 2)
    terms, edge = window_data(3, cutoff)
    C = real(cutoff)
    logs = [(arb(n).log(), a) for n, a in terms]

    def transform(s):
        series = sum(a*(-logn*s).exp() for logn, a in logs)
        return series/(s*(s+1)*(s+2))-(-C.log()*s).exp()*sum(v/(s+j) for j, v in enumerate(edge))

    drift = transform(arb(1)/2)/2
    low_sum = 2*sum(abs(transform(acb(arb(1)/2, left.union(right)))).upper()
                    for left, right in brackets)
    # Partial-fraction boundary coefficients sum to zero. After subtracting 1/s,
    # the denominators s(s+j) each give two powers of the ordinate.
    bound = (sum(abs(a)/arb(n).sqrt() for n, a in terms)/4096 +
             sum(j*abs(v) for j, v in enumerate(edge))/C.sqrt())
    tail = mass*bound
    print('Order 3, C=27/2: drift, low upper bound, tail upper bound, margin:',
          drift, low_sum, tail, drift-low_sum-tail, flush=True)
    assert drift > arb('.04526771') and low_sum < arb('.03300173') and tail < arb('.00025694')
    assert drift-low_sum-tail > arb('.01200905')


def check_linear_window(brackets, mass):
    cutoff = Fraction(2388)
    terms, edge = window_data(2, cutoff)
    logC = real(cutoff).log()
    # The partial fractions at the endpoint combine into K_2(s)*S*C^-s.
    series = [(arb(n).log(), arb(a)/arb(n).sqrt()) for n, a in terms]
    series.append((logC, -edge[0]/real(cutoff).sqrt()))
    drift = sum(w for _, w in series)*2/3
    l1 = sum(abs(w) for _, w in series)
    second = sum(abs(w)*h*h for h, w in series)
    low_sum = arb(0)
    for left, right in brackets:
        mid, radius = (left+right)/2, (right-left)/2
        value, slope = acb(0), acb(0)
        for h, w in series:
            si, co = (h*mid).sin_cos()
            term = acb(co, -si)*w
            value += term
            slope += h*term  # actual derivative has an additional factor -i
        numerator = abs(value)+radius*abs(slope)+radius**2*second/2
        denominator = ((left**2+arb(1)/4)*(left**2+arb(9)/4)).sqrt()
        low_sum += 2*numerator.upper()/denominator
    tail = l1*mass
    print('Order 2, C=2388: drift, low upper bound, tail upper bound, margin:',
          drift, low_sum, tail, drift-low_sum-tail, flush=True)
    assert drift > arb('.11601488') and low_sum < arb('.06067790') and tail < arb('.04520858')
    assert drift-low_sum-tail > arb('.01012841')


def check_two_frequency_peak(brackets):
    # The midpoint-mark verifier excludes the other 142 difference frequencies
    # of the 9-by-9 grid. Here we evaluate this window's two Fourier amplitudes.
    amplitudes = []
    for low, high in brackets[:2]:
        sign = completed(low)
        assert sign*completed(high) < 0
        for _ in range(22):
            middle = (low+high)/2
            value = sign*completed(middle)
            if value < 0:
                high = middle
            else:
                assert value > 0
                low = middle
        s = acb(arb(1)/2, low.union(high))
        cofactor = 1-acb(2)**(-s)-acb(3)**(-s)+acb(6)**(-s)+acb(8)**(-s)-acb(13)**(-s)
        boundary = (arb(2)/9)*acb(arb(27)/2)**(-s)
        amplitudes.append(abs((cofactor/s-boundary)/((s+1)*(s+2))))
    assert amplitudes[0] > arb('.00327631') and amplitudes[1] > arb('.00328288')
    # The half central value exceeds .04526771, checked independently below.
    peak = arb('.04526771') + 2*(arb.pi()/10).cos()*sum(amplitudes)
    assert peak > arb('.0577440')
    print('Six-cofactor two-frequency amplitudes and peak bound:', *amplitudes, peak, flush=True)


def main():
    ctx.prec = 352
    brackets = zero_brackets()
    check_two_frequency_peak(brackets)
    ctx.prec = 96
    mass = tail_mass(brackets)
    print('High signed reciprocal-square mass <', mass, flush=True)
    check_quadratic_window(brackets, mass)
    check_linear_window(brackets, mass)


if __name__ == '__main__':
    main()
