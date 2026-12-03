# /// script
# requires-python = ">=3.10"
# dependencies = ["python-flint==0.9.0"]
# ///
"""Verify constants in the finite spectral estimate for the unlogged eta prime sum."""
import json
from pathlib import Path

from flint import acb_series, arb, ctx, dirichlet_char

from check_critical_zero import completed

ctx.prec = 144
b = 2 * arb.pi() / arb(23).sqrt()
q = arb("0.7")
H = 4096
Z = completed(arb(0))
assert Z > arb("0.26")


def zero_weights():
    path = Path(__file__).resolve().parents[1] / "output" / "level23_zeros_4096.json"
    data = json.loads(path.read_text())
    pairs = data["bracket_numerators"]
    assert data["height"] == H and data["grid_denominator"] == 64
    assert len(pairs) == data["positive_zeros"] == 9188
    assert all(0 < a < b <= 64 * H for a, b in pairs)
    assert all(pairs[j][1] <= pairs[j+1][0] for j in range(len(pairs)-1))
    return [2 * sum((-arb(a)/(64*k)).exp() for a, _ in pairs) for k in (1, 2)]


def abelian_masses():
    s = acb_series([2, 1], 2)
    zeta = s.zeta()
    quad = s.dirichlet_l(dirichlet_char(23, 22))
    z = 2 * (arb("1.5") - arb.pi().log()/2 + arb(1).digamma()/2
             + (zeta[1]/zeta[0]).real)
    d = (arb(23)/arb.pi()).log() + arb("1.5").digamma() + 2*(quad[1]/quad[0]).real
    return z, d


w1, w2 = zero_weights()
mz, md = abelian_masses()
assert w1 < arb(".01402") and w2 < arb(".260")
assert mz < arb(".139") and mz + md < arb("1.67")
assert b*arb(1).cos() > q and (1-(-q).exp())**-2 < 4
assert 8*(-q).exp()*(1/q+1/q**2) < 14
assert 8*2/q**3 < 47 and 8*6/q**4 < 201 and 8*24/q**5 < 1200
assert 2*(-b).exp()*(1/b + 1/b**2) < arb(".73")
q2 = arb(".09")
assert b*arb("1.5").cos() > q2
assert 4/(q2**3*(1-(-q2).exp())**2) < 10**6
assert 47*w1 < arb(".66") and 201*w1 < arb("2.82")
all_high = 10**7*(1+H**2)*arb(6000-3*H//2).exp()
high_powers = 14*14*(1+H**2)*(-arb(H)/6).exp()
assert all_high + high_powers < arb("1e-47")

jet = acb_series([arb("1.25"), 1], 2).zeta()
assert -(jet[1]/jet[0]).real < 4
sup_tail = (arb("1.75")/(b*arb(1).exp()))**arb("1.75")
assert sup_tail < arb(".32")
geom = (1+arb(2)**arb("-.5"))/(1-arb(2)**arb("-1.5"))
assert 2*arb(".32")*geom*4 < 7
bad = arb(".32")*arb(23).log()*sum(deg/(arb(23)**(arb(k)/4)-1)
                                    for k, deg in [(1, 1), (2, 2), (3, 1), (6, 2)])
assert bad < 2
assert 2*(-b).exp()*arb("1.05").zeta().log() < arb("1.7")
assert 2*(arb("1.5")/(b*arb(1).exp()))**arb("1.5")*arb("1.5").zeta().log() < arb(".6")

for k, mass, extra, bound in [(2, mz+md, 14*w2, 25),
                              (3, mz+md, 0, 34), (6, 2*mz, 0, 12)]:
    assert 14*arb(-3).exp() < arb(".73")
    assert (arb(".73")*(1+(3*k)**2)*mass+extra)/k < bound

U = arb(30)
# Each positive summand decreases from U=30.
err = (arb(".66")/U + (25+7+2)*(-U/4).exp()
       + (34+arb(".73")/3)*(-U/3).exp() + 12*(-5*U/12).exp()
       + arb(".73")/2*(-U/2).exp()
       + 1600*sum((1+k)*(-(1+arb(1)/k)*U/2).exp() for k in (2, 3, 6))
       + 80000*(-2*U).exp() + arb("1.7")*U*(-arb(".45")*U).exp()
       + arb("1e-47"))
margin = arb(".13")*(1-(-U).exp()) - err
assert margin > arb(".0872305")
u0 = arb(10**6).log()
bridge = (arb(".66")/u0 + arb("2.82")*(1+1/u0)*(-u0).exp()
          + 80000*(-2*u0).exp() + arb(".6")*u0*(-u0).exp() + arb("1e-47"))
assert bridge < arb(".047784")
# Optimize the analytic translation separately at each high ordinate.
assert b*4*(1-(arb(4)/H)**2/6) > 5
assert 8*arb(4).exp()/5**4 < arb(".70")
assert 7*(1+arb(1)/H**2)*arb(-5).exp() < arb(".048")
assert arb.pi()*H/2 - 6*arb(H).log() - 5 > 6375
print(f"Central value {Z}; bracket exponential weights {w1}, {w2}")
print(f"Abelian reciprocal-weight upper bounds {mz}, {md}")
print(f"Upper endpoint spectral tails <= {all_high+high_powers}")
print(f"High-range negative margin >= {margin}")
print(f"Bridge sufficient margin at X=10^6 <= {bridge}")
