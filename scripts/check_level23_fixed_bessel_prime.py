# /// script
# requires-python = ">=3.10"
# dependencies = ["python-flint==0.9.0"]
# ///
"""Certify the constants for the fixed Bessel tests over logarithmic prime centers."""
import json
from pathlib import Path

from flint import acb_series, arb, ctx, dirichlet_char

ctx.prec = 128
one = arb(1)
denom = arb(2).bessel_k(0)
H = 4096
data = json.loads((Path(__file__).resolve().parents[1] /
                   "output" / "level23_zeros_4096.json").read_text())
pairs = data["bracket_numerators"]
assert data["height"] == H and len(pairs) == data["positive_zeros"] == 9188
assert data["grid_denominator"] == 64 and min(a for a, b in pairs) == 327
g = arb(327)/64


def kernel_envelope(theta):
    return theta.cos().bessel_k(0)**2/(2*arb.pi()*denom)


def odd_and_bad(theta):
    jet = acb_series([arb(5)/4, 1], 2).zeta()
    p_sum = -(jet[1]/jet[0]).real
    geometric = (1 + 1/arb(2).sqrt())/(1 - arb(2)**arb("-1.5"))
    return kernel_envelope(theta)*(p_sum*geometric + arb(23).log()/(arb(23).sqrt()-1))


def abelian_mass():
    s = acb_series([2, 1], 2)
    a, b = s.zeta(), s.dirichlet_l(dirichlet_char(23, 22))
    return (3 - arb.pi().log() + one.digamma() + 2*(a[1]/a[0]).real
            + (23/arb.pi()).log() + arb("1.5").digamma() + 2*(b[1]/b[0]).real)


assert abelian_mass() < arb("1.67")
pref = (arb.pi()/2).sqrt()/denom
assert pref < 12 and pref/arb(".14").sqrt() < 31
assert 2*arb("1.5").cos() > arb(".14")
assert (2*arb(".5").cos()).bessel_k(0)/denom < arb("1.36")
low_y = 120*(1+g*g)*(-2*g.cosh()).exp()
assert low_y < arb("5e-69")
assert arb(".75").cos() > arb(".73") and 2*arb("1.25").cos() > arb(".63")
# At H, exp(H) >= H^2/2. For k=1 use the coarser uniform exponent 0.2 exp(H).
assert 310*(1+H**2)*(-arb(".2")*H**2/2).exp() < arb("1e-100")
# At k=2 the squared-prime exponent has a nonpositive real growth rate.
assert 31*12*(1+H**2)*(-arb(".63")*(arb(H)/2).cosh()).exp() < arb("1e-100")
assert 2*arb(".25").cos() > arb("1.9")
assert 12*(-arb("1.9")).exp()*(1+8/(arb("1.9")*one.exp())) < arb("4.58")
assert 120*(1+g*g)*(-arb("1.9")*(g/2).cosh()).exp() < arb(".015")
assert (arb("4.58")*arb("1.67")+arb(".015"))/2 < arb("3.84")
assert 2*one.cos() > arb("1.08")
assert 12*(-arb("1.08")).exp()*(1+8/(arb("1.08")*one.exp())) < 16
assert (arb("1.67")+10)*16/2 < 94
assert 2*arb(".75").cos() > arb("1.46")
assert 120*(1+g*g)*(-arb("1.46")*g.cosh()).exp() < arb("1e-48")

assert odd_and_bad(arb(".25")) < arb("2.71")
assert odd_and_bad(one) < 11
assert 2*kernel_envelope(arb(".2"))*arb("1.05").zeta().log() < arb("1.7")

assert 100*12/arb.pi()*2 < 800 and 100*12/arb.pi()*3 < 1200
for k, bound in [(1, 120000), (2, 220000)]:
    assert 200*31/arb.pi()*(1/arb(".14")+k/arb(".14")**2) < bound

U = arb(30)
full_bound = arb("1.36")*(-U/2).exp()+800*(-U).exp()+arb("1e-68")
strict_logged = (arb(".5")-(arb("3.84")+arb("2.71"))*(-U/4).exp()
                 -800*(-U).exp()-1200*(-3*U/4).exp()-arb("1e-67"))
strict_unlogged = (arb(".5")*(1-(-3*U/4).exp())-105*(-U/4).exp()
                   -120000*(-3*U/4).exp()-220000*(-5*U/8).exp()
                   -arb("1.7")*U*(-U/5).exp()-arb("1e-47"))
assert full_bound < arb("4.2e-7")
assert strict_logged > arb(".496") and strict_unlogged > arb(".3139")
assert 120*arb(-7).exp() < arb(".11")
print("Full prime-power upper bound at U=30:", full_bound)
print("Minimum logged negative margin:", strict_logged)
print("Minimum unlogged negative margin after multiplying by U:", strict_unlogged)

# Watkins's largest discriminant at class number three bounds the whole family.
h = arb.pi()/(3*(4*arb(907).sqrt()/arb.pi()).log())
family_mass = (6+arb(907).log())*(1+h*h)*(-64*h*h).exp()
assert family_mass < arb(".070771")
print("Maximum family zero-weight envelope at B=64:", family_mass)
