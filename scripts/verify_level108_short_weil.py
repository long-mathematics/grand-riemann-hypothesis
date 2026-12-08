# /// script
# requires-python = ">=3.10"
# dependencies = ["python-flint>=0.6"]
# ///
"""Verify the conductor-108 short-support Weil bounds with Arb."""

from flint import arb as R, ctx
ctx.prec = 100
ell = R(7).log()
p = ell / (2*R(7).sqrt())
b = (3*R(3).sqrt()/R.pi()).log() - R.const_euler() - 2*R(2).log()
def q(t):
    return -(t/4).tanh().log()

for L, r, m, cap in [(R(2), R(19)/200, 4, 987),
                     (R(43)/20, R(1)/80, 13, 993)]:
    d = L/128
    c = L/(4*(L/2).sinh())
    assert (m-1)*d < L-ell < m*d
    total = R(0)
    for j in range(1, 65):
        t = j*d
        D = b + (q(t)+q(L-t))/2 + c-r - (p if j <= m else 0)
        assert D > R(27)/100
        total += 1/D
    assert c*total/64 < R(cap)/1000

print("Certified both Weil bounds on the 64 pairs of bins.")
