# /// script
# requires-python = ">=3.10"
# dependencies = ["python-flint==0.9.0"]
# ///
"""Certify derivative signs for the Fricke kernels of conductors 23 and 108."""
from flint import arb, ctx, fmpq, fmpq_poly


def check(conductor, strides, order, points, target, error):
    cutoff = 400
    coeff = [0] * (cutoff + 1)
    coeff[1] = 1
    for stride in strides:
        for k in range(stride, cutoff + 1, stride):
            for n in range(cutoff, k - 1, -1):
                coeff[n] -= coeff[n - k]
    xpoly = fmpq_poly([0,1])
    poly = fmpq_poly([1])
    for _ in range(order):
        poly = (fmpq(1, 2)-xpoly)*poly + xpoly*poly.derivative()
    assert poly.degree() == order
    coef = list(map(arb, poly.coeffs()))
    bound = sum(abs(v) for v in coef) * (2*order)**order
    for v, expected in zip(points, target):
        u = arb(v[0])/v[1]
        X = 2*arb.pi()*u.exp()/arb(conductor).sqrt()
        q = (-X/2).exp()
        err = bound*q**(cutoff+1)*(cutoff+1-cutoff*q)/(1-q)**2
        value = arb(0)
        for n in range(1,cutoff+1):
            if coeff[n]:
                y = n*X
                p = arb(0)
                for a in reversed(coef):
                    p = p*y+a
                value += coeff[n]*(-y).exp()*p
        value = (value + arb(0,err.upper()))*(u/2).exp()
        print(conductor, v, value)
        assert arb(expected)*value > 0 and abs(value-arb(expected)) < arb(error)


if __name__ == "__main__":
    ctx.prec = 128
    check(23, (1, 23), 11, [(1,4),(3,4),(5,4),(7,4),(9,4),(13,5),(3,1)],
          ["-9256","33558","-79063","86331","-68449","23803","-2039"], "0.5")
    check(108, (6, 18), 5, [(1,8),(1,2),(5,4),(2,1),(3,1)],
          ["-0.129","0.878","-5.624","6.230","-1.488"], "0.001")
