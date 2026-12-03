# /// script
# requires-python = ">=3.10"
# dependencies = ["numpy==2.5.5", "python-flint==0.9.0"]
# ///
"""Certify the width, sign margin and curvature threshold of the fixed average."""

from flint import acb, arb, ctx

from check_level23_fixed_smooth_spectrum import zero_brackets


HEIGHT = 4096
BUDGET = "0.000706"
COFACTORS = ((1, 1), (2, -1), (3, -1), (6, 1), (8, 1), (13, -1))


def reciprocal_budget(brackets):
    b = 32
    s = arb(b) + arb(1) / 2
    log2 = arb(2).log()
    euler_error = 2 * (log2 * arb(2)**(-s)
                       + arb(2)**(1-s) * (log2/(s-1) + 1/(s-1)**2))
    arch = (arb(23).sqrt()/(2*arb.pi())).log() + s.digamma()
    signed_remaining = ((arch + euler_error)/b
                        - 2*sum(1/(b*b+hi**2) for _, hi in brackets))
    comparison = 1 + (s*s + arb(1)/4)/(HEIGHT**2 - arb(1)/4)
    return signed_remaining * comparison / 2


def main():
    ctx.prec = 352
    brackets = zero_brackets()
    ctx.prec = 96
    allocated = reciprocal_budget(brackets)
    v = arb(BUDGET)
    variance = v + 2*allocated
    assert 0 < allocated < arb("0.000704872") < v
    assert variance < arb("0.002115743")
    logs = [(arb(n).log(), sign) for n, sign in COFACTORS]
    cutoff = arb(27)/2

    def transform(s):
        numerator = sum(sign*(-s*logn).exp() for logn, sign in logs)
        edge = arb(2)/9 * (-s*cutoff.log()).exp()
        return (numerator/s-edge)/((s+1)*(s+2))

    drift = transform(arb(1)/2)/2
    filtered = arb(0)
    curvature = arb(0)
    for lo, hi in brackets:
        amplitude = 2*abs(transform(acb(arb(1)/2, lo.union(hi)))).upper()
        filtered += amplitude*(-v*lo**2/2).exp()
        curvature += amplitude*min(arb(1), (variance*hi**2/2).upper())
    # On RH the positive-ordinate reciprocal-square mass is at most allocated.
    high_coeff = sum(arb(1)/arb(n).sqrt() for n, _ in COFACTORS)/HEIGHT
    high_coeff += arb(2)/(9*cutoff.sqrt())
    curvature += 2*allocated*high_coeff
    print("Gaussian variance allocation upper bound:", allocated)
    print("Variance proxy upper bound:", variance)
    print("Square drift:", drift)
    print("Filtered low-zero amplitude upper bound:", filtered)
    print("Unconditional upper bound for the limiting supremum:", filtered-drift)
    print("Curvature upper bound under RH:", curvature)
    assert drift > arb("0.04526771")
    assert filtered < arb("0.027636")
    assert filtered-drift < arb("-0.0176")
    assert curvature < arb("0.00971")


if __name__ == "__main__":
    main()
