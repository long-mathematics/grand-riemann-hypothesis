# /// script
# requires-python = ">=3.10"
# dependencies = ["python-flint==0.9.0"]
# ///
"""Certify initial Bessel prime signs and the finite-height analytic bounds for 16 fields."""
import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from flint import acb_series, arb, ctx, dirichlet_char

from check_class_three_zero_height import DISCRIMINANTS, reduced_forms, theta_coefficients
from check_level23_bessel_initial import fricke_samples, omitted_prime_powers, panel_bounds, prime_sieve


def initial(d):
    ctx.prec = 160
    # On the shifted Mellin line, c*cos(1)>.11. Fricke handles the
    # negative half. Bound (1+log r)*r^2 by 2r^3 and integrate.
    scale = 2*arb.pi()/arb(d).sqrt()
    q = arb(".11")
    assert scale*arb(1).cos() > q
    shifted_bound = 4*6/((1-(-q).exp())**2*q**4)
    assert shifted_bound < 2*10**7
    coeff = theta_coefficients(reduced_forms(d), 2000)
    prime = prime_sieve(2000)
    rows = [(arb(p).log(), coeff[p]) for p in range(2, 2001)
            if prime[p] and p != d and coeff[p]]
    truncation = omitted_prime_powers(2000)
    samples = fricke_samples(scale, coeff[:801], end=7)
    bounds = panel_bounds(dirichlet_char(d, d-1), rows, truncation, samples, d,
                          scale, shifted_bound)
    upper_unlogged, upper_logged = (entry[0] for entry in bounds)
    assert upper_unlogged < arb("-.01234") and upper_logged < arb("-.1258")
    return f"-{d}: unlogged < {upper_unlogged}, logged < {upper_logged}"


def large_centers():
    ctx.prec = 128
    data = json.loads((Path(__file__).resolve().parents[1]/"output"/"class_three_zeros.json").read_text())
    height = data["height"]
    assert height == 2048 and [-f["discriminant"] for f in data["fields"]] == list(DISCRIMINANTS)
    s = acb_series([2, 1], 2)
    z = s.zeta()
    for field in data["fields"]:
        d = -field["discriminant"]
        bounds = field["bessel_upper_units_1e-12"]
        for name, maximum in [("prime", ".038"), ("prime_tilt", ".190"),
                              ("square", "1.121"), ("square_tilt", "5.595")]:
            assert bounds[name] < arb(maximum)*10**12
        v = s.dirichlet_l(dirichlet_char(d, d-1))
        abelian = (3-arb.pi().log()+arb(1).digamma()+2*(z[1]/z[0]).real
                   +(d/arb.pi()).log()+arb("1.5").digamma()+2*(v[1]/v[0]).real)
        assert abelian < arb("6.572")
        assert 6+arb(d).log() < 13
    u = arb(30)
    # Double the old shifted-contour bounds to absorb all conductor changes.
    log_margin = (arb(".5")-arb(".038")-
                  ((arb("1.121")+arb("4.58")*arb("6.572"))/2+arb("2.71"))*(-u/4).exp()
                  -1600*(-u).exp()-2400*(-3*u/4).exp()-arb("1e-90"))
    no_log_margin = (arb(".5")*(1-(-3*u/4).exp())-arb(".190")-
                     ((arb("5.595")+16*arb("6.572"))/2+11)*(-u/4).exp()
                     -240000*(-3*u/4).exp()-440000*(-5*u/8).exp()
                     -arb("1.7")*u*(-u/5).exp()-arb("1e-90"))
    assert log_margin > arb(".4518") and no_log_margin > arb(".1436")
    print("At U >= 30, the logged and U times unlogged negative margins exceed",
          log_margin, no_log_margin, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--large-only", action="store_true")
    args = parser.parse_args()
    large_centers()
    if not args.large_only:
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            for results in pool.map(initial, DISCRIMINANTS):
                print(results, flush=True)
