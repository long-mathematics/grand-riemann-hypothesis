# /// script
# requires-python = ">=3.10"
# dependencies = ["python-flint==0.9.0"]
# ///
"""Verify the genus-three CM values for the conductor-108 Artin factor.

Run `uv run verify_level108_cm.py` with PARI/GP (`gp`) on PATH.
The companion GP program certifies the field and class group and constructs
the symplectic bases. FLINT evaluates the Riemann theta functions with
rigorous error bounds. Type i negates sqrt(-3) at the i-th real cubic root
in increasing order. The ideal classes are O, J=bar(P)/P, and bar(J).

The numerical checks distinguish the conjugates in the CM reciprocity
argument of level108_hilbert_class_reduction.tex. All printed values are enclosures.
"""

import json
import subprocess
from pathlib import Path

from flint import acb, acb_mat, arb, arb_mat, ctx, fmpz_poly


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def ideal_bases():
    program = Path(__file__).with_suffix(".gp")
    result = subprocess.run(
        ["gp", "-fq", "-s", "256M", str(program)], capture_output=True, text=True, check=False
    )
    if result.returncode or result.stderr:
        raise RuntimeError(f"PARI/GP failed\n{result.stderr or result.stdout}")
    bases = {}
    for line in result.stdout.splitlines():
        cm_type, ideal_class, denominator, rows = json.loads(line)
        key = (cm_type, ideal_class)
        require(key not in bases and denominator > 0, f"invalid basis record {key}")
        bases[key] = acb_mat(rows) / denominator
    require(
        set(bases) == {(i, j) for i in (1, 2, 3) for j in (0, 1, 2)},
        "expected all nine polarized ideals",
    )
    return bases


def type_embeddings(roots, cm_type):
    """Embed 1,t,t^2,w,tw,t^2w for B=T(w), checking each polarization sign."""
    rows = []
    for index, t in enumerate(roots, start=1):
        w = acb(0, arb(3).sqrt())
        if index == cm_type:
            w = -w
        u = 5 * t**2 - 17 * t - 61
        v = 4 * t**2 - 13 * t - 53
        twist = (-u, v, 1)[cm_type - 1]
        xi = -twist / ((t**2 - 6 * t - 6) * w)
        require(
            xi.imag > 0, f"polarization sign at embedding {index} of type {cm_type}"
        )
        rows.append([1, t, t**2, w, t * w, t**2 * w])
    return acb_mat(rows)


def theta_ratio(embeddings, basis):
    periods = embeddings * basis
    left = acb_mat([[periods[i, j] for j in range(3)] for i in range(3)])
    right = acb_mat([[periods[i, j + 3] for j in range(3)] for i in range(3)])
    tau = left.inv() * right
    # The exact Riemann form gives symmetry by the bilinear relations.
    # Check compatibility of the enclosures and Sylvester's criterion.
    require(tau.overlaps(tau.transpose()), "asymmetric period matrix")
    for size in (1, 2, 3):
        minor = arb_mat([[tau[i, j].imag for j in range(size)] for i in range(size)])
        require(minor.det() > 0, f"nonpositive leading minor of order {size}")

    theta = tau.theta(acb_mat(3, 1))
    # FLINT packs the characteristic (a,b) into two three-bit integers.
    even = [
        value
        for index, value in enumerate(theta)
        if ((index >> 3) & (index & 7)).bit_count() % 2 == 0
    ]
    require(len(even) == 36, "incorrect number of even characteristics")
    moment = sum(value**24 for value in even)
    require(0 not in moment, "denominator enclosure contains zero")
    return sum(value**48 for value in even) / moment**2


def check_near(value, millionths):
    """Check the whole enclosure against exact integer bounds."""
    scaled = value * 1_000_000
    require(
        scaled > millionths - 1 and scaled < millionths + 1,
        f"outside the interval centered at {millionths} millionths: {value}",
    )


def main():
    ctx.prec = 320
    bases = ideal_bases()
    root_balls = fmpz_poly([-42, -24, 0, 1]).complex_roots()
    require(
        len(root_balls) == 3
        and all(m == 1 and r.imag.is_zero() for r, m in root_balls),
        "expected three simple real roots",
    )
    roots = sorted([r for r, _ in root_balls], key=lambda r: float(r.real))
    require(roots[0].real < roots[1].real < roots[2].real, "overlapping cubic roots")

    # Per type, approximate values (in millionths) of g(O), Re g(J), Im g(J).
    reference = [
        (99_206, 315_112, 45_951),
        (84_206, 122_321, -15_497),
        (83_333, 80_508, -251_305),
    ]
    orbit = {}
    for cm_type, (principal_re, other_re, other_im) in enumerate(reference, 1):
        embeddings = type_embeddings(roots, cm_type)
        for ideal_class in (0, 1, 2):
            value = theta_ratio(embeddings, bases[cm_type, ideal_class])
            orbit[cm_type, ideal_class] = value
            print(f"type {cm_type}, class {ideal_class}: {value.str(18)}")
        principal, other, conjugate = (orbit[cm_type, j] for j in (0, 1, 2))
        check_near(principal.real, principal_re)
        require(0 in principal.imag, "principal CM value incompatible with reality")
        check_near(other.real, other_re)
        check_near(other.imag, other_im)
        check_near(conjugate.real, other_re)
        check_near(conjugate.imag, -other_im)
        require(conjugate.overlaps(other.conjugate()), "conjugate values incompatible")

    values = list(orbit.values())
    require(
        all(not a.overlaps(b) for i, a in enumerate(values) for b in values[:i]),
        "two of the nine CM value enclosures overlap",
    )

    # The embeddings fixing the real cube root give the three real points.
    # Either other embedding picks one of the two conjugates in each type.
    real_trace = sum(orbit[i, 0].real for i in (1, 2, 3))
    require(
        26_674 < real_trace * 100_000 < 26_675, "real trace outside stated interval"
    )
    for choice in range(8):
        other_trace = sum(orbit[i + 1, 1 + ((choice >> i) & 1)] for i in range(3))
        require(
            51_794 < other_trace.real * 100_000 < 51_795,
            "real part of conjugate trace outside stated interval",
        )
        require(0 not in other_trace.imag, "could not certify a nonreal trace")
    print(f"Real trace: {real_trace.str(25)}")
    print("Real part of either other trace lies in (0.51794, 0.51795).")


if __name__ == "__main__":
    main()
