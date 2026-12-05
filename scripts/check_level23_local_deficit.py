# /// script
# requires-python = ">=3.10"
# dependencies = ["numpy==2.5.5", "python-flint==0.9.0"]
# ///
"""Certify the level-23 local splitting-prime deficit at every real center."""
import argparse
from bisect import bisect_right
from itertools import chain

from flint import arb, ctx

from check_class_three_prime_products import cubic_invariants, quadratic_mass, sextic_witness
from check_class_three_zero_height import reduced_forms, theta_coefficients
from check_level23_principal_crossings import represented_primes


def scaled_floor(value, scale):
    lower = (value * scale).floor().unique_fmpz()
    if lower is None:
        raise ArithmeticError(f"Increase the ball precision for {value}")
    return int(lower)


def certify_centers(primes, ratio, limit, start=1):
    """Use the supplied complete sorted prime list up to ratio*limit."""
    scale = 2**64
    logs = [0]
    harmonic = [0]
    for p in primes:
        log_p = arb(p).log()
        logs.append(logs[-1] + scaled_floor(log_p, scale))
        harmonic.append(harmonic[-1] + scaled_floor(log_p / p, scale))

    log_ratio = scaled_floor(arb(ratio).log(), scale)
    count = bisect_right(primes, limit)
    worst_at = None
    worst_square = None
    first_center = bisect_right(primes, start - 1)
    for q in chain([start], primes[first_center:count], [limit]):
        left = bisect_right(primes, q // ratio)
        center = bisect_right(primes, q)
        right = bisect_right(primes, q * ratio)
        # Upper bound for the weighted prime sum, multiplied by R*2^64.
        first = ratio * (logs[center] - logs[left] + center - left)
        first -= q * (harmonic[center] - harmonic[left])
        second = ratio * q * (harmonic[right] - harmonic[center] + right - center)
        second -= logs[right] - logs[center]
        lower = (ratio - 1) * q * log_ratio - 6 * (first + second)
        if lower <= 0:
            raise ArithmeticError(f"Deficit sign unresolved at center {q}")
        # Among centers at least 59, minimize the exact lower bound on B/sqrt(x).
        if q >= 59 and (worst_at is None or lower**2 * worst_at < worst_square * q):
            worst_at, worst_square = q, lower**2
    if worst_at is not None:
        margin = (arb(worst_square) / (ratio * worst_at)).sqrt() / scale
        print(f"Least certified normalized knot bound at q={worst_at}: {margin}")
    print(f"Certified every real center in [{start},{limit}], including {count - first_center} completely split primes.")
    return count - first_center


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--limit", type=int, default=10**8)
    args = parser.parse_args()
    if not 1 <= args.limit <= (2**63-1)//4:
        parser.error("require a positive center cutoff whose quadruple fits in int64")
    ctx.prec = 160
    coeff = theta_coefficients(reduced_forms(23), 230)
    mass = (2 + arb.const_euler() - (4*arb.pi()).log() + quadratic_mass(23)
            + 2*cubic_invariants(23, coeff)[1])
    kernel = sextic_witness(23, 4, coeff, mass)
    t = arb(5)/2
    bound = 8*(t-2) - t*mass + 2*kernel
    assert arb("0.71920") < bound < arb("0.71921")
    print(f"RH lower margin for B/sqrt(x): {bound}", flush=True)
    primes = list(chain.from_iterable(represented_primes(4 * args.limit)))
    count = certify_centers(primes, 4, args.limit)
    if args.limit == 10**8:
        assert count == 959887


if __name__ == "__main__":
    main()
