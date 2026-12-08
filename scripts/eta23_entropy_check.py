#!/usr/bin/env python3
"""Independent floating-point check of the eta23 entropy identity.

This is a normalization check, not an interval certificate or a zero test.
The one-dimensional Mellin derivative and the two-dimensional modular
integral use different formulas. Requires numpy and mpmath.
"""

import argparse
import json
import math
from pathlib import Path

import mpmath as mp
import numpy as np
from numpy.polynomial.legendre import leggauss


def eta_imaginary(t):
    q = mp.exp(-2 * mp.pi * t)
    return mp.exp(-mp.pi * t / 12) * mp.qp(q)


def independent_constants():
    mp.mp.dps = 45
    p = mp.mpf(23)
    root = mp.findroot(lambda x: x**3 - x - 1, (1, 2))
    kappa = 3 * mp.log(root)

    def f_scaled(y):
        return eta_imaginary(y / mp.sqrt(p)) * eta_imaginary(y * mp.sqrt(p))

    cuts = [1, 2, 4, 8, 16, 32, mp.inf]
    lam = mp.quad(lambda y: f_scaled(y) * (1 + 1 / y), cuts)
    dlam = mp.quad(lambda y: f_scaled(y) * mp.log(y) * (1 - 1 / y), cuts)
    ell_rho = dlam / lam - mp.log(mp.sqrt(p) / (2 * mp.pi)) + mp.euler

    eps = [0] + [1 if pow(a, 11, 23) == 1 else -1 for a in range(1, 23)]
    l0 = -sum(mp.mpf(eps[a]) * a for a in range(1, 23)) / p
    dell0 = -mp.log(p) + sum(
        eps[a] * mp.loggamma(mp.mpf(a) / p) for a in range(1, 23)
    ) / l0
    ell_epsilon = -dell0 - mp.log(p / mp.pi) + mp.euler + mp.log(2)
    entropy = (
        2 * mp.euler
        + mp.log(8 * mp.pi**2 / (p ** mp.mpf("1.5") * kappa))
        - ell_epsilon
        - ell_rho
    )
    return {
        "alpha": str(root),
        "kappa_from_unit": str(kappa),
        "Lrho_log_derivative_1_from_Mellin": str(ell_rho),
        "Lepsilon_log_derivative_1_from_Gamma_values": str(ell_epsilon),
        "KL_entropy_predicted": str(entropy),
        "completed_L_1_from_Mellin": str(lam),
        "completed_L_1_minus_log_alpha": str(lam - mp.log(root)),
    }


def log_eta_abs(z, terms=200):
    """Vectorized log absolute eta, with Im(z) >= sqrt(3)/(2*23)."""
    q = np.exp(2j * np.pi * z)
    q_power = q.copy()
    result = -np.pi * np.imag(z) / 12
    for _ in range(terms):
        result += np.log(np.abs(1 - q_power))
        q_power *= q
    return result


def modular_integrals(order, y_max=80.0):
    """Integrate on 24 SL2(Z) tiles for Gamma0(23), without sampling.

    On the standard fundamental domain, the cosets are I and ST^j,
    0 <= j < 23. Absolute eta transformations give
      H(Iz) = y |eta(z) eta(23z)|^2,
      H(ST^j z) = y/23 |eta(z) eta((z+j)/23)|^2.
    H = y |f|^2. Gauss-Legendre quadrature is deliberately nonrigorous.
    """
    nodes, weights = leggauss(order)
    xs = nodes / 2
    wx = weights / 2
    kappa = 0.0
    log_moment = 0.0
    for x, weight_x in zip(xs, wx):
        y_min = math.sqrt(1 - x * x)
        ys = (y_max - y_min) * (nodes + 1) / 2 + y_min
        wy = weights * (y_max - y_min) / 2
        z = x + 1j * ys
        log_eta_z = log_eta_abs(z)
        log_h0 = np.log(ys) + 2 * (log_eta_z + log_eta_abs(23 * z))
        log_hj = (
            np.log(ys[:, None] / 23)
            + 2 * (
                log_eta_z[:, None]
                + log_eta_abs((z[:, None] + np.arange(23)[None, :]) / 23)
            )
        )
        log_h = np.column_stack((log_h0, log_hj))
        h = np.exp(log_h)
        kappa += weight_x * np.dot(wy / ys**2, h.sum(axis=1))
        log_moment += weight_x * np.dot(wy / ys**2, (h * log_h).sum(axis=1))
    kl = log_moment / kappa + math.log(8 * math.pi / kappa)
    return {
        "quadrature_order_each_axis": order,
        "upper_y_cutoff": y_max,
        "eta_product_terms": 200,
        "kappa_from_modular_integral": kappa,
        "integral_H_log_H": log_moment,
        "KL_entropy_from_modular_integral": kl,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--orders", type=int, nargs="+", default=[72, 108, 144])
    parser.add_argument("--output", type=Path)
    parser.add_argument("--check", action="store_true", help="require agreement within 2e-12")
    args = parser.parse_args()
    constants = independent_constants()
    checks = [modular_integrals(n) for n in args.orders]
    target_entropy = float(constants["KL_entropy_predicted"])
    target_kappa = float(constants["kappa_from_unit"])
    for check in checks:
        check["entropy_difference"] = check["KL_entropy_from_modular_integral"] - target_entropy
        check["norm_difference"] = check["kappa_from_modular_integral"] - target_kappa
        if args.check and not (abs(check["entropy_difference"]) < 2e-12
                               and abs(check["norm_difference"]) < 2e-12):
            raise ArithmeticError(f"Normalization mismatch at order {check['quadrature_order_each_axis']}")
    result = {
        "status": "Floating-point normalization check; not a rigorous certificate or RH proof",
        "independent_constants": constants,
        "modular_quadrature": checks,
    }
    output = json.dumps(result, indent=2) + "\n"
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(output)
    print(output, end="")


if __name__ == "__main__":
    main()
