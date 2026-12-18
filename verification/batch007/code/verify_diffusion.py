"""Independent numerical and symbolic checks for batch 7, PH2_1057/1074.

This script verifies calculations; the assumptions and classification are
examined separately in the report. Python 3, numpy, scipy, sympy are required.
"""

import json
import math
from pathlib import Path

import numpy as np
import sympy as sp
from scipy.integrate import quad
from scipy.linalg import expm
from scipy.stats import poisson


def scorefusion():
    # Reference laws: dX = +/-3 sin(X) dt + dW, X(0)~N(0,1), T=1.
    # Weights are 1/2,1/2. The theorem's candidate is Brownian motion.
    def brownian_objective(initial_variance):
        v = initial_variance
        initial_kl = (v - 1 - math.log(v)) / 2
        energy = 9 / 4 - 9 * math.exp(-2 * v) * (1 - math.exp(-2)) / 8
        return initial_kl + energy

    # Comparator with unchanged initial law: dX=-1.15 X dt+dW.
    kappa = 1.15
    def integrand(t):
        v = math.exp(-2 * kappa * t) + (1 - math.exp(-2 * kappa * t)) / (2 * kappa)
        return (kappa * kappa * v + 4.5 * (1 - math.exp(-2 * v))) / 2
    ou_value, ou_quadrature_error = quad(integrand, 0, 1, epsabs=1e-12, epsrel=1e-12)

    # The true barycenter is the normalized geometric mean of path densities:
    # dQ*/dW = exp[-(9/2) integral sin^2(X_t)dt] / Z.
    # Fourier Feynman--Kac calculation of Z on the pi-periodic potential.
    # Discarding |mode|>cutoff loses at most P[Poisson(2.25)>cutoff].
    spectral = []
    for cutoff in (16, 32):
        mode = np.arange(-cutoff, cutoff + 1)
        matrix = (np.diag(-2 * mode * mode - 2.25)
                  + np.diag(np.full(2 * cutoff, 1.125), 1)
                  + np.diag(np.full(2 * cutoff, 1.125), -1))
        initial = np.zeros(2 * cutoff + 1)
        initial[cutoff] = 1
        coeff = expm(matrix) @ initial
        z = float(np.dot(coeff, np.exp(-2.0 * mode * mode)))
        spectral.append({"cutoff": cutoff, "Z": z, "objective": -math.log(z),
                         "truncation_mass_bound_excluding_roundoff": float(poisson.sf(cutoff, 2.25))})

    return {
        "reference_drifts": ["+3 sin(x)", "-3 sin(x)"],
        "sigma": 1, "T": 1, "initial_laws": "N(0,1)",
        "theorem_candidate": brownian_objective(1),
        "initial_variance_half_comparator": brownian_objective(0.5),
        "fixed_initial_OU_kappa": kappa,
        "fixed_initial_OU_comparator": ou_value,
        "OU_quad_error_estimate": ou_quadrature_error,
        "geometric_barycenter_spectral": spectral,
    }


def evodiff():
    a, s, ap, sp_, x, noise = sp.symbols("alpha sigma alpha_prev sigma_prev x noise", nonzero=True)
    data = (x - s * noise) / a
    eq43 = sp_ / s * x + (ap - sp_ * a / s) * data
    eq44 = ap / a * x + (sp_ - ap * s / a) * noise
    diff = sp.simplify(eq43 - eq44)
    # x0=0, x=(4/5)Z, alpha=3/5, sigma=4/5;
    # previous alpha=4/5, sigma=3/5; ideal noise prediction=Z.
    r = sp.Rational
    input_scale = r(4, 5)
    l_data = r(3, 5)
    n_data = r(0)
    l_noise = r(16, 15)
    n_noise = -r(7, 15)
    return {
        "symbolic_eq43_minus_eq44": str(diff),
        "gaussian_example_input_scale": str(input_scale),
        "both_output_scales": str(l_data + n_data),
        "both_conditional_variances": str((l_data + n_data) ** 2),
        "noise_sum_of_component_variances": str(l_noise ** 2 + n_noise ** 2),
        "noise_twice_covariance": str(2 * l_noise * n_noise),
        "note": "The Gaussian example does NOT satisfy independence of both decompositions. It refutes the proof's independence inference, not a conditional theorem under that extra assumption.",
    }


if __name__ == "__main__":
    result = {"PH2_1057": scorefusion(), "PH2_1074": evodiff()}
    output = Path(__file__).with_name("diffusion_verification_results.json")
    output.write_text(json.dumps(result, ensure_ascii=False, indent=2) + "\n")
    print(json.dumps(result, ensure_ascii=False, indent=2))
