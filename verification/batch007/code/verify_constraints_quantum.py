#!/usr/bin/env python3
"""Reproduce selected algebra for PH2_1086 and PH2_1091, using only stdlib.

Run: python verify_constraints_quantum.py
The JSON is written beside this script. Fractions are exact; decimal values
are only display aids. These calculations do NOT replace checking all paper
assumptions, the SDE's well-posedness, or the cryptographic definitions.
No counterexample is posited or calculated for PH2_1105.
"""

import json
from fractions import Fraction as F
from pathlib import Path


def number(q):
    q = F(q)
    return {"exact": str(q), "decimal": float(q)}


def derivative(poly):
    return [i * F(a) for i, a in enumerate(poly)][1:]


def evaluate(poly, x):
    return sum((F(a) * x**i for i, a in enumerate(poly)), F(0))


def integral_interval(poly):
    # Exact integral of the polynomial over [-1, 1].
    return sum((F(2) * a / (i + 1) for i, a in enumerate(poly)
                if i % 2 == 0), F(0))


def constraints():
    alpha, epsilon = F(100), F(1, 100)
    beta = alpha * epsilon / 2
    c = beta / (2 * (beta + 1))
    endpoint_mass = c / beta
    normalization = 2 * c + 2 * endpoint_mass
    boundary_mass = 2 * endpoint_mass
    second_moment = c * F(2, 3) + 2 * endpoint_mass
    assert normalization == 1
    assert boundary_mass == F(2, 3) and second_moment == F(7, 9)

    # L phi = phi'' inside; L phi(-1) = beta phi'(-1),
    # L phi(1) = -beta phi'(1). Integrate each term independently.
    ibp = []
    polynomials = [[0] * k + [1] for k in range(9)]
    polynomials.append([1, 2, 3, 4, 5])
    for p in polynomials:
        dp = derivative(p)
        interior = c * integral_interval(derivative(dp))
        boundary = endpoint_mass * beta * (
            evaluate(dp, -1) - evaluate(dp, 1))
        assert interior + boundary == 0
        ibp.append({"coefficients_ascending": p,
                    "interior_integral": number(interior),
                    "boundary_integral": number(boundary),
                    "total": number(interior + boundary)})

    # Unit ball: surface area / volume = d. The common normalizing
    # denominator is V_d(1 + d/beta), so V_d cancels in these ratios.
    d = 2
    volume_mass = beta / (beta + d)
    disk_boundary_mass = F(d) / (beta + d)
    disk_target_moment = F(d, d + 2)
    disk_second_moment = volume_mass * disk_target_moment + disk_boundary_mass
    assert volume_mass + disk_boundary_mass == 1
    assert disk_boundary_mass == F(4, 5)
    assert disk_second_moment == F(9, 10)
    radial_ibp = []
    for k in range(1, 5):
        # phi = r^(2k): volume-average Delta phi = 2kd;
        # boundary Delta_surface phi = 0 and d_n phi = 2k.
        interior = volume_mass * 2 * k * d
        boundary = disk_boundary_mass * (-beta * 2 * k)
        assert interior + boundary == 0
        radial_ibp.append({"phi": f"r^{2*k}",
                           "interior_integral": number(interior),
                           "boundary_integral": number(boundary),
                           "total": number(interior + boundary)})
    return {
        "parameters": {"alpha": number(alpha), "epsilon": number(epsilon),
                       "beta": number(beta)},
        "interval": {
            "interior_density": number(c), "mass_per_endpoint": number(endpoint_mass),
            "normalization": number(normalization), "boundary_mass": number(boundary_mass),
            "second_moment": number(second_moment), "target_second_moment": number(F(1, 3)),
            "W2_lower_bound_from_2_Lipschitz_x_squared": number((second_moment - F(1, 3)) / 2),
            "integration_by_parts_checks": ibp},
        "disk": {
            "volume_mass": number(volume_mass), "boundary_mass": number(disk_boundary_mass),
            "second_moment": number(disk_second_moment),
            "target_second_moment": number(disk_target_moment),
            "W2_lower_bound_from_2_Lipschitz_radius_squared": number((disk_second_moment - disk_target_moment) / 2),
            "radial_integration_by_parts_checks": radial_ibp},
        "analytic_identity": "Integral L(phi) d(pi) = c[phi'(1)-phi'(-1)] + c[phi'(-1)-phi'(1)] = 0",
        "limitation": "Polynomial checks illustrate the analytic integration-by-parts identity; they do not prove existence or uniqueness of an SDE solution."
    }


def quantum():
    # Computational-basis order 00, 01, 10, 11. H tensor H is rational.
    hh = [[F((-1) ** ((i & j).bit_count()), 2) for j in range(4)]
          for i in range(4)]
    state00 = [F(1), F(0), F(0), F(0)]

    def transform(v):
        return [sum((hh[i][j] * v[j] for j in range(4)), F(0))
                for i in range(4)]

    def equal_probability(v):
        amplitudes = transform(v)
        return amplitudes[0]**2 + amplitudes[3]**2

    amplitudes00 = transform(state00)
    probability00 = equal_probability(state00)
    assert probability00 == F(1, 2)

    # Analytic lemma for EVERY density matrix tau:
    # <00|tau|00> >= 1-eps => D(tau, |00><00|) <= sqrt(eps).
    # Measuring P_equal = (I + X tensor X)/2 changes its probability by
    # at most D, hence p_equal <= min(1, 1/2 + sqrt(eps)).
    # Evaluate the bound and independently check it on exact rational
    # normalized pure states a|00> + b|11>; this is not a general proof.
    checks = []
    for t in [F(0), F(1, 1000000), F(1, 100), F(1, 2), F(1)]:
        a, b = (1 - t*t) / (1 + t*t), 2*t / (1 + t*t)
        assert a*a + b*b == 1
        v = [a, F(0), F(0), b]
        eps = 1 - a*a
        assert eps == b*b
        probability = equal_probability(v)
        upper_bound = min(F(1), F(1, 2) + abs(b))
        assert probability == F(1, 2) + a*b
        assert probability <= upper_bound
        checks.append({"a": number(a), "b": number(b), "epsilon": number(eps),
                       "X_equal_probability": number(probability),
                       "common_state_upper_bound": number(upper_bound)})
    return {
        "basis_order": ["00", "01", "10", "11"],
        "H_tensor_H": [[str(x) for x in row] for row in hh],
        "X_amplitudes_for_00": [str(x) for x in amplitudes00],
        "X_equal_probability_for_00": number(probability00),
        "universal_analytic_bound": "p_Z(00) >= 1-epsilon implies p_X(equal) <= min(1, 1/2 + sqrt(epsilon))",
        "exact_rational_examples": checks,
        "limitation": "The universal bound uses the analytic trace-distance inequality. Finite examples do not establish the universal bound or validate the commitment attack's protocol assumptions."
    }


def main():
    result = {
        "scope": "独立した代数検算。数値・有理数チェックは、論文の全仮定、SDEの解の存在・一意性、暗号の定義の検証を代替しない。",
        "arithmetic": "Python standard library; exact Fraction arithmetic throughout calculations",
        "PH2_1086": constraints(),
        "PH2_1091": quantum(),
        "PH2_1105": {"classification": "UNDECIDED", "calculation_performed": False,
                      "reason": "No target claim or counterexample was supplied; none is invented here."},
        "all_assertions_passed": True
    }
    output = Path(__file__).with_name("verify_constraints_quantum_results.json")
    output.write_text(json.dumps(result, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"all_assertions_passed": True, "output": str(output)}, ensure_ascii=False))


if __name__ == "__main__":
    main()
