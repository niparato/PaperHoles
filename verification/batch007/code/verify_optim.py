"""Small algebra checks supporting three independently reconstructed counterexamples.

Run with Python >=3.10. This checks identities, not the validity of paper assumptions;
the assumptions and asymptotic arguments are documented in report.md.
"""
import json
import math
from fractions import Fraction
from pathlib import Path


def check():
    metric = Fraction(101, 100)
    hessian = Fraction(1, 100)
    mu = hessian / metric
    claimed_lower = 1 + (1 - mu)
    assert mu == Fraction(1, 101) < 1 < claimed_lower
    result = {
        "PH2_0994": {
            "mu_f": 1,
            "pullback_metric": str(metric),
            "mu_F_Euclidean": str(hessian),
            "mu_F_intrinsic": str(mu),
            "Theorem3_lower_bound": str(claimed_lower),
        },
        "PH2_1100": {
            "gamma": 0.25,
            "fine_branch_count": 5,
            "sample_v_exponent": math.log(5, 2),
            "total_exponent": 2 + math.log(5, 2),
            "claimed_exponent": 3,
        },
    }
    values = []
    for inner_iterations in [100, 1000, 10000]:
        alpha = (inner_iterations / 2 + 6) / (inner_iterations / 2 + 7)
        r = 4 * alpha - 3
        coefficient = -(3 + r) * alpha ** inner_iterations + r ** (inner_iterations + 1)
        x_coefficient = y_coefficient = -3.0
        for _ in range(2, inner_iterations + 2):
            x_coefficient = r * x_coefficient
            y_coefficient = alpha * y_coefficient + (1 - alpha) * x_coefficient
        assert abs(coefficient - y_coefficient) < 1e-11
        assert abs(coefficient) > 3 * math.exp(-2)
        center_contraction = 0.25 - 2.25 * r ** inner_iterations
        noise_bound = 0.75 + 2.25 * r ** inner_iterations
        assert 0 < center_contraction < 0.25
        assert 2 * center_contraction + noise_bound < 2
        values.append({
            "I": inner_iterations,
            "alpha_power_I": alpha ** inner_iterations,
            "r_power_I": r ** inner_iterations,
            "xi0_coefficient_formula": coefficient,
            "xi0_coefficient_recursion": y_coefficient,
            "center_contraction": center_contraction,
            "endpoint_noise_bound": noise_bound,
        })
    result["PH2_1120"] = {
        "alpha_power_lower": math.exp(-2),
        "xi0_coefficient_abs_lower": 3 * math.exp(-2),
        "values": values,
        "per_candidate_success_upper": "exp(2)*sqrt(2*epsilon)/3",
        "all_candidate_success_upper": "n*K*exp(2)*sqrt(2*epsilon)/3",
    }
    return result


if __name__ == "__main__":
    results = check()
    output = Path(__file__).with_name("optim_verification_results.json")
    output.write_text(json.dumps(results, indent=2) + "\n")
    print(json.dumps(results, indent=2))
