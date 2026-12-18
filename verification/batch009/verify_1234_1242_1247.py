#!/usr/bin/env python3
"""Independent arithmetic checks for PaperHoles batch 9, cases 1234/1242/1247.

Written during the present audit; does not import or execute previous cert.py files.
Only the stated arithmetic identities/inequalities are machine checked. Establishing
that the examples satisfy the papers' assumptions, deriving the ODEs, the SGD
expectation bound, the CTS allocation/KKT argument, and inclusion of event A in
the error event are ANALYTICAL checks in the accompanying report, not automated
proof verification. Floating-point ODE roots are illustrations; the strict AGM
separation and Bernoulli event inequalities below use exact rational arithmetic.

Usage: python verify_1234_1242_1247.py
Python standard library only. Writes verify_1234_1242_1247_results.json beside itself.
"""

import json
import math
from decimal import Decimal, localcontext
from fractions import Fraction as Q
from pathlib import Path


def qstr(q):
    return str(q)


def bisect(f, lo, hi):
    assert f(lo) < 0 < f(hi)
    for _ in range(80):
        mid = (lo + hi) / 2
        if f(mid) > 0:
            hi = mid
        else:
            lo = mid
    return (lo + hi) / 2


def check_1234():
    # Cutoff normalization, and arithmetic in the analytically derived bounds.
    cutoff_integral = Q(math.factorial(5) ** 2, math.factorial(11))
    assert 2772 * cutoff_integral == 1
    agm_upper = Q(1, 32) + Q(1, 16) + Q(1, 4) + Q(1, 32)
    sde_lower = Q(1, 2)
    assert agm_upper == Q(3, 8)
    assert sde_lower - agm_upper == Q(1, 8)
    # Integral of (4-Y)/(1-Y^2), for Y(0)=0, T=1/256.
    integral = lambda y: 4 * math.atanh(y) + 0.5 * math.log1p(-y * y)
    correct_root = bisect(lambda y: integral(y) - 0.25, 0.0, 0.5)
    eq8_root = bisect(lambda y: integral(y) - 4.0, 0.0, 0.99)
    return {
        "cutoff_integral": qstr(cutoff_integral),
        "agm_expectation_upper_bound": qstr(agm_upper),
        "printed_sde_expectation_lower_bound": qstr(sde_lower),
        "weak_approximation_error_lower_bound": qstr(sde_lower - agm_upper),
        "ode_initial_value": 0,
        "ode_end_time": "1/256",
        "correct_constant_preconditioner_ode": "Y'=64(1-Y^2)/(4-Y)",
        "correct_ode_endpoint_approx": correct_root,
        "printed_equation_2_ode": "Y'=32768(1-Y^2)",
        "printed_equation_2_endpoint_exact": "tanh(128)",
        "printed_equation_2_endpoint_float": math.tanh(128),
        "printed_equation_8_ode": "Y'=1024(1-Y^2)/(4-Y)",
        "printed_equation_8_endpoint_approx": eq8_root,
        "analytical_dependencies": [
            "Cutoff smoothness and bounded-gradient assumptions",
            "Invariant region 1<=r<=2, y<=0, abs(z)<=1/2",
            "Gradient-flow projection estimate and conditional second-moment bound",
            "Derivation of all three ODEs; bisection alone does not establish an SGD limit",
        ],
    }


def check_1242():
    # Original example: mu0=N(0,I3), mu1=N(10 e1,4 I3), U=span(e1).
    vectors = [
        (Q(1), Q(0), Q(0)),
        (Q(0), Q(1), Q(0)),
        (Q(3, 5), Q(4, 5), Q(0)),
        (Q(1, 3), Q(2, 3), Q(2, 3)),
    ]
    checks = []
    for v in vectors:
        assert sum(x*x for x in v) == 1
        signal = 100*v[0]*v[0] + 1
        residual = 100*(1-v[0]*v[0]) + 2
        assert signal + residual == 103
        checks.append({"v": [qstr(x) for x in v],
                       "signal": qstr(signal), "residual": qstr(residual),
                       "CSS_sum": qstr(signal + residual)})
    lhs, rhs = Q(2), Q(2*2*1, 101-1)
    assert lhs > rhs == Q(1, 25)
    return {
        "mu0": "N(0,I3)", "mu1": "N(10 e1,4 I3)",
        "transport_map": "T(x)=10 e1+2x", "M": [101, 1, 1],
        "CSS_identity_for_every_unit_v": "100 v1^2+1+100(1-v1^2)+2=103",
        "rational_vector_checks": checks,
        "inequality_lhs": qstr(lhs), "inequality_rhs": qstr(rhs),
        "strict_counterexample": True,
        "analytical_dependencies": [
            "Gaussian Wasserstein and Haar-average formulas",
            "ESTM product structure and zero cross-displacement block",
            "Constant CSS identity implies every candidate subspace is a maximizer",
        ],
    }


def multinomial(counts):
    answer = math.factorial(sum(counts))
    for n in counts:
        answer //= math.factorial(n)
    return answer


def check_1247():
    h = Q(255, 256)
    zeta = [Q(127, 512), Q(129, 512), Q(129, 512), Q(127, 512)]
    bits = [(1, 0), (0, 1), (1, 1), (0, 0)]
    means = [sum(zeta[j] * (h if bits[j][a] else 1-h)
                 for j in range(4)) for a in range(2)]
    assert means == [Q(1, 2), Q(16511, 32768)]
    prefix, suffix = [6, 4, 3, 3], [186, 60, 125, 125]
    assert [a+b for a, b in zip(prefix, suffix)] == [192, 64, 128, 128]
    ballot_count = math.comb(246, 60) - math.comb(246, 59)
    ways = multinomial(prefix) * math.comb(496, 246) * math.comb(250, 125) * ballot_count
    prob = Q(ways) * Q(127, 512)**320 * Q(129, 512)**192 * h**1024
    delta = Q(1, 2**88)
    assert 0 < prob < 1 and prob > delta
    # Exact exponential form of 320 ln(5/4) > 98 ln(2).
    assert Q(5, 4)**320 > 2**98
    assert all(2**t < 2*t*2**88 for t in range(1, 90))
    with localcontext() as ctx:
        ctx.prec = 60
        p_dec = Decimal(prob.numerator) / Decimal(prob.denominator)
        log2_prob = p_dec.ln() / Decimal(2).ln()
        ratio = p_dec * Decimal(2)**88
        return {
            "true_arm_means": [qstr(q) for q in means],
            "unique_best_arm": 2,
            "delta_exact": "2^-88",
            "event_prefix_counts": prefix, "event_suffix_counts": suffix,
            "event_probability_formula":
                "multinomial(6,4,3,3)*C(496,246)*C(250,125)*(C(246,60)-C(246,59))"
                "*(127/512)^320*(129/512)^192*(255/256)^1024",
            "probability_decimal_60_digits": str(p_dec),
            "log2_probability_decimal_60_digits": str(log2_prob),
            "probability_over_delta_decimal_60_digits": str(ratio),
            "probability_exceeds_delta_exact_rational_comparison": True,
            "GLRT_lower_bound": "320*ln(5/4)",
            "GLRT_lower_bound_approx": 320 * math.log(1.25),
            "threshold": "98*ln(2)",
            "threshold_approx": 98 * math.log(2),
            "GLRT_exceeds_threshold_exact_exponential_comparison": True,
            "analytical_dependencies": [
                "Reflection-principle counting of suffix H/L paths",
                "Every empirical optimal allocation has w1H=w2H=1/2 and w1U,w2D>=1/(2c)",
                "CTS tracking implies NH1=NH2=96, NU1>=64, ND2>=64 at time 512",
                "Jensen bound for the relaxed GLRT optimization",
                "All paths in event A cause a wrong-arm stop by time 512",
            ],
        }


if __name__ == "__main__":
    results = {
        "scope": "Independent arithmetic reproduction; not a machine-checked proof of paper assumptions or stochastic arguments.",
        "PH2_1234": check_1234(),
        "PH2_1242": check_1242(),
        "PH2_1247": check_1247(),
    }
    path = Path(__file__).with_name("verify_1234_1242_1247_results.json")
    path.write_text(json.dumps(results, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(path)
    print("All exact arithmetic assertions passed; analytical dependencies are listed in the JSON.")
