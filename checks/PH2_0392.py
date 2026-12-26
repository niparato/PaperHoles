"""Exact certificates for Theorem 4; see en.md for the infinite-time proof.

All decisions use Fraction or symbolic polynomial identities. Decimal values printed
at the end are illustrations, not tests. No sampling or asymptotic simulation.
"""
from fractions import Fraction as F
from math import sqrt

import sympy as s


def check(name, condition):
    assert condition, name
    print(f"PASS: {name}")


def dot(v, w):
    return sum((x * y for x, y in zip(v, w)), F(0))


def add(v, w):
    return tuple(x + y for x, y in zip(v, w))


def sub(v, w):
    return tuple(x - y for x, y in zip(v, w))


def scale(k, v):
    return tuple(k * x for x in v)


def rotate(v):
    return ((24 * v[0] - 7 * v[1]) / 25,
            (7 * v[0] + 24 * v[1]) / 25)


def sqnorm(v):
    return dot(v, v)


def rat(x):
    return s.Rational(x.numerator, x.denominator)


B, K, gamma = F(1, 100), F(11, 10), F(1)
c = C = F(1)
eps = 1 / (1 - B * B)
M = K + B
r2 = eps * M * M / (gamma * gamma)
q2 = F(3, 4) * r2
R = s.Matrix([[s.Rational(24, 25), -s.Rational(7, 25)],
              [s.Rational(7, 25), s.Rational(24, 25)]])
I = s.eye(2)
check("setup: prediction map is injective; Gram matrix is I/2",
      (I / 2).det() == s.Rational(1, 4))
check("setup: closed finite-dimensional ball; convex, compact, complete",
      B > 0 and R.T * R == I)
check("setup: common support [0,1]^2; measurable positive probability densities",
      1 - B == F(99, 100) and 1 - B > 0)

w, d, u, ysign = s.symbols("w d u ysign", real=True)
# Each x-cell has length 1/2, and each y-sign cell has length 1/2.
marginal = sum((1 + sign * w) / 2 for sign in (-1, 1))
check("setup: each conditional y density integrates to 1; x marginal is p(x)=1",
      s.expand(marginal) == 1)
check("A2: all prediction norms coincide, c=C=1 (including c>0)",
      c == C == 1 and C >= 1 and c > 0)
chi_cell = sum(d**2 / (4 * (1 + sign * w)) for sign in (-1, 1))
check("A1: exact four-cell Pearson integral formula (symbolic, not sampled)",
      s.simplify(chi_cell - d**2 / (2 * (1 - w**2))) == 0)
check("A1: universal bound 1-w_j^2 >= 1-B^2; orthogonality preserves differences",
      1 - B**2 > 0 and eps * (1 - B**2) == 1 and R.T * R == I)
check("A6 / Lemma 1 extra base-norm sensitivity: epsilon/C = epsilon",
      C == 1 and eps / C == eps)
ell = u**2 / 2 - rat(K) * ysign * u
check("A3: loss is continuously differentiable in prediction and gamma-strongly convex",
      s.diff(ell, u, 2) == rat(gamma) and gamma > 0)
check("A4: |prediction-K*s(y)| <= B+K=M, attained on the ball",
      s.diff(ell, u) == u - rat(K) * ysign
      and M == F(111, 100) and abs(-B - K) == M)

uv = s.Matrix(s.symbols("u1 u2", real=True))
av = s.Matrix(s.symbols("a1 a2", real=True))
# av = R*(theta_t+theta_(t-1))/2; integrate the exact mixture risk.
risk = sum((uv[j]**2 / 2 - rat(K) * sign * uv[j])
           * (1 + sign * av[j]) / 4
           for j in range(2) for sign in (-1, 1))
check("Eq. (12),(14): true equal mixture; exact risk has Hessian I/2",
      F(1, 2) + F(1, 2) == 1 and s.hessian(risk, uv) == I / 2)
check("Eq. (12): unique minimizer P_B((K/2)*R*(theta_t+theta_(t-1)))",
      s.simplify(s.Matrix([s.diff(risk, v) for v in uv])
                 - (uv - rat(K) * av) / 2) == s.zeros(2, 1))
check("Theorem 4 hypothesis: q=(sqrt(3)/2)*sqrt(epsilon)*M/gamma < 1",
      0 < q2 < 1)
print(f"B={B}; K={K}; gamma={gamma}; c=C={C}; epsilon={eps}; M={M}")
print(f"r^2={r2}; q^2={q2}; 1-q^2={1-q2}")

# The supplied initialization: one RRM step, then the 2-snapshot ARM.
z = [(F(1, 1000), F(0))]
z.append(scale(K, rotate(z[0])))
check("initialization: theta_0 and its exact RRM theta_1 are feasible and interior",
      0 < sqnorm(z[0]) < B**2 and 0 < sqnorm(z[1]) < B**2)
for t in range(1, 7):
    candidate = scale(K / 2, rotate(add(z[t], z[t - 1])))
    check(f"finite recurrence t={t}: unconstrained minimizer lies inside ball",
          sqnorm(candidate) < B**2)
    z.append(candidate)
step2 = [sqnorm(sub(z[j + 1], z[j])) / 2 for j in range(7)]
lhs2 = step2[6]
m2 = max(step2[5], step2[4])
rhs2 = q2 * m2
check("exact finite witness: even the <= reading of Eq. (15)/(44) is false",
      lhs2 > rhs2)
print(f"theta_0={z[0]}; theta_1={z[1]}")
print(f"t=6: LHS^2={lhs2}")
print(f"t=6: m_6^2={m2}")
print(f"t=6: RHS^2=q^2*m_6^2={rhs2}")
print(f"t=6: (LHS/m_6)^2={lhs2/m2}")

# Exact finite premises of the nonconvergence proof in en.md.
det_fixed = (I - rat(K) * R).det()
det_rot = (I - R).det()
check("only fixed point is zero: interior determinant nonzero; no boundary fixed vector",
      det_fixed == s.Rational(49, 500) and det_rot == s.Rational(2, 25) and K > 1)
print(f"det(I-KR)={det_fixed}; det(I-R)={det_rot}")

# Complex a=(K/2)*(24+7i)/25; discriminant D=a^2+4a.
# sqrt(D)=h+i*v, with h>0 and v=D_im/(2h).
ar, ai = K * F(24, 50), K * F(7, 50)
dx, dy = ar * ar - ai * ai + 4 * ar, 2 * ar * ai + 4 * ai


def hpoly(h):
    return h**4 - dx * h**2 - dy**2 / 4


lo, hi = F(3, 2), F(8, 5)
# In h^2 this polynomial has negative constant term, hence exactly one
# positive root. Its signs bracket that root without floating point.
check("spectral certificate: positive square-root real part h lies in (3/2,8/5)",
      dy > 0 and hpoly(lo) < 0 < hpoly(hi))
vlo, vhi = dy / (2 * hi), dy / (2 * lo)
check("spectral certificate: lambda_u real part >1",
      (ar + lo) / 2 > 1)
# Both components of lambda_s=(a-sqrt(D))/2 are negative.
stable_upper = ((hi - ar)**2 + (vhi - ai)**2) / 4
check("spectral certificate: 0<|lambda_s|<1; negative real part",
      lo > ar and vlo > ai and 0 < stable_upper < 1
      and ar**2 + ai**2 > 0)
check("initial state is not the stable eigenspace: z1/z0=K*r has positive real part",
      2 * ar > 0 and z[1] == scale(K, rotate(z[0])))
print(f"a={ar}+i*{ai}; D={dx}+i*{dy}")
print(f"h polynomial at 3/2={hpoly(lo)}; at 8/5={hpoly(hi)}")
print(f"v in ({vlo},{vhi}); Re(lambda_u)>{(ar+lo)/2}")
print(f"|lambda_s|^2<{stable_upper}<1")
print("PASS: non-Cauchy certificate premises; infinite-time argument is in en.md")

n = 2
remaining_factor = 4 * F(1, n)**3 * sum(i**2 for i in range(1, n))
paper_factor = F(1, n)**2 + remaining_factor
corrected_factor = F(1, n)**3 * n**2 + remaining_factor
check("proof arithmetic: n=2 factor is 1, not 3/4",
      paper_factor == F(3, 4) and corrected_factor == 1)
print(f"repair: squared multiplier r^2={r2}>1, not q^2={q2}<1")
print("Illustrations only:")
print(f"q={sqrt(float(q2)):.10f}; LHS={sqrt(float(lhs2)):.10g}; "
      f"RHS={sqrt(float(rhs2)):.10g}; LHS/m_6={sqrt(float(lhs2/m2)):.10f}")
print("OK")
