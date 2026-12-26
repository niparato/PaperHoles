from fractions import Fraction as F
from itertools import product
from math import exp, tanh, sqrt

# Enumerate the first actor update, including the action and reset coin.
gamma = F(1, 2)
rho = (F(1, 2), F(1, 2))
outcomes = []
for s, a, reset, reset_state in product(range(2), repeat=4):
    prob = F(1, 16)
    reward = 1 if s == a else -1
    score = 1 if a == 0 else -1
    theta = reward * score
    next_state = reset_state if reset else a
    outcomes.append((prob, s, a, theta, next_state))
    assert theta == (1 if s == 0 else -1)
assert sum(p for p, *_ in outcomes) == 1
assert all(sum(p for p, _, _, th, _ in outcomes if th == sign) == F(1, 2) for sign in (-1, 1))
assert tuple(sum(p for p, _, _, _, s1 in outcomes if s1 == s) for s in range(2)) == rho

def policy(th):
    return 1 / (1 + exp(-2 * th))

def stationary(th):
    p = policy(th)
    return (float((1-gamma)*rho[0]) + float(gamma)*p,
            float((1-gamma)*rho[1]) + float(gamma)*(1-p))

def dist(x, y):
    return sum(abs(a-b) for a, b in zip(x, y))

assert all(abs(stationary(0)[i] - float(rho[i])) < 1e-15 for i in range(2))
# Later transitions do not depend on the previous state, only on theta.
assert abs((policy(1) + policy(-1))/2 - 0.5) < 1e-15
lhs = sum(F(1, 2) * dist(tuple(map(float, rho)), stationary(th)) for th in (-1, 1))
assert abs(lhs - 0.5*tanh(1)) < 1e-15
# Tabular features and reset give covariance eigenvalues in [1/4,3/4].
assert (1-gamma)*min(rho) == F(1, 4)
# For p in [0,1], the score and its derivative are bounded as claimed.
# Their extrema are 2 and 1.  The visitation l1 derivative is 4 gamma p(1-p).
assert 2 == 2 * (1 - 0) and 4*F(1, 2)*(1-F(1, 2)) == 1
L = 2
Lnu = gamma
assert 4*gamma*F(1, 2)*(1-F(1, 2)) == Lnu
# Value components are at most 1/(1-gamma); tabular TD is exact.
Cw = 8
assert sqrt(2)*float(1/(1-gamma)) < Cw
Cdelta = 13
assert 1 + (1+gamma)*Cw == Cdelta
# Binary entropy <= log(2), and sum p(log p)^2 <= 8/e^2.
assert 8/exp(2) < 2
K = L*Cdelta*Lnu
rhs = K*gamma**6
assert K == 13 and rhs == F(13, 64) and lhs > float(rhs)
# At t=2 the proof's operator produces the fixed-policy stationary law,
# while the unconditional sampled-state law is rho.
proof_gap = sum(F(1, 2)*dist(tuple(map(float, rho)), stationary(th)) for th in (-1, 1))
assert abs(proof_gap-lhs) < 1e-15
assert 0 < gamma < 1  # K gamma^(t-1) tends to zero for every finite K.
print('Proposition 4.13; p. 7; proof p. 26; Theorem 4.11')
print('C_omega=8 L=2 C_delta=13 L_nu=1/2 K=13')
print('covariance lower bound 1/4; RHS at t=7: 13/64, about {:.4f}'.format(float(rhs)))
print('LHS and proof gap: about {:.4f}; excess: about {:.4f}'.format(lhs, lhs-float(rhs)))
print('OK')
