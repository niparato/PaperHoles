from fractions import Fraction as F
from math import isclose, log, sqrt

n, k, gamma, b, m, T = 626, 625, F(1, 2), F(1, 4), 1, 32
assert k == n-1 and k % 2 and m >= 1 and 0 < gamma < 1 and gamma > b
assert 2 * 313 == n and T >= 3
# Deterministic transitions and a two-reward horizon make value iteration exact
# after three updates, including the absorbing state's Q values.
assert max(b, F(1)) == 1
half = n // 2
# A local sample omits one of the other n-1 agents. Its majority
# matches the focal agent unless an agent on the same side is omitted.
p_same = F(half, n-1)
p_global_zero = F(half, n)
p_match = p_global_zero*p_same + (1-p_global_zero)*(1-p_same)
v_opt = gamma + b/2
v_est = b*p_same + gamma*p_match
gap = v_opt-v_est
assert (v_opt, v_est, gap) == (F(5,8), F(469,1250), F(1249,5000))
rhs = 4*sqrt(F(n-k+1, 2*n*k)*log(40*1*2*2*2*k**2.5/(1-float(gamma))**2)) + 1/(10*sqrt(k))
alternative_rhs = rhs + 3/(10*sqrt(k))
assert gap > alternative_rhs > rhs
# Lemma 4.3: log(32)/log(4) = 5/2 and k is a square here.
size = 4*2*2*2
m_star = 2*size*k**7*25*F(5, 2)/(1-gamma)**5
assert 25**2 == k and m_star.denominator == 1 and m_star > 0
assert isclose(m_star, 2*size*k**7.5*log(size)/((1-gamma)**5*log(1/(1-gamma)**2)))
# Every empirical transition average equals its sole outcome, for either m.
for count in (m, m_star):
    for outcome in (0, b, 1):
        assert F(count*outcome, count) == outcome
minimum = 2/(1-gamma)*log(sqrt(k)/(1-gamma))
assert T >= minimum == 4*log(2*sqrt(k))
assert p_same == F(k+1, 2*k) and p_match == F(1, 2)
assert gap == gamma/2-b/(2*k) and gamma/2 == F(1, 4)
scale = 40*2*2*2/(1-gamma)**2
common = 4*sqrt(log(scale*k**2.5)/(k*(k+1)))
assert isclose(common+1/(10*sqrt(k)), rhs)
rhs44 = common+4/sqrt(k)
assert gap > rhs44
print(scale, m_star, f'{rhs44:.10f}')
# Lemma G.4: global sample omits a one, each local sample omits a zero.
# Thus the global action is zero, all local actions are one.
q_opt_full = gamma+b/2
q_bad_full = b/2
q_opt_sub = gamma+b*F(313,k)
q_bad_sub = b*F(313,k)  # 313 of the k locals are in state 1 and stay there
left = q_opt_full-q_bad_full
d_opt, d_bad = abs(q_opt_full-q_opt_sub), abs(q_bad_sub-q_bad_full)
right = d_opt+d_bad
assert left > right
for x in (n,k,313,312,m,T,v_opt,v_est,gap,left,d_opt,d_bad,right): print(x)
print(f'{float(gap):.4f}')
print(f'{rhs:.10f}')
print(f'{float(gap)-rhs:.10f}')
print('2.1 2.2 4.2 4.3 4.4 8 10 40 41')
print('OK')
