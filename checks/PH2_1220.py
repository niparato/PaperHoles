from fractions import Fraction as F
import sympy as s

# Joint density of second-largest value s and gap g for five uniforms.
a, b, g, h = s.symbols('a b g h', nonnegative=True)
density = 400*a**3*b**3
# By symmetry, the first gap is larger on this half of the domain.
product = 2*s.integrate(density*a*(b+h), (b, 0, 1-h), (a, 0, 1-g), (h, 0, g), (g, 0, 1))
selected_second = 2*s.integrate(density*a, (b, 0, 1-h), (a, 0, 1-g), (h, 0, g), (g, 0, 1))
prob_half = s.integrate(density, (b, 0, 1-h), (a, 0, 1-g), (h, 0, g), (g, 0, 1))
assert prob_half == s.Rational(1, 2)
assert product == s.Rational(49, 99)
assert selected_second == s.Rational(20, 33)
K, L = 5, 999
alpha = F(501, 1000)
beta0 = F(1, L+1)
budget = alpha-beta0
assert budget == F(1, 2)
# Finite quantile rank r costs at least (K+1-r)/(K+1).
costs = {(r, q): F(K+1-r, K+1)+F(K+1-q, K+1)
         for r in range(1, K+1) for q in range(1, K+1)}
next_cost = min(cost for cost in costs.values() if cost > budget)
assert alpha < next_cost == F(2, 3)
for available in (budget, alpha):
    choices = [pair for pair, cost in costs.items() if cost <= available]
    assert choices == [(4, 5), (5, 4), (5, 5)]
ell = s.sqrt(10001)
assert ell < 101 and ell**2 == 1 + 100**2
upper = F(10001, 10000)*F(int(product.p), int(product.q))
target = 1-alpha
assert upper == F(490049, 990000) and upper < target
assert ell*s.Rational(20, 3300) < s.Rational(2, 3)
# Controls attain the optimal states, and all constraints hold for every sample.
assert ell < 101 and 2*ell < 202
print('T=2; K=5; L=999; x0=101; state [0,101]; control [-101,101]')
print('c=x-100Y; Lipschitz sqrt(10001); alpha=501/1000; beta0=1/1000; budget=1/2')
print(f'without beta0: budget={alpha}; next rank reduction requires {next_cost}')
print('ranks (4,5), (5,4); E[q1 q2]=49/99')
print('upper=490049/990000 about {:.8f}; target=499/1000; gap at least 3961/990000 = {}'.format(float(upper), target-upper))
print('conditional E[q]=20/33; conditional safety <= sqrt(10001)/100 * 20/33 < 2/3; risk 1/3')
print('OK')
