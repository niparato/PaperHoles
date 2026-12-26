import sympy as sp

s = sp.Symbol('s', positive=True)
t = sp.Symbol('t', nonnegative=True)
d, r, shift = 3, 1, 10
k = d-r
I = sp.eye(d)
A = sp.diag(2, 1, 2)
m = s*I[:, 0]
assert 1 <= r < d and k == 2
# Positive diagonal map: convex gradient, nonsingular product Gaussian.
cov = A*A.T
assert A.is_positive_definite and cov == sp.diag(4, 1, 4)
assert (cov.trace() + m.dot(m)).is_finite
M = (A-I)*(A-I).T + m*m.T
assert M[:r, r:].is_zero_matrix
signal = M[0, 0]
block = M[r:, r:]
assert block == sp.diag(0, 1)
residual = max(block.eigenvals())
assert (signal-residual).is_positive

# Squared direction components, t=w_2^2. The mean cost cancels.
u = sp.Symbol('u', nonnegative=True)
weights = sp.Matrix([u, t, 1-u-t])
variance = cov.diagonal().dot(weights).expand()
mean_cost = (m*m.T).diagonal().dot(weights)
projected = mean_cost + (sp.sqrt(variance)-1)**2
bound = M.diagonal().dot(weights).expand()
gap = (bound-projected).expand()
linear = (sp.sqrt(variance)-gap/2).expand()
assert linear == 2-t and linear.subs(t, 1) > 0
assert (variance-linear**2).factor() == -t*(t-1)
assert gap.subs(t, 0) == gap.subs(t, 1) == 0
assert gap.subs(t, sp.Rational(1, 2)) > 0  # strict on an arc in U-perp

P_U, P_star = sp.diag(1, 0, 0), sp.diag(0, 1, 0)
# For e2 the line has t=1 and its entire residual circle has t=0.
# The average of ww^T on this circle is (I-P_star)/k.
line = projected.subs({u: 0, t: 1})
circle = projected.subs({u: sp.Rational(1, k), t: 0})
objective = line + k*circle
assert objective == M.trace()
lhs = ((P_star-P_U)**2).trace()
rhs = (2*k*residual/(signal-residual)).simplify()
assert rhs == 4/s**2 and sp.limit(rhs, s, sp.oo) == 0
rhs = rhs.subs(s, shift)
assert lhs > rhs
M = M.subs(s, shift)
assert M == sp.diag(101, 0, 1)
residual_trace = ((I-P_star)*M*(I-P_star)).trace()
assert residual_trace > block.trace()

print('Theorem 3.6, p. 6; proof p. 17')
print('shift:', shift, 'A:', A, 'M:', M)
print('projected cost:', projected.subs(s, shift), 'maximum:', objective.subs(s, shift))
print('inequality:', lhs, '<=', rhs, 'gap:', lhs-rhs)
print('proof step:', residual_trace, '>', block.trace())
print('OK')
