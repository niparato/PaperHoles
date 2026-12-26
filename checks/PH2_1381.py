import itertools
import math
import numpy as np

# Population coefficients and all subsets in Assumption 2.1.
Pi = np.array([[1, 0, 0], [0, 1, 0]], dtype=float)
pi = np.array([1., 1.])
beta = np.array([1., 1., 0.])
assert np.allclose(Pi @ beta, pi)
assert not Pi[:, 2].any() and beta[2] == 0
for k in range(4):
    for S in itertools.combinations(range(3), k):
        A = Pi[:, S]
        rank = np.linalg.matrix_rank(A) if S else 0
        augmented = np.column_stack((A, pi))
        if rank < 2:
            assert np.linalg.matrix_rank(augmented) > rank
        if k == 2 and S != (0, 1):
            assert rank < 2
assert np.linalg.matrix_rank(Pi[:, :2]) == 2
assert min(np.linalg.norm(beta - np.eye(3)[j] * beta[j]) for j in range(3)) == 1
# Gaussian moments for eta=2 and covariance eigenvalues for singleton family.
# For a chi-square variable with d degrees of freedom, E[V^3] = d(d+2)(d+4).
x6, z6 = (d*(d+2)*(d+4) for d in (beta.size, pi.size))
y6 = 15 * (int(pi @ pi) + 1)**3
c = x6 + y6 + z6
assert (x6, y6, z6, c) == (105, 405, 48, 558)
print(f'B.1: eta=2, C1=C2=1, c={c}; sixth moments {x6}, {y6}, {z6}')

# Fixed, reproducible samples: compute Q along b*e_j directly from joint OLS.
rng = np.random.default_rng(1381)
def sample(n):
    Za = rng.normal(size=(n, 2)); Zb = rng.normal(size=(n, 2))
    Ya = Za.sum(axis=1) + rng.normal(size=n)
    Xb = np.column_stack((Zb, rng.normal(size=n)))
    pa = np.linalg.solve(Za.T @ Za, Za.T @ Ya)
    Pb = np.linalg.solve(Zb.T @ Zb, Zb.T @ Xb)
    ea = Ya - Za @ pa; eb = Xb - Zb @ Pb
    Va = (ea @ ea) * np.linalg.inv(Za.T @ Za)
    Vb = [(eb[:, j] @ eb[:, j]) * np.linalg.inv(Zb.T @ Zb) for j in range(3)]
    def Q(b, j=2):
        v = pa - b * Pb[:, j]
        return n * (v @ np.linalg.solve(Va + b*b*Vb[j], v))
    return pa, Pb, Va, Vb, Q

n = 20
pa, Pb, Va, Vb, Q = sample(n)
q1, q2 = Q(1), Q(2)
assert abs(q1-q2) > 1e-6
limit = n * (Pb[:, 2] @ np.linalg.solve(Vb[2], Pb[:, 2]))
assert abs(Q(10**8)-limit) < 1e-5
print(f'Q(e3) about {q1:.4f}; Q(2e3) about {q2:.4f}; limit about {limit:.4f}')

# Size-one minima exist: covariates 1 and 2 have no residual, so Q is a convex
# quadratic in b; along e3 the slopes at b=0 and, in t=1/b, at t=0 are nonzero.
assert max(np.abs(Vb[0]).max(), np.abs(Vb[1]).max()) < 1e-20
slope0 = -2*n * (Pb[:, 2] @ np.linalg.solve(Va, pa))
slope1 = -2*n * (pa @ np.linalg.solve(Vb[2], Pb[:, 2]))
h = 1e-5
assert abs((Q(h)-Q(-h))/(2*h) - slope0) < 1e-3*abs(slope0)
assert abs((Q(1/h)-Q(-1/h))/(2*h) - slope1) < 1e-3*abs(slope1)
print(f'slopes along e3: {slope0:.4f} at b=0, {slope1:.4f} at 1/b=0')

# Exact chi-square(2) quantile and F ratio CDF at n=20.
u = 2*math.log(4)
p = 1-(1+u/n)**(-(n-2)/2)
assert 0 < p < 1 and abs(math.exp(-u/2)-0.25) < 1e-15
assert abs((1-(1+u/10**7)**(-(10**7-2)/2))-0.75) < 1e-6
print(f'n=20, u=2 log 4 about {u:.4f}, probability about {p:.4f}; limit 3/4; upper bound 1/4')

# Repair: with |b| <= n^(1/4) the size-one minimum of Q leaves the acceptance region.
for n in (100, 10000):
    Q = sample(n)[-1]
    low = min(Q(b, j) for j in range(3) for b in np.linspace(-n**.25, n**.25, 2001))
    assert low > u
    print(f'n={n}, |b| <= n^(1/4): size-one minimum about {low:.1f} > u')
print('OK')
