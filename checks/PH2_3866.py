from fractions import Fraction as F
from math import factorial, isqrt

print('Theorem 3.2 (p. 5), equation (1) p. 4, equation (4) p. 14')
x = 2000
# Conditional on a point, the angle difference is uniform. Both extreme
# arcs have length 2*pi/3. Bound their kernel separation by Taylor sums.
def partial(z, k):
    return sum(z**j / factorial(j) for j in range(k + 1))

arc = F(2, 3) / 2
gap = partial(-F(1, 2), 5) - partial(-F(3, 2), 8)
v = F(1, 100)
assert gap > 0 and arc**2 * gap**2 > v
print('arc probability', arc, 'variance exceeds', v)

# Check the row identity directly on nonconstant bounded rows.
for m in range(2, 12):
    row = [F(j, 2*m) for j in range(1, 2*m)]
    r = len(row)
    residuals = [h - sum(row)/r for h in row]
    d1 = sum(z*z for z in residuals)/r
    d2 = sum(z*w for j,z in enumerate(residuals)
             for k,w in enumerate(residuals) if j != k)/(r*(r-1))
    assert sum(residuals) == 0 and d2 == -d1/(2*m-2)

# Use a large finite m as well, so even the one-sided normal maximum
# can be separated from the statistic without simulating rare tails.
for m in [*range(2, 101), 10**600]:
    n = m + m
    assert F(m, n) == F(1, 2)
    within, between = F(1, m-1), F(1, m)
    s = within + between
    assert m*within**2 + m*between**2 - within**2 == s
    a, b = within**2/s, between**2/s  # only the shared edge contributes
    assert a == F(m, (m-1)*(2*m-1)) and b == F(m-1, m*(2*m-1))
    assert 0 < b < a < 1 and (1-a)+(a-b)+b == 1
    assert s/2 * (1 + F(1, n-2)) >= between and s >= between
    assert 2*m*between**2 == 2*between
    # Sum of absolute changes from the empirical within-group mean.
    for self_weight in (0, within):
        assert (m-1)*(within-between) + abs(self_weight-between) <= 2*within

# First and second moments within v/6 imply variance error <= v/2.
eps = v/6
assert 3*eps <= v/2
u = 2*(n-1)*eps**2
hoeffding = 4*n * 2/u**2  # exp(u) >= u^2/2
correction = 2*m*(2*within)**2/v
assert correction < F(x, 2)
markov = (2*m/v)*(2*between)/F(x, 2)
assert markov == 8/(v*x)
print('x =', x, 'liminf lower bound using', v, ':', 1-markov)

# In group one the common shift has variance a. Outside a set of
# probability <= a it is >= -1. Bound the independent normal tail by
# integrating its density over [k,k+1], using e < 3, sqrt(2*pi) < 3.
k = isqrt(x) + 2
assert (k-1)**2 > x and k*k*(1-a) >= (k-1)**2
tail = F(1, 3**(1 + ((k+1)**2 + 1)//2))
normal_upper = a + 1/(1 + m*tail)  # (1-tail)^m <= 1/(1+m*tail)
for name, failure in [('T', hoeffding), ('one-sided Q in (4)', 0)]:
    lower = 1 - markov - failure
    assert lower - normal_upper > F(1, 2)
    print(name, 'finite CDF gap > 1/2')
assert 1 - 8/(arc**2 * gap**2 * x) > 1 - markov == F(3, 5)

# Repair: given the pooled sample, T_i is the sum of r_ij over group one
# divided by its standard deviation under a uniformly random split.
# Check the exact factor (n-2)*ng/((ng-1)*n) = 1 + O(1/n) on rational
# kernel matrices, also for unequal groups.
for n1, n2 in [(2, 3), (3, 3), (4, 2), (5, 4), (3, 6)]:
    n = n1 + n2
    h = [[F(1) if i == j else F(1 + (7*i*j + 3*(i+j)) % 11, 12)
          for j in range(n)] for i in range(n)]
    for i in range(n):
        own = [j for j in range(n) if (j < n1) == (i < n1)]
        other = [j for j in range(n) if j not in own]
        ng = len(own)
        mean = sum(h[i][j] for j in range(n) if j != i)/(n-1)
        r = [h[i][j] - mean if j != i else F(0) for j in range(n)]
        total = sum(z*z for z in r)
        assert total > 0 and sum(r) == 0
        diff = (sum(h[i][j] for j in own if j != i)/(ng-1)
                - sum(h[i][j] for j in other)/len(other))
        d1, d2 = total/(n-1), -total/((n-1)*(n-2))
        ti2 = diff**2/((F(1, ng-1) + F(1, len(other)))*(d1-d2))
        split_var = F(n1*n2, n*(n-1))*total
        assert ti2 == sum(r[:n1])**2/split_var * F((n-2)*ng, (ng-1)*n)

# Condition of the repair in the example: r_ij^2 <= 1 and the row sum of
# squares is at least (n-1)*v/2 once U_i >= v/2; log(n) < bit length.
shares = []
for m in (10**30, 10**60, 10**600):
    n = 2*m
    shares.append(n.bit_length()**7 * 2/((n-1)*v))
assert shares[0] > shares[1] > shares[2] and shares[1] < F(1, 10**30)
print('repair: factor and row condition hold; central limit theorem of',
      'Chernozhukov et al. (2017)')
print('OK')
