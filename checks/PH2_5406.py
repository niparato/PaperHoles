import sympy as s

print('Theorem 4 p. 14; Definition 2 p. 13; (11), (13); Definition 20 p. 39; '
      'proof p. 41; Proposition 21 (25) p. 40')
j, n = s.symbols('j n', integer=True, positive=True)
p = 1 / (j * (j + 1))
assert p.is_positive and s.summation(p, (j, 1, s.oo)) == 1
# On Y = 0 only x = j contributes. The zero predictor has zero loss.
loss = (0 - s.sqrt(j))**2
risk = s.cancel(p * loss)
second = s.cancel(p * loss**2)
assert s.simplify(risk - 1/(j+1)) == 0
assert s.limit(loss, j, s.oo) == s.oo
assert s.cancel(1 - second).is_positive and s.limit(second, j, s.oo) == 1
print('risk, second moment:', risk, second)

# One prediction vector per distinct input plus zero, one threshold
# transition per distinct loss plus the initial pattern.
m = 6
patterns = (m + 1) * (m + 1)
assert patterns < 2**m
print(f'{patterns} < {2**m}, VC <= {m-1}')

mass = s.simplify(s.summation(p, (j, n, 2*n-1)))
assert s.simplify(mass - 1/(2*n)) == 0
prob = s.binomial(n, 1) * mass * (1-mass)**(n-1)
limit = s.limit(prob, n, s.oo)
assert limit == 1/(2*s.sqrt(s.E)) and limit.is_positive
print('one hit:', prob, 'limit:', limit, f'{float(limit):.6f}')

# Exactly one hit: j=n+k, n=2+t, with k,t nonnegative and k<n.
k, t = s.symbols('k t', integer=True, nonnegative=True)
empirical = loss/n
assert s.cancel(2-empirical.subs(j, 2*n-1)).is_positive
assert s.diff(empirical, j).is_positive
# Check the rule directly, including repeated hits and n=1.
for size in range(1, 32):
    for count in range(size+1):
        sample = [2*size-1]*count + [2*size]*(size-count)
        hits = [x for x in sample if size <= x < 2*size]
        selected = hits[0] if len(hits) == 1 else 0
        mean = sum((s.sqrt(selected) if x == selected else 0)**2
                   for x in sample) * s.Rational(1, size)
        assert mean < 2
        if count == 1:
            assert mean == empirical.subs({n:size, j:selected})
        else:
            assert selected == mean == 0
gap = empirical - risk
assert s.diff(gap, j).is_positive
minimum = s.cancel(gap.subs(j, n))
bound = minimum.subs(n, 2)
assert s.factor(minimum.subs(n, t+2)-bound).is_nonnegative
assert bound == s.Rational(2, 3) and bound > s.Rational(1, 2)
print('minimum gap:', minimum, '>=', bound)

# Square the selected term of (25); its denominator is positive.
tau = s.Symbol('tau', positive=True)
ratio_sq = gap**2 / (second + tau)
assert s.factor((1+tau) - (second+tau)).is_positive
assert s.factor(gap.subs(j, n+k)-minimum).is_nonnegative
lower_sq = bound**2 / (1+tau)
assert lower_sq.is_positive
print('lower bound for supremum:', s.sqrt(lower_sq))
for size in range(2, 32):
    for hit in range(size, 2*size):
        assert s.factor((ratio_sq-lower_sq).subs({n:size, j:hit})).is_positive

# On Y = 0 the largest loss at x = j is j, attained by psi_j. Its mean is the sum of p*loss.
assert s.Sum(risk, (j, 1, s.oo)).is_convergent() == False
print('mean of the largest loss: the sum of', risk, 'over j diverges')
print('OK')
