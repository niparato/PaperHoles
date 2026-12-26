from fractions import Fraction as F

# Rewards indexed by own action, then the other action.
r = {('a','a'):(2,0), ('a','b'):(1,0),
     ('b','a'):(0,1), ('b','b'):(0,2)}
threshold = F(1,2)
# Independence leaves the other type uniform conditional on any own type.
p = 1 - threshold  # length of (threshold, 1]
assert 0 < p < 1 and p == threshold == F(1,2)
assert all(0 <= v <= 2 for pair in r.values() for v in pair)
expected = {a: tuple(sum(p * r[a,b][j] for b in ('a','b'))
                     for j in (0,1)) for a in ('a','b')}
assert expected == {'a': (F(3,2), 0), 'b': (0, F(3,2))}
# The difference is (3/2)(2x-1), so the threshold is optimal everywhere.
c = expected['a'][0]
assert expected['b'][1] == c and c > 0
assert c*threshold == c*(1-threshold) == F(3,4)
assert 2*c > 0
# Integrate the other player's weighted reward, separately for our actions.
# Integral of y over [1/2,1] and of 1-y over [0,1/2].
int_a = (1-threshold**2)/2
int_b = threshold-threshold**2/2
other = {}
for own in ('a','b'):
    other[own] = sum(r[b,own][0]*int_a + r[b,own][1]*int_b
                     for b in ('a','b'))
assert other['a'] == other['b'] == F(9,8)
print('1/2 3/2 3/4 9/8')
print('OK')
