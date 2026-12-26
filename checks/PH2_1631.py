from fractions import Fraction as F

K, p, eta, eps = 31, F(7, 10), 1, 1
assert 0 < p < 1 and K > 4 and K % 2 and eta == eps == 1
M_degree, T_degree = 2, 1
assert M_degree >= F(3, 2) and T_degree > 0
print('K =', K, 'p =', p, 'M = N^2, T = N')
print('Theorem 3.1 pp. 4-5, Lemma B.1 p. 13, Lemma E.4 p. 30, entry 11')
# Solve (I-Pi+J)^T u = e_1 for the transposed first inverse row.
indices = range(K)
P = [[p if j == (i+1)%K else 1-p if j == (i-1)%K else F(0)
      for j in indices] for i in indices]
assert all(sum(row) == 1 for row in P + list(zip(*P)))
e = [F(i == 0) for i in indices]
A = [[(i == j)-P[j][i]+F(1,K) for j in indices]+[e[i]] for i in indices]
for i in indices:
    A[i] = [x/A[i][i] for x in A[i]]
    for j in indices:
        if j != i:
            A[j] = [x-A[j][i]*y for x,y in zip(A[j], A[i])]
h = [A[i][-1]-e[i] for i in indices]
assert sum(h) == 0
# Row multiplication by Pi^T averages two neighbors.
r = h
a = {}
cut = 100
for k in range(1, cut+1):
    r = [p*r[(i+1)%K]+(1-p)*r[i-1] for i in indices]
    a[k] = r[0]
print('tail from', cut, 'bounded by', float(max(r)))
assert max(r) < F(1,2)
assert a[5] > a[3] > max(F(1,2), max(v for k,v in a.items() if k not in (3,5)))
for k in (1,3,5):
    print(f'a_{k} = {a[k]} = about {float(a[k]):.9f}')
gap = a[5]-a[3]
print('gap', gap, 'about %.9f' % float(gap))
assert a[5]-a[1] > 0 and gap > F(7,1000)
D = 1+F(1,K*K)
assert gap/(4*K*D) > F(1,50000)
print('gap > 7/1000; limiting logit gap coefficient > 1/50000')
# Also evaluate the uncentered finite sums of Lemma E.4 at N = cut+1.
row = e
s = [F(0)]*K
laws = {}
for k in range(1, cut+1):
    row = [p*row[i-1]+(1-p)*row[(i+1)%K] for i in indices]
    s = [x+y for x,y in zip(s,row)]
    if k in (1,3,5):
        laws[k] = row
        assert sum(x*y for x,y in zip(h,row)) == a[k]
finite = {k: sum(x*y for x,y in zip(s,law)) for k,law in laws.items()}
assert finite[1] < finite[5]
print('Lemma E.4 at N =', cut+1, ':', float(finite[1]), '<', float(finite[5]))
b = laws[5]
assert sum(b) == 1 and b.count(max(b)) == 1 and b[3] == max(b) < p
print('accuracy', max(b), 'about %.6f' % float(max(b)), '<', p)
print('OK')
