from fractions import Fraction as Q
from statistics import mean, pvariance


def f(t):
    return (1 + t)**2


d, x = 1, 0
# Central differences are exact for this quadratic.
g = Q(f(x+1) - f(x-1), 2)
L = abs(f(x+1) - 2*f(x) + f(x-1))
assert g == 2 and L == 2
V = (1, -1)
assert mean(V) == 0 and all(v*v == d for v in V)


def p(n):
    return Q(1, 2**n)


def mu(n):
    return Q(2, 2**n)


def geometric(term):
    a = term(1)
    r = term(2)/a
    assert a > 0 and 0 < r < 1
    assert all(term(n+1) == r*term(n) for n in range(1, 33))
    return a/(1-r)


assert geometric(p) == 1
steps = geometric(mu)
rho = geometric(lambda n: (mu(n+1)-mu(n))**2/p(n))
phi = geometric(lambda n: mu(n)**2/p(n))
assert (steps, rho, phi) == (2, 1, 4)
print('gradient, L, sum mu, rho, phi:', g, L, steps, rho, phi)


def D(h, v):
    return (f(x+h*v)-f(x))/h


for v in V:
    assert geometric(lambda n: abs(D(mu(n+1), v)-D(mu(n), v))) == 1

for n in range(1, 33):
    q, h, k = p(n), mu(n), mu(n+1)
    assert 0 < k < h <= 1 and h-k == q > 0
    b12, b13 = L*d*mu(1)/2, L*d*(h-k)/(2*q)
    four, three, gap = [], [], []
    for v in V:
        a, b, c = [v*D(t, v) for t in (mu(1), k, h)]
        assert (a, b, c) == (g+v, g+k*v, g+h*v)
        y = a+(b-c)/q
        four.append(y)
        assert y == g
        z = [a, (b-c)/q]
        three.extend(z)
        # P4 is the quotient at mu_1 plus the rest; P3 picks one of the two.
        quot, rest = D(mu(1), v), (D(k, v)-D(h, v))/q
        assert v*(quot+rest) == y == mean(2*s for s in z)
        assert abs(quot-g*v) <= b12 and abs(rest) <= b13
        gap.append((quot-rest)**2)
        two = [a, b/q, -c/q]
        assert mean(two) == y/3 and mean(z) == y/2
        assert two[1] >= 1/q and two[2] <= -1/q
        assert min(q*two[1]/3, -q*two[2]/3) >= Q(1, 3)
        if v == 1:
            pos, neg = f(x+k*v)/(q*k), -f(x+h*v)/(q*h)
            assert min(pos, -neg)*q/8 >= Q(1, 8)
            if n == 1:
                delta = [D(t, v)-g*v for t in (mu(1), k, h)]
                u, w, t = delta
                assert delta == [mu(1), k, h]
                lhs = mean((s-y)**2 for s in two)
                rhs = (4*u**2+((w-t)**2+2*t**2+2*w**2)/q**2)/3
                assert lhs == Q(74, 3) > rhs == 5
                print('Lemma C.4 p. 30:', two, lhs, '>', rhs)
        mse = mean((s-y)**2 for s in z)
        limit = L**2*d**2*((k-h)**2/q**2+mu(1)**2)/8
        assert mse == (5 if v == 1 else 1) and limit == 1
        if n == 1:
            print('Lemma C.5 p. 31: v, mse, bound:', v, mse, limit)
    assert three == [3, -1, 1, 1]
    assert mean(three) == 1 != g and pvariance(three) == 2
    assert pvariance(four) == 0
    twice = [2*y for y in three]
    assert mean(twice) == g
    assert pvariance(twice) == pvariance(four)+d*mean(gap) == 8

B2 = pvariance(four)+L**2*d**3*(mu(1)**2/3+rho/12+phi/3)
B3 = pvariance(four)+L**2*d**3*(mu(1)**2+rho)/8
assert B2 == 7 and B3 == 1 < pvariance(three)
print('Theorem 3.1(b), denominator 12 in rho term; bounds:', B2, B3)
print('P3 outcomes, mean, variance:', three, mean(three), pvariance(three))
R3 = pvariance(four)+2*d*g**2+L**2*d**3*(mu(1)**2+rho)
assert B3 < pvariance(twice) <= R3
print('2*P3 outcomes, mean, variance:', twice, mean(twice), pvariance(twice))
print('right sides of (12), (13) in the example:', b12, b13)
print('bound with the gradient term:', R3)
print('P2 positive and negative parts each gain at least', Q(1, 3), 'per index')
print('OK')
