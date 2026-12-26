import mpmath as mp

mp.mp.dps = 40
gamma = mp.mpf(1)/5
p, eta, n = mp.mpf(10)**-6, mp.mpf(10)**-12, 100
a = mp.exp(mp.lambertw(-gamma, -1))
b = mp.exp(mp.lambertw(-gamma, 0))
lam = n*p
m = n*(1-p)
r = 1-lam
assert 0 < gamma < 1/mp.e and 0 < a < 1/mp.e < b < 1
assert abs(a*mp.log(1/a)-gamma) < mp.mpf('1e-38')
assert abs(b*mp.log(1/b)-gamma) < mp.mpf('1e-38')
assert 0 < p < 1 and eta > 0 and n > 1 and lam < 1
claim = gamma + mp.exp(-a)-mp.exp(-b)
f = lambda t: mp.exp(-r*t)+a*(1-mp.exp(-r*t))/t
g = lambda t: (a+(b-a)*mp.exp(-r*t))/t+(1-b/t)*mp.exp(-m*t)
s = mp.quad(f, [a,b])+mp.quad(g, [b,1])
prob_one = lam*mp.exp(-lam)
prob_many = 1-mp.exp(-lam)*(1+lam)
bound = ((1+eta)*(prob_one*s+prob_many)+eta)/(1-mp.exp(-lam))
assert 0 < s < 1 and prob_one > 0 and prob_many > 0
assert bound < claim
z = 100
t = mp.mpf(1)/2
ell = z+2
left = -(1-t/(z+1))**(ell-1)*a/t
right = -(1-mp.mpf(1)/(z+1))**(ell-1)*a/t
assert left < right
# corrected constant c(gamma), upper bound of its derivative, straight line from (0,beta_0) to (1/e,1/e)
def roots(x):
    return mp.exp(mp.lambertw(-x, -1)), mp.exp(mp.lambertw(-x, 0))
def c(x):
    u, v = roots(x)
    return x+mp.quad(lambda y: mp.exp(-y)*(min(v, y)-u)/y, [u, v, 1])
def slope(x):
    u = roots(x)[0]
    return 1-(mp.e1(u)-mp.e1(1))/(mp.log(1/u)-1)
beta0 = mp.findroot(lambda q: mp.quad(lambda y: 1/(1/q-1-y*(mp.log(y)-1)), [0,1])-1, mp.mpf('0.745'))
line = beta0+(1/mp.e-beta0)*gamma*mp.e
assert line < c(gamma) < claim
assert all(slope(mp.mpf(k)/100) < 0 and c(mp.mpf(k)/100) < 1-1/mp.e for k in range(1, 37))
for name, x in [('a',a),('b',b),('claim',claim),('s',s),('upper bound',bound),('gap',claim-bound),('left',left),('right',right),('corrected constant',c(gamma)),('straight line',line)]:
    print(name, f'{float(x):.10f}')
print('straight line, rounded', f'{float(line):.3f}')
print('n = 100; p = 10^-6; eta = 10^-12; gamma = 0.2; z = 100; t = 1/2')
print('OK')
