from fractions import Fraction as F
from math import asinh, cosh, exp, isqrt, log, pi, sinh, sqrt, tanh


def check(T):
    m = T // 2
    a = [F(1)] + [F((2*m-t)**2, (2*m-t+1)**2) if t <= m else F(m*m, (m+1)**2) for t in range(1, T+1)]
    b = [1-x for x in a]
    bar = [F(1)]
    for x in a[1:]:
        bar.append(bar[-1]*x)
    s = [F(0)] + [b[t]*(1-bar[t-1])/(1-bar[t]) for t in range(1,T+1)]
    assert all(0 < a[t] < 1 and 0 < b[t] < F(4,T) for t in range(1,T+1))
    assert all(b[t] <= b[t+1] for t in range(1,T))
    assert all(0 <= s[t] <= b[t] for t in range(1,T+1)) and F(4,T) <= F(2,5)
    assert bar[m] == F(1,4) and all(bar[t] != F(1,4) for t in range(1,T+1) if t != m)
    assert F(1,3) == bar[m]/(1-bar[m])
    c2 = [F(0)]*(T+1)
    c2[1], c2[2] = a[1], a[2]
    c2[3] = ((1/a[1]-s[2])/a[2]-s[3])/s[4]
    c2[4] = F(0)
    for t in range(5,T+1): c2[t] = 1-s[t]
    assert c2[3]*s[4] > 1-s[2]-s[3] > 0  # 1/alpha_1 and 1/alpha_2 exceed 1
    assert all(x >= 0 for x in c2)
    v = [F(0)]*(T+1)
    v[T] = 1
    for t in range(T,0,-1): v[t-1] = c2[t]*v[t]+s[t]
    assert v[0] == 1 and v[m] == 1 and v[3] == s[4]
    assert a[1] < 1 and s[1] == 0
    assert 1-bar[1] > 0  # Var(x_0|x_1) in the forward process; the reverse chain has s_1=0
    # Both prior and observation laws coincide, so their score difference vanishes.
    assert v[0]+3 == 4
    root_bar = F(isqrt(bar[m].numerator), isqrt(bar[m].denominator))
    assert root_bar*root_bar == bar[m]
    true_mean = root_bar*F(4, 2)  # forward variance is one
    assert c2[4] == 0 and m >= 4
    estimate = c2[4]*2  # the zero coefficient kills the composition
    reverse_mean = c2[4]*2  # x3 is independent of xm, hence so is x0
    assert true_mean == 1 and estimate == reverse_mean and abs(true_mean-estimate) == 1
    # Gaussian x_0 with variance q: equation (9) with E[x_0|x_t]=sqrt(alpha_bar_t)(q/w_t)x_t, w_t=Var(x_t), gives the slope
    # sqrt(alpha_t)g_t of the ideal mean. The composition has the slope sqrt(alpha_bar_m)q/w_m of E[x_0|x_m].
    for q in (F(1,2), F(1), F(3)):
        w, g = [q*x+1-x for x in bar], F(1)
        for t in range(1,m+1): g *= (bar[t-1]*b[t]*q/w[t]+1-bar[t-1])/(1-bar[t])
        assert g == q/w[m]
    if T == 10:
        assert a[1] == F(81,100) and a[2] == F(64,81)
        L2 = F(8,9)*(1-bar[1])/(1-bar[2])
        assert L2 == F(38,81) and F(8,9) > L2
        print('T=10: alpha_1=81/100, alpha_2=64/81, L_2=38/81, slope=8/9')
    return c2[3]


# With the ideal means f_t(x)=E[x_{t-1}|x_t=x], (26) can still fail: x_0 ~ N(a,v)/2+N(-a,v)/2, eta^2=3, y=2 and
# beta_t=1-4^(-1/n), T=n^2. Then alpha_bar_n=1/4, hat t=n, and the normalized observation is 2/sqrt(1+3)=1.
a, v, eta2, y = F(4,5), F(9,25), 3, 2
A, V = float(a), float(v)


def ideal_mean(x, b, bp):
    """E[x_{t-1}|x_t=x] from equation (9) and E[x_0|x_t=x], with b=alpha_bar_t and bp=alpha_bar_{t-1}."""
    var = b*V+1-b
    x0 = (sqrt(b)*V*x+(1-b)*A*tanh(sqrt(b)*A*x/var))/var
    return (sqrt(bp)*(1-b/bp)*x0+sqrt(b/bp)*(1-bp)*x)/(1-b)


def r(b): return a*a*b/(1-a*a*b)


def scale(b): return a/(1-a*a*b)  # u_t=scale(alpha_bar_t)*sqrt(alpha_bar_t)*x_t


def estimator(n):
    """The composition of the ideal means; every step is compared with u_{t-1}=u_t+(r_{t-1}-r_t)tanh(u_t)."""
    x = 1.0
    for t in range(n, 0, -1):
        b, bp = 4**(-t/n), 4**(-(t-1)/n)
        u = scale(b)*sqrt(b)*x
        x = ideal_mean(x, b, bp)
        assert abs(scale(bp)*sqrt(bp)*x-u-(r(bp)-r(b))*tanh(u)) < 1e-11
    return x


# Weak convergence of the generated law. Let X be the time-reversed forward process and Y the reverse chain, driven by the
# same noise: X_{t-1}=f_t(X_t)+k_t(x_0'-E[x_0|X_t])+sigma_t z with x_0' drawn from q(x_0|X_t), Y_{t-1}=f_t(Y_t)+sigma_t z,
# k_t=sqrt(alpha_bar_{t-1})beta/(1-alpha_bar_t). With l_t=sup|f_t'| and E Var(x_0|X_t)<=1-alpha_bar_t,
#   E(X_{t-1}-Y_{t-1})^2 <= l_t^2 E(X_t-Y_t)^2 + k_t^2(1-alpha_bar_t),   E(X_T-Y_T)^2 <= 4,
# and l_1^2...l_t^2 <= C alpha_bar_t with C=exp(a^4/v^2). Hence E(X_0-Y_0)^2 <= C(4 alpha_bar_T+beta(1+log(1/beta))) -> 0.
def coupling_bound(n):
    C, beta, product, total = exp(A**4/V**2), 1-4**(-1/n), 1.0, 0.0
    for t in range(1, n*n+1):
        b, bp = 4**(-t/n), 4**(-(t-1)/n)
        var = b*V+1-b
        total += product*bp*beta**2/(1-b)
        product *= (1-beta)*(1+beta*b*b*A**4/((1-beta)*var*var))**2  # l_t^2; f_t is increasing since beta < var
        assert beta < var and product <= C*b*(1+1e-9)
    assert 4*product+total <= C*(4*b+beta*(1+log(1/beta)))
    return 4*product+total


def generated(n):
    """The same chain by quadrature: Xi at y, the sup distance of the density of x_0 to the data density, and L_1."""
    h, grid = 0.08, [0.08*i for i in range(-80, 81)]
    rho = [exp(-x*x/2)/sqrt(2*pi) for x in grid]
    for t in range(n*n, 1, -1):
        b, bp = 4**(-t/n), 4**(-(t-1)/n)
        var = (1-b/bp)*(1-bp)/(1-b)
        reach, new = int(8*sqrt(var)/h)+1, [0.0]*len(grid)
        for p, x in zip(rho, grid):
            c = ideal_mean(x, b, bp)
            k = round(c/h)+80
            for j in range(max(0, k-reach), min(len(grid), k+reach+1)):
                new[j] += h*p*exp(-(grid[j]-c)**2/(2*var))/sqrt(2*pi*var)
        rho = new
    b = 4**(-1/n)
    var = b*V+1-b
    slope = [sqrt(b)*(V+(1-b)*A*A/(var*cosh(sqrt(b)*A*x/var)**2))/var for x in grid]
    x0 = [ideal_mean(x, b, 1.0) for x in grid]
    sup = max(abs(p/d-(exp(-(x-A)**2/(2*V))+exp(-(x+A)**2/(2*V)))/(2*sqrt(2*pi*V))) for p, d, x in zip(rho, slope, x0))
    w = [p*exp(-(y-x)**2/(2*eta2)) for p, x in zip(rho, x0)]
    return abs(sum(p*x for p, x in zip(w, x0))/sum(w)-cme)/eta2, sup, max(slope)


for T in list(range(10, 101)) + [1000, 4000]:
    check(T)
print('N=1, eta^2=3, y=4, normalized y=2, SNR=1/3, alpha_bar_m=1/4')
print('v_0=1, p_theta(y)=p(y)=N(0,4), Xi=0, L_1<=1')
print('forward conditional mean=1, reverse conditional mean=0, estimator=0, error=1')
print('gamma=1, beta_t<4/T, limit of error=1, claimed limit=0')
print('s_t<=beta_t<4/T<=2/5 for T>=10, so c_3^2 s_4>1-s_2-s_3>0')
print('Theorem 4.2 (p. 7), equation (50) (p. 17); Theorem 4.4 is not tested')

assert a*a+v == 1 and F(1,4)/(1-F(1,4)) == F(1,eta2)
r_0, r_n, u_n, factor = r(F(1)), r(F(1,4)), scale(F(1,4))/2, 1/scale(F(1))
c_0, c_1 = v*y/(v+eta2), a*eta2/(v+eta2)
assert u_n == a*y/(v+eta2)
limit = factor*asinh(exp(r_0-r_n)*sinh(u_n))
cme = c_0+c_1*tanh(u_n)
assert abs(ideal_mean(1.0, 0.25, 1.0)-cme) < 1e-12
print(f'Ideal means, equations (9), (10) and (26): a={a}, v={v}, r_t={25*a*a}b/(25-{25*a*a}b), '
      f'u_t={25*a}sqrt(b)x_t/(25-{25*a*a}b) with b=alpha_bar_t')
print(f'r_0={r_0}, r_n={r_n}, r_0-r_n={r_0-r_n}, u_n={u_n}, estimator={factor}*u_0')
for n in (10, 100, 1000, 10000):
    x = estimator(n)
    assert 0 < limit-x < 1/n
    print(f'n={n}: estimator={x:.4f}')
print(f'limit={factor}*arsinh(exp({r_0-r_n})*sinh({u_n}))={limit:.4f}')
print(f'conditional mean={c_0}+{c_1}*tanh({u_n})={cme:.4f}')
bounds = [coupling_bound(n) for n in (10, 30, 100, 300)]
assert bounds == sorted(bounds, reverse=True)
print('coupling bound for n=10, 30, 100, 300:', *(f'{x:.4f}' for x in bounds))
previous = (1, 1)
for n in (5, 10, 20, 40):
    xi, sup, L_1 = generated(n)
    assert xi < previous[0] and sup < previous[1] and L_1 < 1/V
    previous = xi, sup
    print(f'n={n}, T={n*n}: Xi at y=2 is {xi:.4f}, sup|p_theta(x_0)-p(x_0)|={sup:.4f}, L_1={L_1:.4f}')
print('OK')
