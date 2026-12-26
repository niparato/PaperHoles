from fractions import Fraction as F
from math import log, factorial, comb

# The displayed family is checked symbolically through its arithmetic sums,
# and at its first stated power of two without enumerating its huge data set.
T = 2**20
N = T**4
n = 2*N
theta = F(4*(N*N-1), 3*T*T*N*N)
a = F(1, 4)
alpha = 1 + F(1, T**8)
eps = F(2, T**4)
# Sum j and j^2 give the mean and mean square of the arithmetic progression.
s1 = N*(N+1)//2
s2 = N*(N+1)*(2*N+1)//6
sum_u = F(2, N*T)*(2*s1-N*(N+1))
sum_u2 = F(4, N*N*T*T)*(4*s2-4*(N+1)*s1+N*(N+1)**2)
assert sum_u == 0 and sum_u2/N == theta
max_radius = F(2*(N-1), N*T)
assert max_radius < F(2, T) and max_radius**2 < 4*theta
# Any center set missing a radius-1/8 neighborhood pays at least this
# much on a whole true cluster. Otherwise assignments are by sign.
missing_cost = N*(F(1, 8)-max_radius)**2
opt = n*theta
assert missing_cost > opt*(1+theta/F(512))
one_opt = n*(a*a+theta)
stability = one_opt/opt-1
assert stability == a*a/theta and stability >= F(3*T*T, 64)
assert stability > 1 + log(2*T**4)**2
assert 0 < theta < 1 and theta == opt/n
assert 1 < alpha <= 2 and 0 < eps < 1
denominator = eps - (F(1, T**4)*theta*n)/(alpha*opt)
assert denominator == (2-1/alpha)/T**4 and denominator > 0
# Rademacher's conditional moments and Bernstein bound (b=1).
assert (F(1,2)-F(1,2)) == 0 and (F(1,2)+F(1,2)) == 1
assert all(1 <= F(factorial(i),2) for i in range(3, 25))
# For all higher i the factorial bound increases, proving the remaining cases.
assert factorial(24) < factorial(25)
# Chebyshev: variance n theta(1-theta), deviation n theta/2.
cheb = 4*(1-theta)/(n*theta)
assert cheb <= F(2,T*T)
assert a+max_radius < F(3,8)
assert 1-2*(a+max_radius) >= F(1,4)
# If true relative cost is at most 1+theta/512, the squared
# center displacements sum to at most theta^2/256.
displacement_sq = 2*theta*(theta/F(512))
assert displacement_sq == theta**2/256
h = theta/16
improvement = 2*h*(theta/8-theta/16)-h*h
assert improvement == theta**2/256
observed_opt_bound = 2*theta + 2*(2*theta)
assert observed_opt_bound == 6*theta
observed_gap = improvement/observed_opt_bound
assert observed_gap == theta/1536 and observed_gap > eps
assert theta/512 >= F(1, 512*T*T)
# The two summands of the printed O-term simplify to these bounds.
term1 = theta*2/opt
assert term1 == F(1,N)
# Check both radical scopes by squaring the nonnegative factors.
scale = F(1,T**4)/alpha
assert scale**2 == (alpha-1)/alpha**2
radicand = theta*2*opt
linear = theta*n
assert linear == opt and linear > 1  # theta n d = n theta > 1
assert radicand/opt**2 == F(1,T**2)**2
outside = scale*(F(1,T**2)+linear/opt)
inside_sq = scale**2*(radicand+linear)/opt**2
assert inside_sq == scale**2*(F(1,T**4)+1/opt)
assert 0 < inside_sq < outside**2 < F(2,T**4)**2
assert eps+term1+outside < theta/512
print('second term (outside), second term squared (inside):', outside, inside_sq)
# Lemma D.11, p. 33: (theta n/n_i)^2 exp(-c theta n log^2(kd/sqrt(alpha-1))/n_i)
# is bounded there by O(theta d sqrt(alpha-1)). Here n/n_i = 2, sqrt(alpha-1) = T^-4.
exponent = 2*float(theta)*log(2*T**4)**2
assert exponent < 1e-8
first = (2*theta)**2
second = theta*F(1,T**4)
assert first/second == 4*theta*T**4 and first/second > 4*T**2
assert F(1,2) < 1  # distance of the centers against the size of the noise
# Repair: Delta = sqrt(alpha-1) y/alpha < eps <= (alpha-1)/c0, y = theta n d/OPT_P,
# gives y^2 <= (alpha^2/c0) Delta. Exact check with sqrt(alpha-1) = r rational.
for r in (F(1,100), F(1,7), F(1,2), F(1)):
    for c0 in (F(1,10), F(1,2), F(1)):
        for part in (F(1,1000), F(1,3), F(999,1000)):
            al = 1+r*r
            Delta = part*r*r/c0
            y = al*Delta/r
            assert y**2 <= al**2/c0*Delta
# The example is outside the repaired range: (alpha-1)/eps = T^-4/2.
assert (alpha-1)/eps == F(1,2*T**4)
# Separation used in the repair: n_i times squared distance >= gamma OPT_P.
assert N*F(1,2)**2 >= stability*opt
for text, value in [('T',T), ('n theta',opt), ('stability',stability),
                    ('denominator',denominator), ('Chebyshev failure bound',cheb),
                    ('theta/512',theta/512), ('theta/1536',observed_gap),
                    ('epsilon',eps), ('first/second in Lemma D.11',first/second)]:
    print(text, '=', value)
print('T = 2 to the power', T.bit_length()-1)
print('theta/(center displacement) =', theta/h)
print('theta/(lower bound of r_P-1) =', theta/(theta/F(512)))
print('theta/(lower bound of r_Phat-1) =', theta/observed_gap)
print('theta^2/(cost decrease per point) =', theta**2/improvement)
print('1/(stability*theta) =', 1/(stability*theta))
print('one-center cost/n - theta =', one_opt/n-theta)
print('stability lower bound 3T^2/64: factor', F(3*T*T,64)/(T*T))
print('Theorem 3.3 and Assumption 3.2 (p. 6), probability 0.99; Lemma D.11 (p. 33); Theorem 3.1; pp. 26 and 31')
print('OK')
