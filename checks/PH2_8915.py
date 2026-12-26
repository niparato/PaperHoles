from fractions import Fraction
from math import comb, factorial, isqrt, prod

C, k = 2, 16
limit = C * k**2
primes = [n for n in range(2, limit + 1)
          if all(n % d for d in range(2, isqrt(n) + 1))]
assert C > 0 and k >= 2 and len(primes) >= k
print('Theorem 4 p. 13; (32) p. 12; (38) p. 13')
print('C, k, limit, prime count:', C, k, limit, len(primes))
subsets = 2**(k-1)
assert subsets > limit
# The pigeonhole condition holds for every possible modulus, hence every draw.
eligible = sum(a >= subsets for a in primes)
success_bound = Fraction(comb(eligible, k), comb(len(primes), k))
assert success_bound == 0
print('subsets, probability of non-minimality:', subsets, 1 - success_bound)

# Exhibit a collision for each index of one admissible draw.
p = primes[:k]
assert len(set(p)) == k and all(0 < a <= limit for a in p)
ell = sum(p)
for j, a in enumerate(p):
    seen = {0: (0, set())}
    for i, b in enumerate(p):
        if i == j:
            continue
        for s, indices in list(seen.values()):
            t, A = s + b, indices | {i}
            if t % a in seen:
                u, B = seen[t % a]
                if t < u:
                    t, u, A, B = u, t, B, A
                U, V = A - B, B - A
                m, rem = divmod(t - u, a)
                assert U and not rem and m >= 0 and j not in U | V
                x = [1 - (h in U) + (h in V) for h in range(k)]
                x[j] += m
                assert min(x) == 0 and sum(v*w for v, w in zip(x, p)) == ell
                break
            seen[t % a] = t, A
        else:
            continue
        break
    else:
        raise AssertionError('missing collision')

# A uniform bound over all draws on the product in (38).
sums = k * limit + 1
assert 2**k > sums
print('ordinary subsets, possible sums at most:', 2**k, sums)
lower = Fraction(1, 3**k)
upper = Fraction(2**k, factorial(k+1))
assert prod(Fraction(2, a) for a in p) <= upper < lower
print('joint probability lower bound, product upper bound:', lower, upper)
print('OK')
