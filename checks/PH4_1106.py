from collections import defaultdict
from fractions import Fraction as Q
from itertools import product


def bits(r):
    n, m = r.numerator, r.denominator
    assert n > 0 and not n & (n - 1) and not m & (m - 1)
    return n.bit_length() - m.bit_length()


U = range(4)
pairs = list(product(U, repeat=2))
policy = {0: Q(1)}
T = 5
print('Definition 2 (p. 21); Corollary 6.1 (p. 22)')
for d in (2, 4):
    q = 4 // d
    prior = {j: Q(1, d) for j in range(d)}
    assert sum(prior.values()) == sum(policy.values()) == 1
    assert list(policy) == [0]
    joint = {}
    for j in prior:
        kernel = {'*': {(q*j + v, u): Q(1, 4*q) for v, u in product(range(q), U)}}
        for x, y in pairs:
            kernel[x, y] = {(y, u): Q(1, 4) for u in U}
        for state, row in kernel.items():
            assert sum(row.values()) == 1 and set(row) <= set(pairs)
            if state != '*':
                two = defaultdict(Q)
                for mid, p in row.items():
                    for end, r in kernel[mid].items():
                        two[end] += p*r
                assert two == dict.fromkeys(pairs, Q(1, 16))
        paths = {('*',): prior[j]}
        for _ in range(T - 1):
            paths = {path + (s,): p*r for path, p in paths.items()
                     for s, r in kernel[path[-1]].items()}
        for path, p in paths.items():
            joint[j, path[1], path[2:]] = p
    assert sum(joint.values()) == 1
    obs, obs_j = defaultdict(Q), defaultdict(Q)
    for (j, s, future), p in joint.items():
        obs[s] += p
        obs_j[s, j] += p
    assert obs == dict.fromkeys(pairs, Q(1, 16))
    gain = Q(0)
    for (s, j), p in obs_j.items():
        assert s[0] // q == j and p == obs[s]
        gain += p * bits(p / obs[s] / prior[j])
    assert gain == bits(d)
    print('d, q, gain:', d, q, gain)
    for k in range(1, T - 1):
        block, block_j, both, full = (defaultdict(Q) for _ in range(4))
        for (j, s, future), p in joint.items():
            b = future[k-1:]
            block[b] += p
            block_j[b, j] += p
            both[b, s] += p
            full[b, s, j] += p
        residual = reward = entropy = Q(0)
        for (b, s, j), p in full.items():
            masked = block_j[b, j] / block[b]
            updated = p / both[b, s]
            assert masked == prior[j] < updated == 1
            residual += p * bits(updated / masked)
            entropy -= p * bits(masked)
            pred = both[b, s] / obs[s]
            if k >= 2:
                assert pred == block[b] == Q(1, 16)*Q(1, 4)**(T-2-k)
            reward += p * bits(pred / block[b])
        assert residual == entropy == gain > 0
        if k >= 2:
            assert reward == 0 < gain
        print('K, block probability, masked true mass, residual, reward:',
              k, block[b], masked, residual, reward)
print('OK')
