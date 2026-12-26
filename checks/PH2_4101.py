from fractions import Fraction
from itertools import product

words = {'A': '11000', 'B': '10011', 'C': '11100'}
gamma = Fraction(1, 4)
assert 0 < gamma < 1
start = ('', 0)
labels = {start: '1'}
for a, word in words.items():
    assert len(word) == 5 and word[0] == labels[start] and set(word) <= {'0', '1'}
    for k in range(1, 5):
        labels[a, k] = word[k]


def step(s, a):
    x, k = s
    return (x or a, min(k + 1, 4))


def observe(s):
    return s


# Histories include actions. Check unique inversion and trace coverage.
paths = {(start,)}
for k in range(5):
    inverse = {}
    traces = set()
    for path in paths:
        history = tuple(observe(v) if i % 2 == 0 else v for i, v in enumerate(path))
        assert inverse.setdefault(history, path) == path
        traces.add(''.join(labels[s] for s in path[::2]))
    assert traces == {w[:k + 1] for w in words.values()}
    paths = {p + (a, step(p[-1], a)) for p in paths for a in words}


def robustness(prefix):
    def atom(bit):
        return 1 - (0 if bit == '1' else 2)
    values = [(atom(x), atom(y)) for x, y in prefix]
    return min(max(min(-x, y) for x, y in values),
               min(max(-x, y) for x, y in values))


def best(table):
    return {a for a, v in table.items() if v == max(table.values())}


pairs = {a + b for a, b in product(words, repeat=2)}
q, extended, success = {}, {}, {}
print('Theorem 5.3, Definition 5.2, p. 6; Figure 9, p. 16; Appendix A.2, p. 14')
print(words, 'gamma =', gamma)
for pair in sorted(pairs):
    a, b = pair
    s = t = start
    prefix, rewards = [], []
    for k in range(5):
        prefix.append(labels[s] + labels[t])
        rewards.append(robustness(prefix))
        if k:
            # Hence every continuation has the same rewards and all actions tie.
            assert {(step(s, x), step(t, y)) for x, y in pairs} == {(step(s, a), step(t, b))}
        if k == 4:
            assert step(s, a) == s and step(t, b) == t
        s, t = step(s, a), step(t, b)
    success[pair] = int('01' in prefix and '10' not in prefix)
    assert robustness(prefix + prefix[-1:]) == rewards[-1] == 2 * success[pair] - 1
    q[pair] = sum(gamma**k * r for k, r in enumerate(rewards[:4]))
    extended[pair] = q[pair] + gamma**4 * rewards[-1] / (1 - gamma)
    expected = ([-1, 1, 1, -1] if pair in ('BA', 'BC') else
                [-1, -1, 1, 1] if pair == 'AC' else [-1] * 4)
    assert rewards[:4] == expected
    group = 0 if pair in ('BA', 'BC') else 1 if pair == 'AC' else 2
    assert q[pair] == Fraction((-45, -75, -85)[group], 64)
    assert extended[pair] == (Fraction(-17, 24), Fraction(-7, 6), Fraction(-4, 3))[group]
    print(pair, prefix, rewards, q[pair], extended[pair], success[pair])

local = [{a: int(a in choices) for a in words} for choices in ('B', 'AC')]
greedy = {x + y for x, y in product(*map(best, local))}
assert best(q) == best(extended) == greedy == {'BA', 'BC'}
assert best(success) == {'AC'} and max(success.values()) == 1
assert all(success[p] == 0 for p in greedy)
assert len(pairs - greedy - best(success)) == 6
for table in (q, extended):
    assert min(table.values()) < table['AC'] < table['BA']
    assert len(set(table.values())) == 3
print('IGM:', greedy, 'satisfaction optimum:', best(success))
print('OK')
