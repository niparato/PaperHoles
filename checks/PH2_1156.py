from fractions import Fraction as F
from itertools import product

h = {0: F(1), 1: F(0)}
m = {0: F(0), 1: F(1)}
n, k, alpha = 2, 2, F(1, 2)
def tv(p, q):
    return sum(abs(p.get(x, 0) - q.get(x, 0)) for x in p.keys() | q.keys()) / 2

def law(dist):
    out = {}
    for x, px in dist.items():
        for y, py in h.items():
            out[(x, y)] = px * py
    return {x: p for x, p in out.items() if p}

def concat(p, count):
    out = {}
    for samples in product(p, repeat=count):
        prob = F(1)
        for s in samples:
            prob *= p[s]
        seq = sum(samples, ())
        out[seq] = out.get(seq, F(0)) + prob
    return out

def auroc(p, q, score):
    return sum(pp * qq * (F(1) if score(x) > score(y) else F(1, 2) if score(x) == score(y) else F(0)) for x, pp in p.items() for y, qq in q.items())

human, machine = law(h), law(m)
delta = tv(h, m)
assert n == len(next(iter(machine))) and 0 <= alpha <= 1
assert all(sum(s) == n * (1-alpha) for s in machine)
assert delta > 0 and h[0] == 1 and m[0] == 0
ph, pm = concat(human, k), concat(machine, k)
# Deterministic endpoint gates: 0 for human and 1 for machine.
gated_h = {tuple(0 * v for v in x): p for x, p in ph.items()}
gated_m = {tuple(1 * v for v in x): p for x, p in pm.items()}
score = lambda x: max(x)
distance = tv(gated_h, gated_m)
auc = auroc(gated_m, gated_h, score)
golden = 1 - alpha
gap = 1 - golden
assert distance == 1 and auc == 1 and gap > 0
# Appendix C.4's ideal filtering removes the human component, leaving
# k independent pure-machine draws against the collapsed human class.
ideal_m = {(1,) * k: F(1)}
ideal_h = {(0,) * k: F(1)}
ideal_auc = auroc(ideal_m, ideal_h, score)
assert ideal_auc == auc and F(0) < alpha
print(f'n={n}, k={k}, alpha={alpha}, delta={delta}')
print(f'HGT={next(iter(gated_h))}, MGT={next(iter(gated_m))}')
print(f'TV={distance}, AUROC={auc}, golden label={golden}, detector=1, gap={gap}')
print(f"alpha'=0, alpha={alpha}, ideal-filter AUROC={ideal_auc}")
print('OK')
