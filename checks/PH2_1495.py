from fractions import Fraction
from itertools import product
from math import log

# A hash is represented by its input, with sorted multisets.
def H(s, xs):
    return (s, tuple(sorted(xs, key=repr)))

def graph(n):
    return [sorted({(i-1)%n, (i+1)%n, n+i}) for i in range(n)] + [[i] for i in range(n)]

def wl(adj, layers):
    c = [1]*len(adj)
    for _ in range(layers):
        c = [H(c[v], [c[u] for u in adj[v]]) for v in range(len(adj))]
    return c

def local_colors(adj, v):
    return {H(bits[0], bits[1:]) for bits in product((0,1), repeat=len(adj[v])+1)}

def can_send(target, sources):
    return any(H(sources[0] if bits[0] else 0, [x if b else 0 for x,b in zip(sources[1:], bits[1:])]) == target
               for bits in product((0,1), repeat=len(sources)))

G, K = graph(6), graph(4)
A = H(0,[0,1,1]); B = H(1,[1,1,1]); C = H(0,[1,1,1])
Z = H(0,[0,0,0]); E = H(0,[0,0,B]); F = H(0,[0,A,C])
D = H(0,[A]); T = H(Z,[D,E,F])
assert B != C and wl(G,3)[0] == wl(K,3)[0]
assert all(wl(G,3)[0] == wl(K,3)[v] for v in range(4))
# Any leaf has one neighbor, so its final multiset cannot equal T's.
# D as a second-layer leaf forces the root's first-layer color to A.
# Enumerate all first-layer cycle colors; independent incoming bits realize them.
colors = [local_colors(K,v) for v in range(4)]
count = 0
for root, left, opposite, right in product(*colors):
    if root != A:
        continue
    # Left and right each also receive a leaf color, which cannot equal B or C
    # (their first-layer multisets have different cardinalities).
    if ((can_send(E,[left,root,opposite,0]) and can_send(F,[right,root,opposite,0])) or
        (can_send(F,[left,root,opposite,0]) and can_send(E,[right,root,opposite,0]))):
        count += 1
assert count == 0
# Specify only the bits needed for the witness; all others are unrestricted.
# (layer, receiver, sender, survival); six leaves have indices 6,...,11.
bits = []
def setbits(layer, v, successes, failures):
    assert not set(successes)&set(failures)
    bits.extend((layer,v,u,1) for u in successes)
    bits.extend((layer,v,u,0) for u in failures)
setbits(1,0,[1,5],[0,6])
setbits(1,2,[2,1,3,8],[])
setbits(1,4,[3,5,10],[4])
setbits(2,0,[],[0,1,5,6])
setbits(2,6,[0],[6])
setbits(2,1,[2],[1,0,7])
setbits(2,5,[0,4],[5,6+5])
setbits(3,0,[0,1,5,6],[])
assert len(bits) == len(set((l,v,u) for l,v,u,b in bits))
p = Fraction(1)
for l,v,u,b in bits:
    assert u == v or u in G[v]
    q = Fraction(1, len(G[v])+1)
    p *= q if b else 1-q
# Recompute witness with unspecified bits set to zero.
active = {(l,v,u):b for l,v,u,b in bits}
c = [1]*len(G)
for l in range(1,4):
    c = [H(c[v] if active.get((l,v,v),0) else 0, [c[u] if active.get((l,v,u),0) else 0 for u in G[v]]) for v in range(len(G))]
assert c[0] == T and p > 0
assert p.denominator == 2**58
print('witness probability = 531441/2^58 =', p)
print('MPC upper bound = about', round(-log(float(p)), 3))
print('matching first-layer configurations =', count)
print('OK')
