from collections import Counter
from fractions import Fraction
from math import exp

A, B = 'accdefgh', 'dijklmno'
w, L, s, d, m, k = 2, 8, 8, 92, 2, 2
tau = Fraction(1, 16*m)
S = 100000
assert len(A) == len(B) == s == 4*w == L
pairs = [o[i:i+w] for o in (A, B) for i in range(s-w+1)]
assert len(pairs) == len(set(pairs)) == 14
assert d > 8*w and s < d/2 and m*(d+s-2) >= 128
counts = Counter()
ends = Counter()  # strings whose background is exactly their first or exactly their last L/4 = w pixels
bad = 0
witness = None
for a in range(-s+1, d+1):
    for b in range(-s+1, d+1):
        image = ['#'] * d
        for obj, start in ((A, a), (B, b)):
            for j, ch in enumerate(obj):
                if 0 <= start+j < d:
                    image[start+j] = ch
        image = ''.join(image)
        windows = {image[i:i+L] for i in range(d-L+1) if '#' not in image[i:i+L]}
        counts.update(windows)
        ends.update({z for z in (image[i:i+L] for i in range(d-L+1))
                     if z[:w] == '#'*w and '#' not in z[w:] or z[-w:] == '#'*w and '#' not in z[:-w]})
        if '#acd' in image:
            bad += 1
            witness = (a, b, image[ max(0,image.index('#acd')) : image.index('#acd')+8])
N = (d+s)**2
assert N == 10000
assert counts[A] == 7225 and counts[B] == 8500
other = {x: n for x, n in counts.items() if x not in (A, B)}
assert len(other) == 68 and max(other.values()) == 170
assert bad == 89 and witness is not None
assert Fraction(max(other.values()), N) < tau < Fraction(counts[A], N)
gap = tau - Fraction(max(other.values()), N)
exponent = 2*S*gap*gap
assert exponent == Fraction(16245,400)
bound = 70*exp(-float(exponent)) + exp(-S*bad/N)
assert bound < 0.9
# In the witness, cd is assembled from the initial c of A and initial d of B.
a, b, fragment = witness
assert b == a+2 and fragment.startswith('#acd')
print('Theorem 15, p. 10; Lemma 32, p. 29')
print('w=2 L=8 s=8 d=92 m=2 k=2; d+s-2=98; 128')
print('14 distinct pairs; tau=1/32; 10000 placements')
print('A: 7225/10000; B: 8500/10000')
print('68 other windows; maximum 170/10000; bad 89/10000')
print('S=100000; Hoeffding exponent 40.6125; bad exponent 890')
print('success <= 70 exp(-40.6125) + exp(-890) =', bound)
image = list('#'*d)
for obj, start in ((A, 1), (B, 3)):
    for j, ch in enumerate(obj):
        image[start+j] = ch
assert ''.join(image).startswith('#acdijklmno#')
assert A[2:6] == 'cdef' and B[2:6] == 'jklm'
core = A[w:-w]
assert core[:w] == 'cd' and core[-w:] == 'ef'
left = ''.join(image[1:]).split(core[:w], 1)[0]
assert left == 'a' and A[:w] == 'ac' and len(left) < w
print('witness positions 1 and 3: #acdijklmno#; false end a, true end ac; cores cdef and jklm')
print('16m; 9/10; m(d+s-2)=', m*(d+s-2))

# Repair: the frequency test of line 2 also selects the pieces at the ends.
single = ['#'*w + o[:3*w] for o in (A, B)] + [o[-3*w:] + '#'*w for o in (A, B)]
low = min(ends[z] for z in single)
high = max(n for z, n in ends.items() if not any(z[w:3*w] in o for o in (A, B)))
assert Fraction(low, N) >= Fraction(2, 9*m) > 2*tau
assert Fraction(high, N) < Fraction(2, m*d) <= tau/2
d_min = 4/(m*tau)  # 2/(md) <= tau/2 holds exactly from this d on
assert d_min == 64
# (2/m)(d-L+1)^2/(d+s)^2 > 2/(9m) and (d-L+1)/(d+L)^2 < 1/d whenever d > 8w and s < d/2
for D in range(64, 401):
    for W in range(1, (D-1)//8 + 1):
        assert 9*(D-4*W+1)**2 > (D + (D-1)//2)**2 and D*(D-4*W+1) < (D+4*W)**2
pieces = sorted({z[w:3*w] for c in (counts, ends) for z, n in c.items() if Fraction(n, N) >= tau})
segments = list(pieces)
while True:  # Algorithm 1: merge the two segments with the longest overlap of at least w pixels
    merges = [(t, x, y) for x in segments for y in segments if x != y
              for t in range(w, min(len(x), len(y)) + 1) if x[-t:] == y[:t]]
    if not merges:
        break
    t, x, y = max(merges)
    segments = [z for z in segments if z not in (x, y)] + [x + y[t:]]
assert sorted(segments) == [A, B]
print('Repair, in place of lines 4-10, with Lemma 12 and Lemma 29, for d >=', d_min)
print('end strings of one object: at least', low, 'placements; with a mixed middle: at most', high)
print('frequent pieces', pieces, 'give', sorted(segments))
print('OK')
