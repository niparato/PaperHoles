"""Two-agent prefix MMS, A=1 and B in {a,b}, known types. Python 3.10+.

Run without arguments for the published checks. Example: --ratio 11/2 --limit 16
All payoffs and comparisons use integers. Fraction is only for input and sampling.
The fixed-word search, the adaptive game and the proposed policy are separate.
No repository imports, floating point, or pruning based on the conjectured length.
"""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import product


def require(ok, detail):
    if not ok:
        raise AssertionError(detail)


class Instance:
    def __init__(self, ratio):
        self.a, self.b = ratio.denominator, ratio.numerator
        self.types = (0, 1) if self.a != self.b else (0,)
        self.values = (self.a, self.b)
        self.memo = {}

    def mms(self, t, h):
        """Best attainable sum <= half; complement symmetry, no large bitsets."""
        if (t, h) not in self.memo:
            total = (t-h)*self.a + h*self.b
            self.memo[t, h] = max(s for i in range(h+1) for j in range(t-h+1)
                                  if 2*(s := i*self.b + j*self.a) <= total)
        return self.memo[t, h]

    def fixed(self, limit):
        """BFS on entire sets of possible histories for ONE common word.
        Merging words with the same (t,h,states) preserves all continuations.
        State (c,s) = number and value of goods held by B. No policy required.
        """
        level = {(0, frozenset({(0, 0)})): ''}
        for t in range(1, limit+1):
            nxt = {}
            for (h, states), word in level.items():
                for x in self.types:
                    need = self.mms(t, h+x)
                    new = set()
                    for c, s in states:
                        if 2*(t-c) >= t-1 and s >= need:
                            new.add((c, s))
                        if 2*(t-c-1) >= t-1 and s+self.values[x] >= need:
                            new.add((c+1, s+self.values[x]))
                    w = word + 'LH'[x]
                    if not new:
                        return w
                    nxt.setdefault((h+x, frozenset(new)), w)
            level = nxt
        return None

    def adaptive(self, limit):
        """First forced loss, capped at limit. State is one actual history.
        Foe minimizes over next items, allocator maximizes over current replies.
        No legal reply means loss NOW. limit+1 means survival through limit.
        """
        @cache
        def loss(t, h, u, v):
            # u,v = number of low, high goods B owns
            if t == limit:
                return limit+1
            worst = limit+1
            for x in self.types:
                need = self.mms(t+1, h+x)
                best = t+1
                for i, j in ((u, v), (u+1-x, v+x)):
                    if i+j <= (t+2)//2 and self.a*i + self.b*j >= need:
                        best = max(best, loss(t+1, h+x, i, j))
                worst = min(worst, best)
            return worst
        result = loss(0, 0, 0, 0)
        loss.cache_clear()
        return result if result <= limit else None

    def pairs(self, limit):
        """Try the proof's policy against every continuation, merging equal states.
        Odd: prefer A on a low with equal high counts iff B still meets MMS.
        Even: give to the other agent. Return the first failing time if any.
        """
        states = {(0, 0, 0)}  # h, number B owns, high count B owns
        for t in range(1, limit+1):
            nxt = set()
            for h, c, v in states:
                before = (c-v)*self.a + v*self.b
                for x in self.types:
                    need = self.mms(t, h+x)
                    if t % 2:
                        to_b = not (x == 0 and 2*v == h and before >= need)
                    else:
                        to_b = c < t//2
                    nc, nv = c+to_b, v+x*to_b
                    if t-nc < t//2 or (nc-nv)*self.a + nv*self.b < need:
                        return t
                    nxt.add((h+x, nc, nv))
            states = nxt
        return None

    def exchange_check(self, limit):
        """Compare one greedy run with ALL feasible states for each common input.
        Keep exploring other words after a failure. A dead prefix has no extension.
        """
        level = {(0, frozenset({(0, 0)}), (0, 0))}
        for t in range(1, limit+1):
            nxt = set()
            for h, states, greedy in level:
                for x in self.types:
                    need, value = self.mms(t, h+x), self.values[x]
                    valid = frozenset((i, j) for c, s in states
                                      for i, j in ((c, s), (c+1, s+value))
                                      if t-i >= t//2 and j >= need)
                    if not valid:
                        continue
                    c, s = greedy
                    # H prefers B, L prefers A. Test the current choice directly.
                    options = ((c, s), (c+1, s+value))
                    pick = next(((i, j) for i, j in (options[x], options[1-x])
                                 if t-i >= t//2 and j >= need), None)
                    require(pick in valid, (self.a, self.b, t, h, x, greedy, valid))
                    nxt.add((h+x, valid, pick))
            level = nxt

    def trace(self, word):
        """Independent subset-sum DP and counts for a specified word."""
        sums, total = {0}, 0
        counts = Counter({(0, 0): 1})
        trace = []
        for t, letter in enumerate(word, 1):
            val = self.values[letter == 'H']
            sums = sums | {s+val for s in sums}
            total += val
            need = max(min(s, total-s) for s in sums)
            require(need == self.mms(t, word[:t].count('H')), (word, t, need))
            nxt = Counter()
            for (c, s), ways in counts.items():
                for i, j in ((c, s), (c+1, s+val)):
                    if t-i >= t//2 and j >= need:
                        nxt[i, j] += ways
            counts = nxt
            trace.append((need, sum(counts.values())))
        return trace


def prediction(r):
    return None if r.denominator == 1 else max(8, 2*(r.numerator//r.denominator)+4)


def family(r):
    k = r.numerator//r.denominator
    return 'L'*(2*k) + 'HHLH' + ('LH' if k == 1 else '')


def check(r, limit, verbose=False):
    inst = Instance(r)
    w = inst.fixed(limit)
    f = len(w) if w else None
    g = inst.adaptive(limit)
    p = inst.pairs(limit)
    inst.exchange_check(limit)
    bound = prediction(r)
    expected = bound if bound and bound <= limit else None
    require(f == g == p == expected, (r, limit, w, g, p, expected))
    if w:
        require(inst.trace(w)[-1][1] == 0, (r, w))
        witness = family(r)
        tr = inst.trace(witness)
        k = r.numerator//r.denominator
        counts = [1 << min((i+1)//2, k) for i in range(1, f)] + [0]
        require([n for _, n in tr] == counts, (r, witness, tr, counts))
    if verbose:
        print(f'r={r}  limit={limit}  fixed={f}  adaptive={g}  pairs={p}')
        if w:
            print('  BFS:', w, ' family:', witness)
            print('  B MMS (integer scale):', *[m for m, _ in tr])
            print('  surviving histories:  ', *[n for _, n in tr])


def grid(n):
    # Any two bundles of one prefix differ on <= n goods. A crossing r=p/q>1
    # thus has p+q<=n. Include ties, every open cell and the unbounded ray.
    cuts = sorted({Fraction(1)} | {Fraction(p, q) for q in range(1, n+1)
                                  for p in range(q+1, n-q+1)})
    return sorted(cuts + [(x+y)/2 for x, y in zip(cuts, cuts[1:])] + [cuts[-1]+1])


def hidden_scale():
    # One policy for all scales, only numerical values revealed. r=3/2 sample.
    # First value 6 in both words. Test feasible first recipients by enumeration.
    def firsts(vals):
        allowed = set()
        for choices in product('AB', repeat=len(vals)):
            a = b = total = 0
            sums = {0}
            for t, (who, value) in enumerate(zip(choices, vals), 1):
                a += who == 'A'
                b += value*(who == 'B')
                total += value
                sums |= {s+value for s in sums}
                if a < t//2 or b < max(min(s, total-s) for s in sums):
                    break
            else:
                allowed.add(choices[0])
        return allowed
    require(firsts([6, 9, 6, 9]) == {'A'} and firsts([6, 4, 4, 6]) == {'B'},
            'hidden-scale first recipients')
    print('Hidden scale r=3/2: 6,9,6,9 forces A first; 6,4,4,6 forces B first.')


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--ratio', type=Fraction, help='single rational ratio >= 1')
    parser.add_argument('--limit', type=int, default=30, help='finite search horizon')
    args = parser.parse_args()
    if args.limit < 1 or (args.ratio is not None and args.ratio < 1):
        parser.error('require limit >= 1 and ratio >= 1')
    print('None = no failure at or before the specified limit.')
    if args.ratio is not None:
        check(args.ratio, args.limit, True)
        return
    for r in ('3/2', '5/2', '7/2', '9/2', '11/2', '13/2', '15/2',
              '1', '2', '3', '4', '5'):
        check(Fraction(r), args.limit, True)
    for r, word, counts in [('3/2', 'HHLLLHLH', [2,2,4,4,4,4,4,0]),
                            ('5/2', 'HHLLLLLH', [2,2,4,4,8,8,8,0])]:
        require([n for _, n in Instance(Fraction(r)).trace(word)] == counts, word)
    print('PASS: both original eight-item history counts.')
    points = grid(args.limit)
    for r in points:
        check(r, args.limit)
    print(f'PASS: {len(points)} ratios including 1, ties and open cells through n={args.limit}.')
    print('PASS: greedy succeeds on every feasible word in the tested cells and horizon.')
    hidden_scale()


if __name__ == '__main__':
    main()
