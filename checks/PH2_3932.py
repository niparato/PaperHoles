from fractions import Fraction
from itertools import product

print('Theorem 6.2 (p. 10), Section 6 (p. 9), Appendix E (p. 19), (2.1)-(2.2) (p. 3)')


def check(reaction_loss, m=3):
    copies = m if reaction_loss else 1
    G = []
    for c in range(0, 3 * copies, 3):
        G.extend(({c + 1, c + 2}, {c}, {c}))
    V = range(len(G))
    assert all(x not in G[x] and all(x in G[y] for y in G[x]) for x in V)
    d = max(map(len, G))
    assert d == 2 and d >= 1
    if reaction_loss:
        centers = list(range(0, len(G), 3))
        assert len(set(centers)) == m
        H = {(0, 1, 0) * copies, (0, 0, 1) * copies}
        target = (1,) * len(G)
        assert len(H) == 2 and target not in H
    else:
        centers = [0] * m
        H = {(0, i, j) for i, j in product((0, 1), repeat=2)}
        target = (0, 1, 0)
        assert len(H) == 4 and target in H
    assert all(len(h) == len(G) and set(h) <= {0, 1} for h in H | {target})
    threshold = Fraction(d, d + 1)
    assert threshold == Fraction(2, 3)

    def reaction(c, h):
        positive = {x for x in G[c] if h[x]}
        return {c} if h[c] or not positive else positive

    def disagreements(c, h):
        points = reaction(c, h) if reaction_loss else G[c]
        return {x for x in points if h[x] != target[x]}

    weights = dict.fromkeys(H, Fraction(1))
    losses = dict.fromkeys(H, 0)
    mistakes = 0
    for t, c in enumerate(centers, 1):
        total = sum(weights.values())
        shares = tuple(sum(weights[h] for h in H if h[x]) / total for x in V)
        assert shares == (0, Fraction(1, 2), Fraction(1, 2)) * copies
        prediction = tuple(int(s >= threshold) for s in shares)
        assert prediction == (0, 0, 0) * copies
        assert reaction(c, prediction) == {c}
        errors = disagreements(c, prediction)
        assert errors == ({c} if reaction_loss else {c + 1})
        bit = int(bool(errors))
        assert (target[c], bit) == (int(reaction_loss), 1)
        mistakes += bit
        for h in H:
            losses[h] += bool(disagreements(c, h))
        if reaction_loss:
            assert {tuple(reaction(c, h)) for h in H} == {(c + 1,), (c + 2,)}
            assert set(losses.values()) == {0}  # Neither expert would incur a loss-based penalty.
        else:
            assert prediction[c] == target[c]  # No reaction-set error.
        opt = min(losses.values())
        assert opt == 0 and mistakes == t

        positive = {x for x in G[c] if prediction[x]}
        assert bit and not prediction[c] and not positive  # line 9
        penalized = {h for h in H if not h[c]}
        assert penalized == H
        for h in penalized:
            weights[h] /= 2
        assert set(weights.values()) == {Fraction(1, 2**t)}
        assert all(w / sum(weights.values()) == Fraction(1, len(H)) for w in weights.values())
        print(t, shares, '<', threshold, 'mistakes', mistakes, 'OPT', opt)

    lower = Fraction(1, 2**opt)
    actual = sum(weights.values())
    assert actual == Fraction(len(H), 2**m) < lower == 1
    print(f'W_{t+1} = {actual} < {lower}; claimed order O({2*(d+1)} log {len(H)})')


def changed_vote(max_degree=4):
    # Repair: vote for x = 0, else for every neighbor labeled 1, else for None.
    # The loss at x depends only on x and its neighbors, so stars suffice.
    for d in range(1, max_degree + 1):
        labelings = list(product((0, 1), repeat=d + 1))

        def points(h):  # reaction set (2.1) of the agent at x = 0
            positive = {y for y in range(1, d + 1) if h[y]}
            return {0} if h[0] or not positive else positive

        def errs(h, target):  # (2.2)
            return any(h[y] != target[y] for y in points(h))

        votes = {h: points(h) if any(h) else {None} for h in labelings}
        options = {None, *range(d + 1)}
        assert len(options) == d + 2 and all(v and v <= options for v in votes.values())
        for option, target in product(options, labelings):
            prediction = [int(y == option) for y in range(d + 1)]
            if errs(prediction, target):
                assert all(errs(h, target) for h in labelings if option in votes[h])
    print('changed vote: when the learner errs, every expert that voted for its option errs too')


check(False)
check(True)
changed_vote()
print('OK')
