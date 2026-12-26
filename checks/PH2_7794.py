from itertools import product

places = {'p', 'q'}
transitions = {'t'}
inputs = {'i': ('p', 't'), 'j': ('q', 't')}
outputs = {}
tokens = {'m': 'p'}

# Definition 2: incidence maps and the two surjections.
edges = list(inputs.values()) + list(outputs.values())
assert all(s in places and t in transitions for s, t in edges)
assert set(tokens.values()) <= places
assert {t for s, t in inputs.values()} == transitions
assert {s for s, t in edges} == places
assert len(edges) == len(set(edges))
marking = {s: list(tokens.values()).count(s) for s in places}
assert marking == {'p': 1, 'q': 0}
assert max(marking.values()) <= 1

# No output edge can map into the empty output set. By the cabling
# pullbacks and Definition 18 (or the in-boundary for a path), each
# source place has exactly one token. Name that place by its token.
assert not outputs
source_places = set(tokens)
place_image = tokens.copy()  # commuting marking square with identity on tokens
assert len(source_places) == 1 and set(place_image.values()) == {'p'}
possible_images = set()
for t in transitions:
    incoming = [s for s, u in inputs.values() if u == t]
    outgoing = [s for s, u in outputs.values() if u == t]
    print('transition fibres:', len(incoming), len(outgoing))
    assert (len(incoming), len(outgoing)) == (2, 0)
    assert any(incoming.count(s) > marking[s] for s in places)
    # Index source inputs by target edges via the etale bijection.
    # Even repeated choices of the same source place are allowed here.
    lifts = [xs for xs in product(source_places, repeat=len(incoming))
             if [place_image[x] for x in xs] == incoming]
    q_counts = {sum(place_image[x] == 'q' for x in xs)
                for xs in product(source_places, repeat=len(incoming))}
    print('possible q counts:', q_counts, 'required:', incoming.count('q'))
    assert q_counts == {0} and incoming.count('q') == 1
    if lifts:
        possible_images.add(t)
assert not possible_images

# With no possible transition, the only path has empty incidence maps.
# Its unique token fixes its place, hence also every path automorphism.
incident = {x for x in source_places for s, t in edges
            if t in possible_images and place_image[x] == s}
isolated = source_places - incident
print('isolated places in path colimit:', len(isolated))
assert len(isolated) == 1
# Definition 8 requires a surjective incidence map for the middle net.
assert incident != source_places
print('Theorem 20, p. 10; Definitions 15-16 and 18; Theorem 12')
print('OK')
