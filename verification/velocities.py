"""Exact finite checks for the Euler-cycle velocity argument in section 9."""
from itertools import combinations, permutations
from collections import Counter

tour = (0, 1, 2, 3, 0, 1, 3, 2)
edges = tuple(zip(tour, tour[1:] + tour[:1]))
pairs = Counter(tuple(sorted(e)) for e in edges)
assert Counter(tour) == Counter({i: 2 for i in range(4)})
assert set(pairs) == set(combinations(range(4), 2))
assert {e for e, count in pairs.items() if count == 2} == {(0, 1), (2, 3)}
assert all((pairs[tuple(sorted(e))] == 2) !=
           (pairs[tuple(sorted(edges[(i+1) % 8]))] == 2) for i, e in enumerate(edges))

# Assign the two occurrences of every width to its two physical vertices.
seen = Counter()
physical = []
for j in tour:
    physical.append(2*j + seen[j])
    seen[j] += 1
cycle_edges = {tuple(sorted(e)) for e in zip(physical, physical[1:] + physical[:1])}
# Coefficient of product of eight symmetric edge variables in det(A-H).
coefficient = 0
for perm in permutations(range(8)):
    if any(i == j for i, j in enumerate(perm)):
        continue
    es = [tuple(sorted((i, j))) for i, j in enumerate(perm)]
    if set(es) != cycle_edges or len(set(es)) != 8:
        continue
    parity = sum(perm[i] > perm[j] for i in range(8) for j in range(i+1, 8))
    coefficient += (-1)**(parity + 8)
assert coefficient == -2

sample_count = generic = resonant = 0
min_generic_after = 8
for widths in combinations(range(1, 13), 4):
    speeds = {widths[i]+widths[j] for i, j in edges}
    assert len(speeds) in (5, 6)
    sample_count += 1
    if len(speeds) == 5:
        resonant += 1
        assert widths[0]+widths[3] == widths[1]+widths[2]
        continue
    generic += 1
    for i in range(8):
        if tour[(i-1) % 8] == tour[(i+1) % 8]:
            continue  # zero N_2 shortcut
        reduced = tour[:i]+tour[i+1:]
        new = {widths[j]+widths[k] for j,k in zip(reduced,reduced[1:]+reduced[:1])}
        min_generic_after = min(min_generic_after, len(new))
        assert len(new) >= 5
print("Euler tour:", tour, "; pair multiplicities:", sorted(pairs.items()))
print("Eightfold symmetric determinant coefficient:", coefficient)
print("Exact integer width samples:", sample_count, "; generic:", generic, "; resonant:", resonant)
print("Minimum distinct speeds after one nonzero generic contraction:", min_generic_after)
