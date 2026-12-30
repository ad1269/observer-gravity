"""T09 multi-cell check by exact graph reachability. No matrix algebra calls."""
from itertools import combinations


def missing(costs, levels, x, ready):
    """Return labels that cannot be flipped from bit string x, level ready."""
    seen = {(x, ready)}
    todo = list(seen)
    unused = set(range(len(costs)))
    while todo:
        y, b = todo.pop()
        for i, w in enumerate(costs):
            new = b + (w if y & (1 << i) else -w)
            if new in levels:
                unused.discard(i)
                dest = (y ^ (1 << i), new)
                if dest not in seen:
                    seen.add(dest)
                    todo.append(dest)
    return unused


def ambiguity(costs, weights, levels, starts):
    worst = 0
    for x in range(1 << len(costs)):
        hidden = set.intersection(*(missing(costs, levels, x, b) for b in starts))
        worst = max(worst, 2 * sum(weights[i] for i in hidden))
    return worst


def check():
    costs = (1, 2, 4, 8)
    weights = (3, 7, 2, 5)
    # Exhaust the 256 candidate spectra containing 0 and any subset
    # of the eight signed costs. Negative levels can be shifted together.
    offsets = tuple(sorted(set(costs) | {-w for w in costs}))
    count = 0
    for s in range(1, 10):
        fixed = selectable = 2 * sum(weights)
        for subset in combinations(offsets, s - 1):
            spectrum = {0, *subset}
            fixed = min(fixed, ambiguity(costs, weights, spectrum, [0]))
            selectable = min(selectable, ambiguity(costs, weights, spectrum, spectrum))
            count += 1
        by_weight = sorted(weights, reverse=True)
        assert fixed == 2 * sum(by_weight[(s - 1) // 2:])
        assert selectable == 2 * sum(by_weight[s - 1:])
        print("levels", s, "best fixed", fixed, "best selectable", selectable)
    assert count == 256
    # Violating distinct subset sums. A triangle accommodates three
    # different transition energies, beating the selectable forest count.
    equal = (1, 1, 1, 1)
    assert ambiguity((1, 2, 3, 8), equal, {0, 1, 3}, (0, 1, 3)) == 2 < 4
    print("All 256 candidate spectra passed. The resonant triangle breaks the edge count.")


if __name__ == "__main__":
    check()
