"""T102. Which metric distinctions can a finite contact reader transfer?"""
from collections import Counter
from itertools import permutations, product
from dataclasses import replace

from frontier_walk import history, prefix_steps, prefix_probability
from self_model import Belief, Rig, TRAIN
from causal_pair import states, system_phi

ORDER = tuple(permutations(range(3)))
PATHS = tuple(tuple(k for i, j in zip(p, q) for k in (i, j+3))
              for p, q in product(ORDER, repeat=2))
INK = (0, 0, 1, 0, 1, 2, 1, 2, 1)


def index(i, j):
    return 3*min(i, j) + max(i, j)-3


def edges(p):
    return tuple(index(i, j) for i, j in zip(p, p[1:]))


def metric(p):
    return tuple(abs(p.index(i)-p.index(j)) for i in range(6) for j in range(i))


def pigments(i, j):
    v = INK[index(i, j)]
    return int(v == 1), int(v == 2)


def signal(p):
    return tuple(pigments(i, j) for i, j in zip(p, p[1:]))


# Fixed controller ROM, constructed once before choosing a hidden test path.
# Only the earned word, never the path labels, reaches this decoder.
DECODER = {signal(p): metric(p) for p in PATHS}


def scan_step(rig, fault=False):
    def step(s, site):
        if site[0] == 'build' and fault:
            s = replace(s, shift=s.shift % 4 + 1)
        if site[0] == 'link':
            observed = rig.sense(s, pigments(*site[1:]))
            word = s.word + (observed,)
            return replace(s, word=word), observed
        if site[0] == 'decode':
            return s, DECODER.get(s.word)
        return rig.step(s, site)
    return step


def scan(p, fault=False):
    # link holds a *view* of the two adjacent labels at the guarded turn.
    # No access to either raw label by the controller. Last vertex hosts decode.
    sites = TRAIN + (('build', 3, 2),) + tuple(
        ('link', i, j) for i, j in zip(p, p[1:])) + (('decode',),)
    return list(history(sites, Belief(), scan_step(Rig(2, 1, 3, 4), fault)))[-1]


def routed_word(p, swap, switched_tap, calibrated=True):
    """Two synchronous buffer readings per scanned edge, prior to archiving.
    Returns only the tapped wires. The pair itself is not an allowed output.
    This tests a specified register map, not the microscopic walk's IIT score.
    """
    gate = {z: z[::-1] if swap else z for z in states}
    out = []
    for x, y in signal(p):
        loaded = (x, y if calibrated else x)
        out.append((loaded[0], gate[loaded][int(switched_tap)]))
    return tuple(out)


def buffer_tests():
    for swap in (False, True):
        gate = {z: z[::-1] if swap else z for z in states}
        assert {system_phi(gate, z)[1] for z in states} == {2 if swap else 0}
        for tap in (False, True):
            for calibrated in (False, True):
                words = {routed_word(p, swap, tap, calibrated) for p in PATHS}
                assert len(words) == (36 if calibrated and swap != tap else 23)
    print('fixed tap, switched tap after calibration: HOLD 23/36, SWAP 36/23')


def checks():
    buffer_tests()
    assert len(set(map(metric, PATHS))) == len(DECODER) == 36
    project = Counter(tuple(x for x, y in signal(p)) for p in PATHS)
    assert Counter(project.values()) == {1: 16, 2: 2, 3: 4, 4: 1}
    all_edges = [edges(p) for p in PATHS]
    counts = [len({tuple(mask >> e & 1 for e in row) for row in all_edges})
              for mask in range(512)]
    assert max(counts) == len(project) == 23
    for p in PATHS:
        # Fix the first vertex color, not its identity. Every edge crosses.
        assert all((v < 3) == (i % 2 == 0) for i, v in enumerate(p))
        assert scan(p).archive[-1][2] == metric(p)
    # No leakage in the entire archive on a misaligned reader.
    assert len({scan(p, True).archive for p in PATHS}) == 23
    print('fixed binary maximum', max(counts), 'of 36, over 512 tables')
    print('three symbols, full reconstruction of 36 metrics at write 21',
          prefix_steps(21), prefix_probability(21, 2*prefix_steps(21)))
    for word in project:
        family = [p for p in PATHS if tuple(x for x, y in signal(p)) == word]
        if len(family) == 4:
            print('four-way collision', word, family)


if __name__ == '__main__':
    checks()
