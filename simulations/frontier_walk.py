"""T99. Reversible one-head line. Archive inspection is a single measurement."""
from dataclasses import dataclass, replace
from itertools import product

import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.special import jv


@dataclass(frozen=True)
class Config:
    position: int
    state: object                 # outgoing state, or sender state on return
    opened: int = 0               # compressed representation of right flags
    archive: tuple = ()           # first record at -1
    payload: tuple | None = None  # (sender, next state, data) on return


def edges(s, sites, step):
    """Local edges AND inverses. Missing cells at either end are closed guards."""
    i = s.position
    d = 1 if s.payload is None else -1

    def active(j):
        return -len(s.archive) <= j <= s.opened

    # A move is licensed by its source. The inverse tests that same cell.
    if active(i) and abs(i + d) <= len(sites):
        yield replace(s, position=i + d)
    if active(i - d):
        yield replace(s, position=i - d)

    # A turn requires a closed outer neighbor, including on undo.
    if i > 0 and not active(i + 1):
        if d == 1 and not active(i):
            new, data = step(s.state, sites[i - 1])
            yield replace(s, opened=i, payload=(s.state, new, data))
        if d == -1 and active(i):
            new, data = step(s.state, sites[i - 1])
            if s.payload == (s.state, new, data):
                yield replace(s, opened=i - 1, payload=None)
    if i < 0 and not active(i - 1):
        if d == -1 and not active(i):
            yield Config(i, s.payload[1], s.opened, s.archive + (s.payload,))
        if d == 1 and active(i):
            last = s.archive[-1]
            if s.state == last[1]:
                yield Config(i, last[0], s.opened, s.archive[:-1], last)


def prefix_steps(n):
    """First history index with n written archive cells."""
    return 2*n*n + 3*n


def history(sites, start, step, *, to_wall=False):
    """Enumerate the path graph, not a sequence of classical observations.

    step(state, site) -> (next_state, data) is one fixed finite table.
    Entries must be hashable. Stop just after the final write unless to_wall.
    """
    n = len(sites)
    prev, s = None, Config(0, start)
    seen = set()
    end = prefix_steps(n) + 2*n
    for k in range(end + 1):
        assert s not in seen
        seen.add(s)
        yield s
        ways = list(edges(s, sites, step))
        if prev is not None:
            ways.remove(prev)
        if k == end:
            assert not ways
        else:
            assert len(ways) == 1
            if not to_wall and k == prefix_steps(n):
                return
            prev, s = s, ways[0]


def prefix_probability(n, t):
    """Single inspection of an infinite line, dimensionless t = J*time/hbar."""
    if n == 0:
        return 1.0
    if t == 0:
        return 0.0
    m = np.arange(1, prefix_steps(n) + 1)
    return 1.0 - np.sum((m * jv(m, 2*t) / t)**2)


def ask(q, site):
    return site[q], site[q]


def finite_probability(length, k, t):
    e, v = eigh_tridiagonal(2*np.ones(length), -np.ones(length-1))
    amplitude = v @ (v[0] * np.exp(-1j * t * e))
    return np.linalg.norm(amplitude[k:])**2


def checks():
    # Every two-answer tape through five rounds. Verify both ends, inverses,
    # and all intermediate records against a separate classical recursion.
    for sites in product(tuple(product(range(2), repeat=2)), repeat=5):
        q, expected = 0, ()
        for k, s in enumerate(history(sites, 0, ask, to_wall=True)):
            if k == prefix_steps(len(expected) + 1):
                b = sites[len(expected)][q]
                expected += ((q, b, b),)
                q = b
            assert s.archive == expected
        assert len(expected) == 5
    print("five rounds: all 1024 tables have the claimed local path and archive")
    # A and B have opposite first answers. The next site's two ports disagree.
    def last_answer(first):
        path = list(history([(first, 0), (0, 1)], 0, ask))
        return path[-1].archive[1][-1]
    assert last_answer(0) == 0 and last_answer(1) == 1

    for n in (1, 2, 5, 10, 100):
        k = prefix_steps(n)
        p = prefix_probability(n, 2*k)
        assert 7/8 <= p <= 1
        print(f"n={n:3} k={k:5} P(2k)={p:.9f}")
        if n <= 10:
            approx = finite_probability(6*k + 80, k, 2*k)
            assert abs(approx - p) < 1e-11
    # A genuine one-site apparatus has its wall only two steps past the write.
    length = len(list(history([(1, 0)], 0, ask, to_wall=True)))
    assert length == 8
    early, late = [finite_probability(length, 5, t) for t in (4.3, 11.5)]
    assert early > .92 and late < .057
    print(f"one-site wall: P(4.3)={early:.8f} P(11.5)={late:.8f}")


if __name__ == "__main__":
    checks()
