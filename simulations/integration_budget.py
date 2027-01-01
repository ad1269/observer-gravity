"""T105. All directional cuts, reversible saturation and a local copy cycle.
No random sampling. The system calculations specialize to deterministic
permutations at their all-zero fixed point. See integration-budget.md.
"""
from collections import Counter
from fractions import Fraction
from itertools import product

IN, OUT, BOTH = 1, 2, 3


def blocks(n):
    """All unordered nonempty decompositions as bit masks, generated once."""
    if n == 0:
        yield ()
        return
    bit = 1 << (n-1)
    for parts in blocks(n-1):
        yield parts + (bit,)
        for i, b in enumerate(parts):
            yield parts[:i] + (b | bit,) + parts[i+1:]


def cuts(n):
    """For target j, row j lists the potential inputs noised by the partition."""
    for parts in blocks(n):
        if len(parts) < 2:
            continue
        for dirs in product((IN, OUT, BOTH), repeat=len(parts)):
            sever = sum(p for p, d in zip(parts, dirs) if d & OUT)
            rows = [0]*n
            for p, d in zip(parts, dirs):
                noise = (((1 << n)-1) if d & IN else sever) & ~p
                bits = p
                while bits:
                    j = bits.bit_length()-1
                    rows[j] = noise
                    bits ^= 1 << j
            yield tuple(rows)


def sat(n, x):
    last = (1 << n)-1
    return x if x in (0, last) else (x ^ last)


def brick(n):
    """Entry j names the previous site copied into j after two SWAP layers."""
    p = list(range(n))
    for offset in (0, 1):
        for j in range(offset, n-1, 2):
            p[j], p[j+1] = p[j+1], p[j]
    return p


def permute(p, x):
    return sum(((x >> j) & 1) << i for i, j in enumerate(p))


def local_losses(n, f):
    """Evaluate every replacement table at 0. Cause and effect likelihoods
    agree at this fixed point of a permutation. Losses here are integers."""
    assert sorted(map(f, range(1 << n))) == list(range(1 << n)) and f(0) == 0
    tables = []
    for i in range(n):
        out = {}
        for mask in range(1 << n):
            if mask >> i & 1:
                continue
            hits = sum(not (f(x) >> i & 1) for x in range(1 << n) if x & ~mask == 0)
            assert hits > 0 and hits & (hits-1) == 0
            out[mask] = mask.bit_count() - (hits.bit_length()-1)
        tables.append(out)
    return tables


def mip(n):
    p = brick(n)
    dense = local_losses(n, lambda x: sat(n, x))
    copy = local_losses(n, lambda x: permute(p, x))
    best = [None, None]
    seen = 0
    for mask in cuts(n):
        seen += 1
        m = sum(v.bit_count() for v in mask)
        for i, table in enumerate((dense, copy)):
            raw = sum(t[v] for t, v in zip(table, mask))
            assert 0 < raw <= m
            if i == 0:
                assert raw == m
            # Minimize raw/m. Among ties choose the largest raw value.
            if best[i] is None or raw*best[i][1] < m*best[i][0] or (
                    raw*best[i][1] == m*best[i][0] and raw > best[i][0]):
                best[i] = (raw, m)
    assert best[0] == (n*(n-1), n*(n-1))
    assert best[1][0] == 2
    return seen, best[0], best[1]


def copy_structure(p, state=0):
    """Only singletons are distinctions for a permutation of wires.
    A purview atom is (site, specified bit). Count all compatible overlaps."""
    n = len(p)
    inv = [p.index(i) for i in range(n)]
    assert sorted(inv) == list(range(n))
    atoms = Counter()
    self_sum = Fraction()
    for i in range(n):
        value = (state >> i) & 1
        cause, effect = (p[i], value), (inv[i], value)
        if cause == effect:
            self_sum += 1
        atoms.update({cause, effect})
    # Each atom occurs at most twice. Counting atoms treats the double
    # overlap of a four-cycle as one relation with a two-atom purview.
    assert max(atoms.values()) <= 2
    pair_sum = sum(Fraction(1, 2) for times in atoms.values() if times == 2)
    return n + self_sum + pair_sum


def run():
    for n in range(2, 8):
        assert all(sat(n, sat(n, x)) == x for x in range(1 << n))
        count, dense, copy = mip(n)
        print(f'n={n} directions={count} (loss,capacity) dense={dense} copy={copy}'
              f' copy structure at zero={copy_structure(brick(n))}')
    for n in range(2, 129):
        p = brick(n)
        assert max(abs(j-i) for i, j in enumerate(p)) <= 2
        orbit = {0}
        i = p[0]
        while i not in orbit:
            orbit.add(i)
            i = p[i]
        assert len(orbit) == n and i == 0
        assert copy_structure(p) == (4 if n == 2 else Fraction(3*n, 2))
    # Same eight-unit substrate and tick. Alternating pairs of zeros/ones
    # around the cycle make every cause/effect overlap incongruent.
    p = brick(8)
    i, state = 0, 0
    for j in range(8):
        state |= ((j // 2) % 2) << i
        i = p[i]
    assert copy_structure(p, state) == 8 and copy_structure(p) == 12
    print('copy n=8: structured Phi = 8 or 12 at same wiring and tick')


if __name__ == '__main__':
    run()
