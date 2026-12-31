"""T86. Exact finite exchange comparisons with no shared channel phases.

Entries are doubled Gaussian integers. All complex arithmetic below involves
only small exactly representable integers. Probabilities use rational arithmetic.
"""
from collections import defaultdict
from fractions import Fraction
from itertools import product


def cycle(k, phase):
    """Twice the unitary. A + mode stays, a - mode advances one group."""
    assert k >= 2 and phase in (1, -1, 1j, -1j)
    n = 2*k
    u = [[0]*n for _ in range(n)]
    for j in range(k):
        for a, b in product(range(2), repeat=2):
            u[2*j+a][2*j+b] = phase if j == 0 else 1
            u[2*((j+1) % k)+a][2*j+b] = (-1)**(a+b)
    for a, b in product(range(n), repeat=2):
        assert sum(u[a][j]*u[b][j].conjugate() for j in range(n)) == 4*(a == b)
    return u


def balanced_equal(u, v, r):
    """Check every nonzero r-copy path ratio in each occupation block."""
    assert all(abs(x) == abs(y) for row, other in zip(u, v) for x, y in zip(row, other))
    edges = [(i, j, x.conjugate()*v[i][j])
             for i, row in enumerate(u) for j, x in enumerate(row) if x]
    ratios = {}
    for path in product(edges, repeat=r):
        out, inp, phases = zip(*path)
        key = tuple(sorted(out)), tuple(sorted(inp))
        z = 1
        for val in phases:
            z *= val
        if ratios.setdefault(key, z) != z:
            return False
    return True


def distribution(u, k):
    """Coherent orbit of k input orders. Keep every ordered output."""
    edges = [[(a, row[i]) for a, row in enumerate(u) if row[i]] for i in range(2*k)]
    amp = defaultdict(complex)
    for shift in range(k):
        cols = (edges[2*((j+shift) % k)] for j in range(k))
        for path in product(*cols):
            out, factors = zip(*path)
            z = 1
            for val in factors:
                z *= val
            amp[out] += z
    weights = {out: int(z.real**2+z.imag**2) for out, z in amp.items()}
    assert sum(weights.values()) == k*4**k
    return weights


def two_arm(u, k, phase):
    """Fixed ordered outputs and a superposition of two input permutations."""
    a = b = 1
    for j in range(k):
        a *= u[2*j][2*j]
        b *= u[2*j][2*((j-1) % k)]
    z = a + phase*b
    return Fraction(int(z.real**2+z.imag**2), 2*4**k)


def check(k):
    a, b, c = [cycle(k, p) for p in (1, -1, 1j)]
    for r in range(1, k):
        assert balanced_equal(a, b, r)
    if k <= 3:
        assert not balanced_equal(a, b, k)
    # The calibrated quarter turn distinguishes a phase from its conjugate.
    assert two_arm(a, k, 1) == two_arm(c, k, 1j) == Fraction(2, 4**k)
    assert two_arm(b, k, 1) == two_arm(c, k, -1j) == 0
    x, y = distribution(a, k), distribution(b, k)
    denom = k*4**k
    assert x.keys() == y.keys()
    success = 0
    for out in x:
        if len({i//2 for i in out}) == k:
            assert (x[out] if sum(out) % 2 else y[out]) == 0
            success += x[out]
        else:
            assert x[out] == y[out]
    tv = Fraction(sum(abs(x[o]-y[o]) for o in x), 2*denom)
    assert tv == Fraction(success, denom) == Fraction(2, 2**k)
    print(f'k={k}, invisible through {k-1} copies, TV={tv}, '
          f'equal-prior success={(1+tv)/2}')


if __name__ == '__main__':
    for size in (2, 3, 4):
        check(size)
