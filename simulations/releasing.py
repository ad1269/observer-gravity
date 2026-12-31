"""T78. Full configuration graph from one B, no particle cutoff in reference runs."""
from itertools import product
from math import factorial, sqrt

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import expm_multiply

from recoil import probability
from sympy import Rational, sqrt as root

# All matrix entries are integers in 1/20 energy units.
SCALE, GAP, U, G = 20, 5, 5, 33
T = (15, 20, 25)
BASE = ((0, 0, 1), (1, 0, 1), (2, 0, 1))
RELEASE = BASE + ((0, 1, 0),)
SAME = BASE + ((0, 0, 0),)


def label(v):
    a, b, c, h = v
    return (a ^ b) & 1, (a ^ c) & 1, (a ^ b ^ c ^ h) & 1


def certificate(L):
    """Induced graph on [0,L]^3 times two levels. L=2,3 seed gluing."""
    adj = {v: set() for v in product(range(L+1), range(L+1), range(L+1), range(2))}
    for v in adj:
        for i, src, dst in RELEASE:
            if src != v[3]:
                continue
            w = tuple(v[j]+1-2*(i == j) for j in range(3)) + (dst,)
            if w in adj:
                adj[v].add(w)
                adj[w].add(v)
    unused = set(adj)
    singletons, doublets, large = set(), set(), {}
    while unused:
        todo = [unused.pop()]
        for v in todo:
            for w in adj[v]:
                if w in unused:
                    unused.remove(w)
                    todo.append(w)
        k = label(todo[0])
        assert all(label(v) == k for v in todo)
        if len(todo) == 1:
            singletons.add(todo[0])
        elif len(todo) == 2:
            doublets.add(frozenset(todo))
        else:
            assert k not in large
            large[k] = len(todo)
    assert len(large) == 8
    excited = {(0, b, c, 1) for b in range(L+1) for c in range(L+1) if b*c == 0}
    excited.add((L, L, L, 1))
    pair = frozenset(((1, 0, 0, 0), (0, 1, 1, 1)))

    def holes(vertices):
        return frozenset((L-a, L-b, L-c, 1-h) for a, b, c, h in vertices)

    assert singletons == excited | holes(excited)
    assert doublets == {pair, holes(pair)}
    print("count cube", L, "singletons, doublets, bulk sizes",
          len(singletons), len(doublets), sorted(large.values()))


def contact(carriers, x, h, menu):
    """Off-diagonal onsite transitions. Different species may share a site."""
    bit = 1 << x
    local = sum(1 << i for i, s in enumerate(carriers) if s & bit)
    for i, src, dst in menu:
        if local == (1 << i) and h == src:
            yield (tuple(s ^ bit for s in carriers), x, dst), G
        if local == (7 ^ (1 << i)) and h == dst:
            yield (tuple(s ^ bit for s in carriers), x, src), G


def hops(carriers, x, h, L):
    for step in (-1, 1):
        yield (carriers, (x+step) % L, h), -U
    for i, s in enumerate(carriers):
        for j in range(L):
            edge = (1 << j) | (1 << ((j+1) % L))
            if (s & edge).bit_count() == 1:
                t = carriers[:i] + (s ^ edge,) + carriers[i+1:]
                yield (t, x, h), -T[i]


def matrix(L, menu):
    # Initial B at 1, head at 0. Traverse every connected occupation state.
    states = [((0, 2, 0), 0, 0)]
    index = {states[0]: 0}
    row, col, data, number, side = [], [], [], [], []
    for j, state in enumerate(states):
        s, x, h = state
        counts = tuple(v.bit_count() for v in s)
        assert label(counts + (h,)) == label((0, 1, 0, 0))
        number.append(sum(counts))
        side.append(bool((s[0] ^ s[1] ^ s[2] ^ (h << x)) & (1 << (L-1))))
        onsite = SCALE + 2*U + GAP*h + sum(n*(SCALE+2*t) for n, t in zip(counts, T))
        row.append(j)
        col.append(j)
        data.append(onsite)
        for w, val in (*hops(*state, L), *contact(*state, menu)):
            if w not in index:
                index[w] = len(states)
                states.append(w)
            row.append(index[w])
            col.append(j)
            data.append(val)
    H = csr_matrix((np.asarray(data, dtype=np.int64), (row, col)))
    assert (H-H.T).nnz == 0
    return H, np.array(number), np.array(side)


def bound(m, t):
    k = (2*U + sqrt(2)*sum(T))/SCALE
    k1 = sqrt(2)*(T[1]+U)/SCALE
    return k1*k**(m-1)*(G/SCALE)**m*t**(2*m)/factorial(2*m)


def evolve(H, t):
    start = np.zeros(H.shape[0])
    start[0] = 1.
    out = expm_multiply((-1j*t/SCALE)*H, start)
    assert abs(np.vdot(out, out)-1) < 1e-10
    assert abs(np.vdot(out, H@out)-H[0, 0])/SCALE < 1e-9
    return out


def experiment(L):
    H, n, side = matrix(L, RELEASE)
    old, _, _ = matrix(L, BASE)
    alt, _, _ = matrix(L, SAME)
    assert (alt-old).nnz == 0
    assert (H[n <= 2][:, n <= 2]-old).nnz == 0
    # Four exact integer Hamiltonian actions. No floating-point cancellation.
    w = np.zeros(len(n), dtype=np.int64)
    w[0] = 1
    for _ in range(4):
        assert not np.any(w[n >= 3])
        w = H @ w
    leading = [t*T[2]*G**2 for t in (T[1], U) for _ in range(2)]
    assert sorted(w[(n >= 3) & (w != 0)]) == sorted(leading)
    print("L, dim, max N, coefficient of t^8", L, len(n), max(n),
          sum(v*v for v in leading)/(SCALE**8 * factorial(4)**2))
    expected = L*(2**(3*L-2)-(2**(L-1) if L % 2 == 0 else 0))
    assert len(n) == expected and max(n) >= 3*L-2
    for t in (0.5, 1.0):
        psi = evolve(H, t)
        leak = sum(abs(psi[n >= 3])**2)
        joint = sum(abs(psi[(n == 3) & side])**2)
        assert 0 < joint < leak < bound(2, t)**2
        print(" t, p(N>=3), p(N=3 and mark)", t, leak, joint)
        for m in (2, 4, 6):
            keep = n <= m
            diff = psi.copy()
            diff[keep] -= evolve(H[keep][:, keep], t)
            err = np.linalg.norm(diff)
            assert err <= bound(m, t)+1e-10
            print("  cutoff, state error, bound", m, err, bound(m, t))


if __name__ == '__main__':
    for size in (2, 3, 4, 5, 6):
        certificate(size)
    for size in (3, 4, 5):
        experiment(size)
    sine, cosine = root(11)/6, Rational(5, 6)
    assert sine**2+cosine**2 == 1
    B, C = 1+2*(1-cosine), 1+Rational(5, 2)*(1-cosine)
    assert B+C+Rational(5, 4) == 4
    assert (2*B-Rational(5, 2)*C)*sine == -7*root(11)/48
    p = probability(4, .75, 1., 1.25, .25)
    print("A incident, free infinite line, P=0, E=4, conversion", p)
    assert 0 < p < .5
