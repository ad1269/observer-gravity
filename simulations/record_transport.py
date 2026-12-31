"""T85. Exact tests of address transport, residual phases and qubit pooling."""
from itertools import permutations, product
from fractions import Fraction

import numpy as np
import sympy as sp

from reference_cone import read
from releasing import contact, hops, RELEASE, SCALE, GAP, U, T
from scipy.sparse import csr_matrix


def tag():
    # Arguments use address 0 and tag state A/Tr A. Include a failure flag.
    I = sp.eye(2)
    V = sp.Matrix([[3, -4], [4, 3]]) / 5
    A = sp.Matrix([[3, 1], [1, 2]])
    B = sp.diag(2, 1)
    step = sp.eye(3)[:, [1, 2, 0]]
    rho = sp.kronecker_product(sp.diag(1, 0, 0), A/sp.trace(A))
    readings = []
    for address in (sp.eye(3), step):
        U = sp.kronecker_product(address, V)
        out = U*rho*U.T
        addr0 = sp.trace(out[:2, :2])
        reduced = sum((out[i:i+2, i:i+2] for i in range(0, 6, 2)), sp.zeros(2))
        success = sp.trace(B.inv()*reduced)
        readings.append((read(B, reduced), success, 1-success, addr0))
    print("ratio, success, failure, stayed", readings)
    assert readings[0][:3] == readings[1][:3]
    assert [r[-1] for r in readings] == [1, 0]


def ring(L):
    # Unnamed bit addresses. Infer three colored cycles, then test the triples.
    perm = np.random.default_rng(817+L).permutation(3*L).tolist()
    pairs, triples = {}, set()
    for j in range(3*L):
        s = tuple(1 << (j % L) if i == j//L else 0 for i in range(3))
        for x, h in product(range(L), range(2)):
            for (t, _, _), val in (*hops(s, x, h, L), *contact(s, x, h, RELEASE)):
                change = frozenset(perm[i*L+y] for i, y in product(range(3), range(L))
                                   if (s[i]^t[i]) & (1 << y))
                if len(change) == 2:
                    pairs.setdefault(val**2, set()).add(change)
                elif change:
                    assert len(change) == 3
                    triples.add(change)
    assert len(pairs) == 3 and len(triples) == L
    actions = []
    for edges in pairs.values():
        sites = sorted(set.union(*(set(e) for e in edges)))
        ordered = [sites[0]]
        while len(ordered) < len(sites):
            ordered.append(min(v for edge in edges if ordered[-1] in edge
                               for v in edge if v not in ordered))
        assert len(ordered) == len(edges) == L
        assert frozenset((ordered[-1], ordered[0])) in edges
        actions.append([dict(zip(ordered, (ordered[(b+d*k) % L] for k in range(L))))
                        for b, d in product(range(L), [-1, 1])])
    allowed = []
    for a, b, c in product(*actions):
        move = a | b | c
        if all(frozenset(move[x] for x in edge) in triples for edge in triples):
            allowed.append(tuple(move[x] for x in perm))
    expected = {tuple(perm[i*L+(b+d*k) % L] for i, k in product(range(3), range(L)))
                for b, d in product(range(L), [-1, 1])}
    assert len(allowed) == 2*L and set(allowed) == expected
    print("L, candidates before and after reactions", L, (2*L)**3, len(allowed))


def quotient(L):
    # Count graph with reversible reaction edges of weight zero.
    vertices = list(product(range(L+1), range(L+1), range(L+1), range(2)))
    adj = {v: set() for v in vertices}
    for v in vertices:
        for i, src, dst in RELEASE:
            w = tuple(v[j]+1-2*(i == j) for j in range(3)) + (dst,)
            if src == v[3] and w in adj:
                adj[v].add(w)
                adj[w].add(v)
    comp = {}
    for v in vertices:
        if v not in comp:
            todo = [v]
            comp[v] = v
            for w in todo:
                for u in adj[w]:
                    if u not in comp:
                        comp[u] = v
                        todo.append(u)
    assert len(set(comp.values())) == 4*L+14
    edges = {v:set() for v in comp.values()}
    for v in vertices:
        if all(0 < c < L for c in v[:3]):
            assert len(adj[v]) >= 2
        for i in range(3):
            for w in adj[v]:
                assert (w[i]+w[3]-v[i]-v[3]) % 2 == 0
            if v[i] < L:
                w = v[:i]+(v[i]+1,)+v[i+1:]
                edges[comp[v]].add(comp[w])
                edges[comp[w]].add(comp[v])
                for j in range(3):
                    assert (w[j]+w[3]-v[j]-v[3]) % 2 == (j == i)
    root = comp[1, 1, 1, 0]
    steps, todo = {root: 0}, [root]
    for v in todo:
        for w in edges[v]:
            if w not in steps:
                steps[w] = steps[v]+1
                todo.append(w)
    assert len(steps) == len(edges) and max(steps.values()) <= 6
    print("L, phase vertices, maximum scalar graph distance from root",
          L, len(edges), max(steps.values()))


def microscopic(L=3):
    # All count components, both head levels, no truncation.
    states = [(s, x, h) for s in product(range(2**L), repeat=3)
              for x, h in product(range(L), range(2))]
    index = {v: j for j, v in enumerate(states)}

    def shift(a):
        return ((a << 1) % (1 << L)) | (a >> (L-1))

    perm, row, col, val = [], [], [], []
    phase = []
    for j, (s, x, h) in enumerate(states):
        phase.append([(a.bit_count()+h) % 2 for a in s])
        perm.append(index[tuple(map(shift, s)), (x+1) % L, h])
        row.append(j)
        col.append(j)
        val.append(SCALE+2*U+GAP*h+sum(a.bit_count()*(SCALE+2*t) for a, t in zip(s, T)))
        for target, amp in (*hops(s, x, h, L), *contact(s, x, h, RELEASE)):
            row.append(index[target])
            col.append(j)
            val.append(amp)
    H = csr_matrix((val, (row, col)))
    assert (H-H.T).nnz == (H-H[perm, :][:, perm]).nnz == 0
    phase = np.array(phase)
    assert np.array_equal(phase[row], phase[col])
    assert np.array_equal(phase[perm], phase)
    coordinates = np.eye(3, dtype=int)
    for i in range(3):
        def flip(state, bit):
            s, x, h = state
            return index[s[:i]+(s[i] ^ (1 << bit),)+s[i+1:], x, h]
        for j, v in enumerate(states):
            k = flip(v, 0)
            assert perm[k] == flip(states[perm[j]], 1)
            assert np.array_equal(phase[j] ^ phase[k], coordinates[i])
    print("full matrix dimension, entries, exact shift and phase checks", len(states), H.nnz)


def dimension(order, L=3):
    # After carrier hopping, arbitrary head matrices indexed by counts.
    # Exact sparse elimination of linear commutation equations over Q.
    levels = list(product(range(L), range(2)))
    counts = list(product(range(L+1), repeat=3))
    size = len(levels)
    pivots = {}

    def var(n, i, j):
        return (n*size+i)*size+j

    def impose(terms):
        row = {}
        for k, val in terms:
            row[k] = row.get(k, 0)+Fraction(val)
        while row:
            k = min(row)
            v = row.pop(k)
            if not v:
                continue
            if k not in pivots:
                pivots[k] = {j: u/v for j, u in row.items() if u}
                return
            for j, u in pivots[k].items():
                row[j] = row.get(j, 0)-v*u

    for n, triple in enumerate(counts):
        for i in range(3):
            end = tuple(v+1-2*(i == j) for j, v in enumerate(triple))
            if end not in counts:
                continue
            m = counts.index(end)
            for x in range(L):
                # C maps head index b to a when carrier i splits.
                image = {2*x+b: 2*x+a for j, b, a in RELEASE if j == i}
                inverse = {a:b for b, a in image.items()}
                for u,v,fwd,bwd in ((m,n,image,inverse),(n,m,inverse,image)):
                    for r, c in product(range(size), repeat=2):
                        terms = []
                        if c in fwd:
                            terms.append((var(u, r, fwd[c]), 1))
                        if r in bwd:
                            terms.append((var(v, bwd[r], c), -1))
                        impose(terms)
    def free(i):
        x, h = levels[i]
        yield i, h*GAP
        for d in (1, -1):
            yield 2*((x+d) % L)+h, -U
    for n in range(len(counts)):
        for r, c in product(range(size), repeat=2):
            impose([(var(n, r, j), u) for j, u in free(c)]
                   + [(var(n, i, c), -u) for i, u in free(r)])
    def nullity():
        return len(counts)*size**2-len(pivots)
    dims = [nullity()]
    for i in order:
        for n, triple in enumerate(counts):
            if triple[i] == L:
                continue
            m = counts.index(triple[:i]+(triple[i]+1,)+triple[i+1:])
            for r, c in product(range(size), repeat=2):
                impose([(var(n, r, c), 1), (var(m, r, c), -1)])
        dims.append(nullity())
    print("commutant dimensions for 0 through 3 calibrated flips", order, dims)
    assert dims == [90, 4 if order[0]==0 else 14, 2, 1]


def torus():
    gray = [(0, 0), (0, 1), (1, 1), (1, 0)]
    sites = list(product(range(4), repeat=2))

    def twist(v):
        a, b = gray[v[0]]
        c, d = gray[v[1]]
        return gray.index((a, c)), gray.index((b, d))

    def step(v):
        x, y = twist(v)
        return twist(((x+1) % 4, y))

    def delta(v, w):
        return tuple((a-b) % 4 for a, b in zip(v, w))

    unit = {(1, 0), (0, 1), (3, 0), (0, 3)}
    offsets = {delta(step(v), v) for v in sites}
    assert offsets == unit and all(step(step(step(step(v)))) == v for v in sites)
    for v, w in permutations(sites, 2):
        assert (delta(v, w) in unit) == (delta(step(v), step(w)) in unit)
    print("offsets of one order-four symmetry", sorted(offsets))


def pool():
    # K = coin-controlled swap with coin in |+>, output bank 1, rest discarded.
    K = sp.zeros(8, 4)
    for i, j in product(range(2), repeat=2):
        K[4*i+j, 2*i+j] = K[4*j+2+i, 2*i+j] = sp.sqrt(2)/2
    assert K.T*K == sp.eye(4)
    vectors = [K[r::4, :].reshape(8, 1) for r in range(4)]
    assert sp.Matrix.hstack(*vectors).rank() == 4
    basis = sp.eye(4)
    bells = [(basis[:, i]+s*basis[:, 3-i])/sp.sqrt(2)
             for i, s in product((0, 1), (1, -1))]
    for b in bells:
        v = (K*b).reshape(2, 4)
        assert v*v.T == sp.eye(2)/2
    rho = sp.eye(4)/6+bells[-1]*bells[-1].T/3
    y = K*rho*K.T
    assert y[:4, :4]+y[4:, 4:] == sp.eye(4)/4
    print("pooling Kraus rank 4, four identical outputs, discarded entropy 2 bits")


if __name__ == '__main__':
    tag()
    for length in (3, 4, 5, 8, 16):
        ring(length)
        quotient(length)
    microscopic()
    for order in permutations(range(3)):
        dimension(order)
    torus()
    pool()
