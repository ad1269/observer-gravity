"""T18–19. Exact cut certificates and dense coherent transfer on a bipyramid."""
from fractions import Fraction as F
from math import acos, asin, pi, sqrt

import numpy as np
from scipy.linalg import expm
from scipy.sparse.csgraph import shortest_path
import sympy as sy

A, B = 0, 1
RIM = range(2, 8)
I, X, Y, Z = sy.eye(2), sy.Matrix([[0, 1], [1, 0]]), sy.Matrix([[0, -sy.I], [sy.I, 0]]), sy.diag(1, -1)
kron = sy.kronecker_product
U = [kron(X, I), kron(Z, I), kron(I, sy.I * X), kron(I, sy.I * Y), sy.eye(4), sy.eye(4)]
J = kron(I, sy.I * Y)
TOL = 4e-12


def exact_symmetry():
    # Intersect with vertex projectors and identity spokes first. Then all
    # eight blocks are the same matrix, which must commute with each U.
    assert J * J.conjugate() == -sy.eye(4)
    for u in U:
        assert u.H * u == sy.eye(4) and J * u.conjugate() == u * J
    comm = sy.Matrix.vstack(*(kron(sy.eye(4), u) - kron(u.T, sy.eye(4)) for u in U))
    assert comm.rank() == 15
    a, b, c, d = sy.symbols("a b c d", real=True)
    z, w = a + sy.I * b, c + sy.I * d
    m = sy.Matrix([[z, w], [-sy.conjugate(w), sy.conjugate(z)]])
    assert sy.I * Y * m.conjugate() == m * (sy.I * Y)
    assert (m.H * m).expand() == (a*a + b*b + c*c + d*d) * I
    print("One doublet: scalar Gram. Two doublets: internal commutant dimension 1.")


def blocks(n):
    # Matrices in units pi/2. (u,v,M) means matrix M maps u to v.
    axial = kron(I + sy.Rational(n, 7) * Z, I) / 6
    assert J * axial.conjugate() == axial * J
    yield A, B, axial
    for i in RIM:
        for pole in (A, B):
            yield pole, i, sy.eye(4) / 5
        yield i, 2 + (i-1) % 6, U[i-2] / 4


def cut_charge(f, u, v, m):
    """Integral of the crossing norm in pi/2 units, exact for monomial m."""
    assert all(sum(z != 0 for z in row) == 1 for row in m.tolist() + m.T.tolist())
    heights = sorted(set(f[u] + f[v]))
    result = F(0)
    for lo, hi in zip(heights, heights[1:]):
        norms = [F(abs(m[j, i])) for i in range(4) for j in range(4)
                 if (f[u][i] <= lo) != (f[v][j] <= lo)]
        result += (hi - lo) * max(norms, default=F(0))
    return result


def potential(src, dst, mode, h):
    if {src, dst} == {A, B}:
        # Give the other orbital the top value throughout.
        return [[(0 if u == src else h if u == dst else h/2) if j//2 == mode else h
                 for j in range(4)] for u in range(8)]
    # Collapse the axial edge. Rim distance through either pole costs 10.
    def cost(u):
        if src < 2 or u < 2:
            return 0 if src < 2 and u < 2 else 5
        return min(10, 4 * abs(src-u), 4 * (6-abs(src-u)))
    return [[F(cost(u))] * 4 for u in range(8)]


def pulse(u, v, m):
    out = np.zeros((32, 32), complex)
    out[4*v:4*v+4, 4*u:4*u+4] = (pi/2) * np.array(m, complex)
    return out + out.T.conj()


def test(n, mode):
    h = F(42, 7 + (1 - 2*mode) * n)
    edges = list(blocks(n))
    adj = np.zeros((8, 8))
    generators = {}
    for u, v, m in edges:
        adj[u, v] = adj[v, u] = float(h if u == A and v == B else 5 if u < 2 else 4)
        generators[u, v] = generators[v, u] = pulse(u, v, m)
    dist, prev = shortest_path(adj, directed=False, return_predecessors=True)
    # Use exact rational potentials for both directions of every pair.
    for src in range(8):
        for dst in range(8):
            if src == dst:
                continue
            f = potential(src, dst, mode, h)
            assert f[src][2*mode] == 0
            assert all(z == F(dist[src, dst]) for z in f[dst])
            for u, v, m in edges:
                assert cut_charge(f, u, v, m) <= 1
            chain = [dst]
            while chain[-1] != src:
                chain.append(int(prev[src, chain[-1]]))
            # Two input spin columns. The two message rails are identical copies.
            state = np.eye(32, dtype=complex)[:, 4*src+2*mode:4*src+2*mode+2]
            for v, u in reversed(list(zip(chain, chain[1:]))):
                state = expm(-1j * adj[u, v] * generators[u, v]) @ state
            final = state[4*dst:4*dst+4]
            assert np.linalg.norm(final.conj().T @ final - np.eye(2)) < TOL
    # Nonzero error: success for equal-prior rail guessing is (1+p)/2.
    for p in (0.5, 0.98, 1.0):
        for u, v, _ in edges:
            t = adj[u, v] * (2 / pi) * asin(sqrt(p))
            col = expm(-1j * t * generators[u, v])[:, 4*u+2*mode]
            assert abs(np.linalg.norm(col[4*v:4*v+4])**2 - p) < TOL
    cs = (68 - h*h) / (100 - h*h)
    assert 2 * cs - 1 == (36 - h*h) / (100 - h*h)
    defect = 2*pi - 6*acos(float(cs))
    assert (abs(defect) < TOL if n == 0 else (1-2*mode) * defect > 0)
    print(f"load={n} orbital={'+-'[mode]} h={h} cos={cs} deficit={defect:+.9f} rad")
    return dist


def controls():
    loaded = list(blocks(1))
    # Independent per-edge budgets, all 12 spokes simultaneously, no rim or axis.
    spokes = sum(pulse(u, v, m) for u, v, m in loaded if u < 2 and v >= 2)
    assert np.linalg.norm(spokes, 2) < 2
    out = expm(-1j * (5/sqrt(3)) * spokes)[4:8, :4]
    assert np.linalg.norm(out + np.eye(4)) < TOL
    # Coherent full source + one rail, on a direct axial run with the free
    # energies included. Both source sectors have the same hopping control.
    offset = np.kron(np.diag([0., 1.]), np.eye(32)) + 2*np.eye(64)
    drive = np.zeros((64, 64), complex)
    for n in (0, 1):
        drive[32*n:32*n+32, 32*n:32*n+32] = pulse(*next(blocks(n)))
    assert np.linalg.norm(offset @ drive - drive @ offset) < TOL
    for n in (0, 1):
        for mode in (0, 1):
            h = 42/(7 + (1 - 2*mode)*n)
            initial = np.eye(64)[:, 32*n+2*mode]
            assert abs(np.linalg.norm(drive @ initial) - pi/(2*h)) < TOL
            for tau in (0., 0.31*h, h):
                state = expm(-1j * tau * (offset + drive)) @ initial
                assert abs(state.conj() @ drive @ state) < TOL
                assert abs(state.conj() @ offset @ state - (2+n)) < TOL
                assert abs(abs(state[32*n+4+2*mode])**2 - np.sin(pi*tau/(2*h))**2) < TOL
    print(f"Independent spokes time={5/sqrt(3):.9f}. Direct contact energy checks passed.")


if __name__ == "__main__":
    exact_symmetry()
    before = [test(0, m) for m in (0, 1)]
    after = [test(1, m) for m in (0, 1)]
    assert np.array_equal(*before)
    assert np.array_equal(np.argwhere(after[0] != after[1]), [[A, B], [B, A]])
    controls()
