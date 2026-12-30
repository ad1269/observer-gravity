"""O01 / T11–12. Integer Ising commutants and finite battery interferometry.

Run with python check.py ising_echo. Exact ranks use the open 2×2×2 cube.
Numerical paths use a four-site chain. The twelve-site torus certificate
uses a product factorization, avoiding a 4096 × 4096 dense matrix.
"""
from itertools import combinations, product
from functools import reduce

import numpy as np
import sympy as sp

I = np.eye(2, dtype=np.int64)
Z = np.diag([1, -1])
X = np.array([[0, 1], [1, 0]])
# 5 times the real orthogonal dimer rotation. Pair order 00,01,10,11.
R = np.array([[5, 0, 0, 0], [0, 3, -4, 0],
              [0, 4, 3, 0], [0, 0, 0, 5]], dtype=np.int64)
TOL = 3e-12


def near(a, b):
    np.testing.assert_allclose(a, b, rtol=0, atol=TOL)


def labels(n):
    return 1 - 2 * ((np.arange(2**n)[:, None] >> np.arange(n-1, -1, -1)) & 1)


def patch_dimension(H, n, patch):
    """Upper bound from the exterior coefficients, no assumed interaction list.

    Reshape H into environment-indexed matrices. A conserving contact on
    patch + arbitrary apparatus must commute with every off-diagonal block
    and every difference of two diagonal blocks. Exact rational nullity.
    """
    order = patch + tuple(i for i in range(n) if i not in patch)
    axes = order + tuple(i+n for i in order)
    d = 2**len(patch)
    m = 2**n // d
    blocks = H.reshape((2,)*(2*n)).transpose(axes).reshape(d, m, d, m)
    blocks = blocks.transpose(1, 3, 0, 2).copy()
    idx = np.arange(m)
    blocks[idx, idx] -= blocks[0, 0].copy()
    matrices = np.unique(blocks.reshape(m*m, -1), axis=0)
    # Restrict only to linearly independent constraints. Identity
    # components in the blocks disappear from the commutator automatically.
    pivots = sp.Matrix(matrices.T.tolist()).rref()[1]
    rows = []
    eye = np.eye(d, dtype=np.int64)
    for j in pivots:
        a = matrices[j].reshape(d, d)
        rows.extend((np.kron(a, eye) - np.kron(eye, a.T)).tolist())
    return d*d - sp.Matrix(rows).rank()


def cube():
    n = 8
    x = labels(n)
    edges = [(i, j) for i, j in combinations(range(n), 2)
             if (i ^ j).bit_count() == 1]
    e = -sum(x[:, i]*x[:, j] for i, j in edges)
    m = x.sum(axis=1)
    assert len(edges) == 12 and (e.min(), e.max()) == (-12, 12)
    # Scaled by 5^4. Largest intermediate absolute sum below 256*12*625^2.
    u = reduce(np.kron, [R]*4)
    assert np.array_equal(u.T @ u, 5**8*np.eye(256, dtype=int))
    assert np.array_equal(u*m, m[:, None]*u)
    rotated = (u*e) @ u.T
    pairs = set()
    for i in range(n):
        assert patch_dimension(np.diag(e), n, (i,)) == 2
        assert patch_dimension(rotated, n, (i,)) == 1
    for p in combinations(range(n), 2):
        dim = patch_dimension(rotated, n, p)
        assert dim in (1, 4)
        if dim == 4:
            pairs.add(p)
    assert pairs == {(0, 1), (2, 3), (4, 5), (6, 7)}
    # Every true pair also attains the upper bound via the two dressed
    # diagonal observables and their product. Check spanning labels.
    for i, j in pairs:
        mono = np.stack([np.ones(256, dtype=int), x[:, i], x[:, j], x[:, i]*x[:, j]])
        assert np.array_equal(mono @ mono.T, 256*np.eye(4, dtype=int))
    print("Cube exact: singleton dimensions 2 -> 1; matched pairs", sorted(pairs),
          "other 24 pairs scalar; hidden width 24 at J=1, zero field.")


def transfer(e, i, levels):
    """Permutation exchanging a single bit with signed battery energy.

    Unmatched columns are fixed. The inverse jump is the negative of
    the forward jump, so each matched edge really is a transposition.
    """
    d = len(e)
    l = len(levels)
    target = np.arange(d) ^ (d >> (i+1))
    out = np.arange(d*l)
    for x, y in enumerate(target):
        for k, b in enumerate(levels):
            new = b + int(e[x]-e[y])
            if new in levels:
                out[l*x+k] = l*y + levels.index(new)
    assert np.array_equal(out[out], np.arange(d*l))
    total = (e[:, None] + np.array(levels)).ravel()
    assert np.array_equal(total[out], total)
    return np.eye(d*l)[:, out], target


def chain():
    """A control synthesis uses E. The decoder below sees only readouts."""
    x = labels(4)
    J = np.array([[0, 1, 0, 0], [1, 0, -2, 0],
                  [0, -2, 0, 3], [0, 0, 3, 0]])
    fields = np.array([1, 0, 1, -1])
    e = -(x @ J*x).sum(axis=1)//2 - x @ fields
    levels = list(range(0, 25, 2))
    b = 12
    l = len(levels)
    u = np.kron(R, R)/25
    H = (u*e) @ u.T
    ready = np.kron(np.eye(16), np.eye(l)[:, [levels.index(b)]])
    W = np.kron(u, np.eye(l))
    full = np.kron(H, np.eye(l)) + np.kron(np.eye(16), np.diag(levels))
    loss = np.kron(np.eye(16), np.diag(b-np.array(levels)))
    time = 0.317
    propagator = np.eye(16)
    recovered = np.zeros((4, 4))
    h = np.zeros(4)
    words = [np.eye(l*16)]
    for i in range(4):
        perm, target = transfer(e, i, levels)
        gate = W @ perm @ W.T
        words.append(gate)
        near(gate.T @ gate, np.eye(16*l))
        near(full @ gate, gate @ full)
        # Actual conditional expectation on the outgoing battery.
        out = gate @ ready
        jump = out.T @ loss @ out
        measured = u.T @ jump @ u
        delta = np.diag(measured)
        near(measured, np.diag(e[target]-e))
        h[i] = np.mean(delta*x[:, i])/2
        recovered[i] = (delta*x[:, i]) @ x/32
        # Exact reset as an intertwiner, not only matched means.
        echo = gate.T @ (np.exp(1j*time*np.diag(loss)/4)[:, None]*out)
        near(echo, ready @ (ready.T @ echo))
        propagator = propagator @ (ready.T @ echo)
        flip = u[:, target] @ u.T
        evolution = (u*np.exp(-1j*e*time/4)) @ u.T
        near(flip @ (ready.T @ echo), evolution.conj().T @ flip @ evolution)
    near(recovered, J)
    near(h, fields)
    propagator = propagator @ ((u*np.exp(0.5j*time*(x@h))) @ u.T)
    near(propagator, (u*np.exp(-1j*time*e)) @ u.T)

    # Off-diagonal histories, ordered unitary products and common waits.
    mark = np.kron((u*x[:, 0]) @ u.T, np.eye(l))
    words.extend([mark @ words[1], words[1] @ mark])
    # The sign relation holds on ready inputs. At unmatched endpoints
    # the transfer is identity, disproving global anticommutation.
    near(words[-1] @ ready, -words[-2] @ ready)
    assert np.max(np.abs(words[-1] + words[-2])) > 1
    hist = np.hstack([word @ ready for word in words])
    gram = hist.T @ hist
    near(gram, gram.T)
    assert np.linalg.eigvalsh(gram).min() >= -TOL
    drift = W @ np.diag(np.exp(-1j*time*(e[:, None]+levels).ravel())) @ W.T
    with_wait = np.hstack([drift @ word @ ready for word in words])
    near(with_wait.conj().T @ with_wait, gram)
    # A full-period sample sees identity even though jumps are nonzero.
    near(np.exp(1j*np.pi*delta), 1)
    assert np.max(abs(delta)) > 0
    # Removing storage breaks the deterministic flip hypothesis.
    short, target = transfer(e, 2, [0])
    assert not np.array_equal(short, np.eye(16)[:, target])
    print("Chain: signed jumps recover 3 edges, 4 fields, F_i(t) and e^(-itH);",
          "phase alias, common wait and short ladder controls passed.")


def torus():
    """Check the six-dimer footprint and its missing-site overlap exactly."""
    L = 4
    sites = set(product(range(L), repeat=3))

    def mate(x):
        return (x[0] ^ 1, x[1], x[2])

    for i in sites:
        nbr = {tuple((a + s*(j == axis)) % L for j, a in enumerate(i))
               for s in (-1, 1) for axis in range(3)}
        assert len(nbr) == 6 and mate(i) in nbr
        assert len(nbr | {mate(j) for j in nbr}) == 12
    # The t*=pi/4J echo is -product of these six neighbor signs.
    # Check every independent input to the central star.
    star = labels(7)
    d = 2*star[:, 0]*star[:, 1:].sum(axis=1)
    near(np.exp(1j*np.pi*d/4), -np.prod(star[:, 1:], axis=1))
    assert sorted(set(d)) == list(range(-12, 13, 4))
    for state in (np.kron(I, Z), np.kron(Z, I)):
        op = (R @ state @ R.T).reshape(2, 2, 2, 2)
        weights = []
        for k in (0, 1):
            surviving = op.trace(axis1=k, axis2=k+2)
            assert np.array_equal(surviving, surviving[0, 0]*Z)
            weights.append(int(surviving[0, 0]))
        assert sorted(weights) == [18, 32]  # /50 after normalized partial trace
    print("4^3 torus: all 64 stars span 12 sites; 128 inputs;",
          "7 battery levels; omitting any site costs >=9/50 mean flip error.")


if __name__ == "__main__":
    cube()
    chain()
    torus()
