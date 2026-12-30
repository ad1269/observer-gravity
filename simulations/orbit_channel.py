"""T14. Energy transfer, shell projection, loop counterexample and edge probe.

Deterministic. With Python 3.12 use python check.py orbit_channel at repo root.
Only the chain spectroscopy and dilation use floating point.
"""
from fractions import Fraction
from functools import reduce

import numpy as np


I = np.eye(2, dtype=np.int64)
X = I[::-1]
Z = np.diag([1, -1])
TOL = 2e-10


def near(a, b):
    np.testing.assert_allclose(a, b, atol=TOL, rtol=0)


def local(n, i, pauli):
    return reduce(np.kron, [pauli if j == i else I for j in range(n)])


def comm(a, b):
    return a @ b - b @ a


def model(h, bonds):
    n = len(h)
    fields = [v * local(n, i, X) for i, v in enumerate(h)]
    edges = {(i, j): v * (local(n, i, Z) @ local(n, j, Z))
             for (i, j), v in bonds.items()}
    return fields, edges, sum(fields) + sum(edges.values())


def shells():
    # Branches, repeated weights and opposite signs. Object integers
    # avoid overflow. Project by 1 - product(1 - ad_D^2 / a).
    h = [1, 2, -1, 3, 1]
    bonds = {(0, 1): 2, (0, 2): -2, (0, 3): 1, (1, 4): -1}
    fields, edges, H = model(h, bonds)
    trials = 0
    for root in range(len(h)):
        level = {root: 0}
        while len(level) < len(h):
            for i, j in bonds:
                if (i in level) != (j in level):
                    a, b = (i, j) if i in level else (j, i)
                    level[b] = level[a] + 1
        layers = [[] for _ in range(2*max(level.values()) + 1)]
        for i, term in enumerate(fields):
            layers[2*level[i]].append((h[i], term))
        for ij, term in edges.items():
            layers[2*max(level[i] for i in ij)-1].append((bonds[ij], term))
        # Commuting scalar spectator stands for the battery term.
        residual = H.astype(object) + 7*np.eye(len(H), dtype=object)
        for terms, nxt in zip(layers, layers[1:]):
            D = sum(t for _, t in terms).astype(object)
            residual = residual - D
            rest = residual
            for a in sorted({4*w*w for w, t in terms}):
                rest = rest - comm(D, comm(D, rest))*Fraction(1, a)
            assert np.array_equal(residual - rest, sum(t for _, t in nxt))
            trials += 1
    print("Tree exact: five possible omitted roots,", trials, "layer projections.")


def square():
    # Square 0--1--3--2--0. Twice the singlet projector on 1,2.
    _, _, H = model([1]*4, {(0, 1): 1, (0, 2): 1, (1, 3): 1, (2, 3): 1})
    singlet = np.array([0, 1, -1, 0])
    twice = np.kron(np.kron(I, np.outer(singlet, singlet)), I)
    # Twice |+><-| in the Z basis. A raises the energy of site 3 by two.
    A = twice @ local(4, 3, np.array([[1, -1], [1, -1]]))
    assert np.any(A) and np.array_equal(comm(H, A), 2*A)
    assert np.array_equal(comm(local(4, 0, X), A), 0*A)
    assert np.array_equal(comm(local(4, 0, Z), A), 0*A)
    # Battery 0,2. Conditional swap, written as 4U.
    V = np.kron(A, np.array([[0, 1], [0, 0]]))
    total = np.kron(H, I) + np.kron(np.eye(16, dtype=int), np.diag([0, 2]))
    unit = np.eye(32, dtype=int)
    U4 = 4*unit + V + V.T - (V.T@V + V@V.T)//4
    assert np.array_equal(U4.T @ U4, 16*unit)
    assert not np.any(comm(total, U4))
    assert np.any(comm(np.kron(H, I), U4))
    print("Square exact: three-site conditional exchange conserves total only.")


def recover(omega, prob):
    # Lanczos for multiplication by energy in L²(prob), starting at 1.
    v = np.sqrt(prob)
    result = []
    previous = np.zeros_like(v)
    for _ in range(len(prob)-1):
        w = omega*v - previous
        near(v@w, 0)
        beta = np.linalg.norm(w)
        assert beta > TOL
        previous, v = beta*v, w/beta
        result.append(beta/2)
    near(omega*v, previous)
    return np.array(result)


def chain():
    h = [2, -3, 2, 1]
    j = [1, -2, 3]
    n = len(h)
    d = 2**n
    H = model(h, {(i, i+1): w for i, w in enumerate(j)})[2]
    F = local(n, 0, Z)
    # No assumed free-fermion formulas here. Resolve modes by dense ED.
    energies, basis = np.linalg.eigh(H)
    matrix = basis.T @ F @ basis
    freq = energies[:, None]-energies
    omega = []
    for f in np.sort(freq[np.abs(matrix) > 1e-11]):
        if not omega or f-omega[-1] > 1e-9:
            omega.append(f)
    omega = np.array(omega)
    assert len(omega) == 2*n and np.min(np.diff(omega)) > 0.01
    assert np.min(np.abs(omega)) > 0.01
    modes = [basis @ (matrix*(np.abs(freq-w) < 1e-9)) @ basis.T for w in omega]
    near(sum(modes), F)
    for w, a in zip(omega, modes):
        near(comm(H, a), w*a)
    # Twice as many apparatus states as battery energies (one neutral flag).
    levels = 20 - np.r_[0., omega]
    m = 2*len(levels)
    B = np.eye(m)
    K = np.diag(np.repeat(levels, 2))
    full = np.kron(H, B) + np.kron(np.eye(d), K)
    V = np.kron(np.eye(d), B[:, [0]])
    out = sum(np.kron(a, B[:, [2*r+3]]) for r, a in enumerate(modes))
    W = out @ V.T
    U = W + W.T + np.eye(m*d) - V@V.T - out@out.T
    near(U.T@U, np.eye(m*d))
    near(comm(full, U), 0)
    near(U@V, out)
    # Read the level probabilities of the maximally mixed input.
    amps = (U@V).reshape(d, len(levels), 2, d)
    p = (amps**2).sum(axis=(0, 2, 3))/d
    near(p[0], 0)
    near(p.sum(), 1)
    weights = recover(levels[0]-levels[1:], p[1:])
    expected = [abs(v) for pair in zip(h, j+[0]) for v in pair][:-1]
    near(weights, expected)

    t = 0.321
    A = U.T @ (np.tile(np.exp(1j*t*(levels[0]-np.diag(K))), d)[:, None]*out)
    M = V.T@A
    D = (basis*np.exp(1j*t*energies)) @ basis.T
    target = F.T@D@F@D.conj().T
    pinched = basis @ ((basis.T@target@basis)*(np.abs(freq)<1e-9)) @ basis.T
    near(M, pinched)
    leak = np.linalg.norm(A-V@M, "fro")/np.sqrt(d)
    near(leak, np.linalg.norm(target-pinched, "fro")/np.sqrt(d))
    assert leak > 0.1
    # Nonzero transverse field is essential. Removing it decouples F.
    H0 = model([0]*n, {(i, i+1): w for i, w in enumerate(j)})[2]
    assert not np.any(comm(H0, F))
    print(f"Chain: {len(levels)} levels, recovered {weights.round(8)}, "
          f"RMS echo leakage {leak:.8f}, max coupling error "
          f"{np.max(abs(weights-expected)):.2e}")


if __name__ == "__main__":
    shells()
    square()
    chain()
