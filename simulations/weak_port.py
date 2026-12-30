"""P01. Numerical stress test of exact conservation on AB, AC, DB, DC.

Run python check.py weak_port. Order A,D,B,C, then a five-level battery
ready at 2. Energies use the original unit, not integer eighths. No random
inputs. All checks use complex128 and absolute tolerances. Singular values
near the cutoff make this diagnostic unsuitable for extrapolation to zero.
"""
from functools import reduce
from itertools import product

import numpy as np
from scipy.linalg import expm

import patch_energy as base


ATOL = 2e-10
SVD_CUTOFF = 1e-10
P, Q = map(base.dense, (base.P, base.Q))
ZB = base.dense(base.op(B=base.Z))
K = base.dense(base.bare) / 8 + P / 4
I = np.eye(16)
BAT = np.eye(5)
V = np.kron(I, BAT[:, [2]])


def check(a, b):
    np.testing.assert_allclose(a, b, atol=ATOL, rtol=0)


def invariant_basis(H, port):
    """Shrink the supported space until [H,·] maps it into itself.

    Independent of the battery and of the shift-by-shift solver in patch_energy.
    """
    pauli = (np.eye(2), np.array([[0, 1], [1, 0]]),
             np.array([[0, -1j], [1j, 0]]), np.diag([1, -1]))
    mats = []
    for letters in product(pauli, repeat=len(port)):
        factors = dict(zip(port, letters))
        mats.append(reduce(np.kron, (factors.get(s, pauli[0]) for s in base.sites)))
    B = np.array(mats).reshape(len(mats), -1).T / 4
    while True:
        ops = B.T.reshape(-1, 16, 16)
        delta = (H @ ops - ops @ H).reshape(len(ops), -1).T
        residual = delta - B @ (B.conj().T @ delta)
        _, s, vh = np.linalg.svd(residual, full_matrices=False)
        assert not np.any((s > SVD_CUTOFF / 10) & (s < SVD_CUTOFF * 10))
        if s[0] <= SVD_CUTOFF:
            return ops
        B = B @ vh[s <= SVD_CUTOFF].conj().T


def pulses(site, step, tag, other):
    """Opposite signed half turns followed by the other visible Z sign."""
    up = base.X * (base.I - base.N)
    gates = []
    for side, sign in zip("BC", (-1, 1)):
        m = base.dense(base.op(**{site: up, side: tag}))
        half = np.kron(m, np.eye(5, k=step))
        gates.append(expm(sign * 0.5j * np.pi * (half + half.conj().T)))
    gates.append(np.kron(base.dense(base.op(**{other: base.Z})), BAT))
    return gates


def readout(gates, total, expected_cost):
    """Controlled loop with a neutral |+> qubit. Compress the + effect."""
    U = np.eye(80)
    for gate, cost in zip(gates, expected_cost, strict=True):
        check(np.linalg.norm(total @ gate - gate @ total, ord=2), cost)
        U = gate @ U
    check(U.conj().T @ U, np.eye(80))
    plus = (V + U @ V) / 2
    return 2 * plus.conj().T @ plus - I


def trial(h, eps, isospectral, p_gates, q_gates):
    J = h * Q + eps * ZB
    H = K + J
    r = np.hypot(h, eps)
    if isospectral:
        check(np.linalg.eigvalsh(H), np.linalg.eigvalsh(base.dense(base.H) / 8))
    spaces = [invariant_basis(H, patch) for patch in base.ports]
    assert list(map(len, spaces)) == [4, 4, 2 if eps else 4, 4]

    # Two stationary pure states. Every surviving letter commutes with the
    # reflection interchanging them, even when the battery is enlarged.
    reflection = (eps * Q - h * ZB) / r
    v = (I + J / r)[:, 0]
    v /= np.linalg.norm(v)
    w = reflection @ v
    check(H @ v, (0.25 + r) * v)
    check(H @ w, (0.25 - r) * w)
    if eps:
        for ops in spaces:
            check(ops @ Q, Q @ ops)
            check(ops @ ZB, ZB @ ops)
            check(ops @ reflection, reflection @ ops)
        check(np.linalg.norm(H - K, ord=2), r)

    total = np.kron(H, BAT) + np.kron(I, np.diag(np.arange(5)))
    p = readout(p_gates, total, [0, 0, 0])
    q = readout(q_gates, total, [2 * abs(eps), 0, 0])
    check(p, P)
    check(q, Q)
    contrast = abs(v.conj() @ q @ v - w.conj() @ q @ w) / 2
    check(contrast, abs(h) / r)

    # Two fresh preparations, each with one Q loop. The first is immediate.
    # A common wait on the second input projects out the transverse component.
    wait = expm(-1j * np.pi * H / (2 * r))
    inferred = base.dense(base.bare) / 8 + p / 4
    inferred += r**2 / (2 * h) * (q + wait.conj().T @ q @ wait)
    check(inferred, H)
    print(f"h={h:.8g} eps={eps:.8g} exact-gate gap={2*r if eps else 0:.8g} "
          f"Q-loop defect={2*abs(eps):.8g} TV={contrast:.8g}")


if __name__ == "__main__":
    p_gates = pulses("A", 1, base.Z, "D")
    q_gates = pulses("D", 2, base.X, "A")
    for eps in (0, 2**-12, 2**-6, -1/8, 3/8):
        trial(1/8, eps, eps == 0, p_gates, q_gates)
    for angle in (0.001, 0.4):
        trial(np.cos(angle)/8, np.sin(angle)/8, True, p_gates, q_gates)
