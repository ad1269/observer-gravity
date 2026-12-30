"""T32. Finite conditional history clock on three open cells (hbar = 1).

Each setting assumes four calibrated, generally dense gates on all three
cells and both reference qubits. One time-independent Hamiltonian per run,
no switching, no postselection. The terminal time and fresh preparations
are inputs. This tests readout, not bulk cancellation or a local compiler.
"""
from functools import reduce

import numpy as np
from scipy.linalg import block_diag, expm


I = np.eye(2)
X = I[::-1]
Z = np.diag([1, -1])
Y = 1j*X@Z
L = 4
TOL = 2e-12


def kron(*ops):
    return reduce(np.kron, ops)


def sym(A, B):
    return (A@B + B@A)/2


def norm(A):
    return np.linalg.norm(A, 2)


def source():
    # Spin, cell, references. The two exterior link displacements are zero.
    a = m = 1.
    n = 4
    S = 1j*(np.eye(3, k=-1)-np.eye(3, k=1))/(2*a)
    left, right = kron(X, I), kron(I, X)
    C = np.eye(12) + block_diag(-left, left-right, right)/n
    values, U = np.linalg.eigh(C)
    assert values.min() > 0
    R = (U/np.sqrt(values))@U.T
    H = m*kron(Z, np.eye(12)) + kron(X, R@kron(S, np.eye(4))@R)

    def shift(v, dressed):
        D = kron(I, sym(np.diag(v), S), np.eye(4))
        if dressed:
            vl, vr = (v[:-1]+v[1:])/2
            D += n/(2*a)*kron(np.eye(6), vl*kron(Y, I)+vr*kron(I, Y))
        return D

    # Positive-energy modes of H(C=I), not of the interacting drift.
    def mode(p, cell):
        spin = [1., p/(m+np.hypot(m, p))]
        u = kron(spin, cell, np.eye(4)[0])
        return u/np.linalg.norm(u)

    u = mode(0, [1, 0, 1])
    w = mode(1/(np.sqrt(2)*a), [1, 1j*np.sqrt(2), -1])
    probes = np.column_stack((u+1j*w, u-1j*w))/np.sqrt(2)
    assert norm(probes.conj().T@probes-I) < TOL
    one, f = np.ones(3), np.array([-1., 0., 1.])
    Q = sym(kron(I, np.diag(f), np.eye(4)), H)
    return H, probes, [
        ("normal", H, Q),
        ("forward bare", shift(one, False), Q),
        ("forward", shift(one, True), Q),
        ("reverse bare", shift(f, False), H),
        ("reverse", shift(f, True), H),
    ]


def history(A, B, delta):
    # Clock, pointer, source. The pointer's |0> arm has identity gates.
    d = len(A)
    a, b = expm(-1j*delta*A), expm(-1j*delta*B)
    gates = (a, b, a.conj().T, b.conj().T)
    G = np.zeros((L+1, 2*d, L+1, 2*d), complex)
    for s, gate in enumerate(gates):
        weight = np.sqrt((s+1)*(L-s))/L
        G[s+1, :, s, :] = weight*block_diag(np.eye(d), gate)
    G = G.reshape(2*d*(L+1), -1)
    return G+G.conj().T, b.conj().T@a.conj().T@b@a


def readout(drift, probes, A, B, delta, J):
    d = len(drift)
    clock = np.eye(L+1)
    ready = kron(clock[:, [0]], np.ones((2, 1)), np.eye(d))/np.sqrt(2)
    path, W = history(A, B, delta)
    goal = (-1j)**L*kron(clock[:, [-1]], np.vstack((np.eye(d), W)))/np.sqrt(2)
    # The path contributes zero initial mean and J^2/L to energy variance.
    assert abs(norm(path)-1) < TOL
    first = path@ready
    assert norm(first.conj().T@first-np.eye(d)/L) < TOL
    T = np.pi*L/(2*J)
    G = J*path + kron(clock, I, drift)
    assert norm(ready.conj().T@G@ready-drift) < TOL
    out = expm(-1j*T*G)@ready
    assert norm(out.conj().T@G@out-drift) < J*TOL
    # Bound the entire initialized isometry, including unfinished paths.
    err, bound = norm(out-goal), T*norm(drift)
    assert err <= bound + TOL
    assert norm(out.conj().T@out-np.eye(d)) < TOL
    pointer = out.conj().T@kron(clock, Y, np.eye(d))@out
    target = (W-W.conj().T)/(2j)
    assert norm(pointer-target) <= 2*err + TOL
    mean = np.diag(probes.conj().T@pointer@probes).real
    return mean, err, bound


def main():
    H, probes, experiments = source()
    print(f"source dimension {len(H)}, drift norm {norm(H):.9f}, clock length {L}")
    print("setting        direct [A,B]/i       Y/delta^2 with drift  max abs error")
    errors = []
    for name, A, B in experiments:
        direct = np.diag(probes.conj().T@(A@B-B@A)@probes).imag
        # Separate finite-loop error from clock error on identical inputs.
        residuals = []
        for delta in (1/8, 1/32, 1/128):
            ideal, _, _ = readout(np.zeros_like(H), probes, A, B, delta, 1)
            residuals.append(max(abs(ideal/delta**2-direct)))
        assert residuals[0] > residuals[1] > residuals[2]
        series = []
        for J in (2**8, 2**18, 2**28):
            signal, err, bound = readout(H, probes, A, B, delta, J)
            assert max(abs(signal-ideal)) <= 2*bound + TOL
            series.append(err)
        errors.append(series)
        estimate = signal/delta**2
        bias = max(abs(estimate-direct))
        assert bias < .002 and min(abs(direct)) > .008
        print(f"{name:14s} {direct[0]:+.8f} {direct[1]:+.8f}  "
              f"{estimate[0]:+.8f} {estimate[1]:+.8f}  {bias:.3g}")
    worst = np.max(errors, axis=0)
    assert worst[0] > worst[1] > worst[2]
    print(f"delta={delta}, J=2^(8,18,28), worst isometry errors {worst}")
    print(f"J={J}, state bound={bound:.6g}, scaled pointer bound={2*bound/delta**2:.6g}")


if __name__ == "__main__":
    main()
