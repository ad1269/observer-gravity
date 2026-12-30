"""T15–16. Dimer control and a time-independent single-site Ising reader.

Run python check.py autonomous_clock. Dense CPU, no randomness. Order of
factors: clock, source, battery (0 empty), neutral memory (0 blank).
All drift, timing, interaction and readout errors refer to the same G.
"""
from functools import reduce
import numpy as np
from scipy.linalg import eigh, expm
import sympy as sp

X = np.array([[0, 1], [1, 0]])
Z = np.diag([1, -1])
Y = 1j*X@Z
I = np.eye(2)
E = np.diag([0, 1])
zero, one = I[:, [0]], I[:, [1]]
c = np.eye(3)[:, [0]]
pi = np.pi
TOL = 3e-10


def kron(*ops):
    return reduce(np.kron, ops)


def norm(x):
    return np.linalg.norm(x, 2)


def near(a, b, atol=TOL):
    np.testing.assert_allclose(a, b, atol=atol, rtol=0)


def at(n, i, op):
    return kron(*(op if j == i else I for j in range(n)))


def path(n):
    return sum(at(n, j, X) for j in range(n)) + sum(
        at(n, j, Z) @ at(n, j+1, Z) for j in range(n-1))


def majoranas(n):
    return [kron(*([X]*i + [p] + [I]*(n-i-1)))
            for i in range(n) for p in (Z, Y)]


def create(n, vec):
    # [H,(-i)^k gamma_k] = 2 times the neighboring rephased strings.
    return sum(v*(-1j)**k*g for k, (v, g) in
               enumerate(zip(vec, majoranas(n), strict=True)))/np.sqrt(2)


def clock():
    # Exact characteristic polynomials first, then double precision.
    u, v = (3-3*sp.sqrt(21))/8, (3+3*sp.sqrt(21))/8
    a = sp.sqrt(63/(64*v))
    b = sp.sqrt(1-a*a)
    C = sp.Matrix([[0, a, 0], [a, 0, b], [0, b, 0]])
    A = sp.diag(0, u, v)
    x = sp.Symbol("x")
    for s, roots in [(0, [-1, 0, 1]), (1, [-sp.Rational(7, 4), sp.Rational(1, 4),
                                           sp.Rational(9, 4)])]:
        assert sp.simplify((x*sp.eye(3)-C-s*A).det()-sp.prod(x-r for r in roots)) == 0
    assert -sp.diag(1, -1, 1)*(C+A)*sp.diag(1, -1, 1) == C-A
    C, A = (np.array(t, dtype=float) for t in (C, A))
    for s in (0, -1, 1):
        near(expm(-2j*pi*(C+s*A)), np.eye(3)*np.exp(-0.5j*pi*s))
    print("Exact clock cubics and all three conditional phases passed.")
    return C, A


def dimer(C, A):
    H = path(2)
    F = kron(H, I, I) + 2*kron(np.eye(4), E, I)
    Q = kron(X, I, X, X)
    V = kron(A, Q)
    G = kron(np.eye(3), F) + kron(C, np.eye(16)) + V
    lo = np.array([[0, 1, -1, 0]]).T/np.sqrt(2)
    hi = kron(X, I) @ lo
    near(H@lo, -lo)
    near(H@hi, hi)
    pair = np.hstack((kron(c, lo, one, zero), kron(c, hi, zero, one)))
    evolved = expm(-2j*pi*G) @ pair
    near(evolved, -1j*pair@X)
    near(V@pair, 0)
    near(V@evolved, 0)
    assert norm(F@Q-Q@F) > 1
    mid = expm(-0.5j*pi*G)@pair
    assert norm(V@mid) > 0.1
    print("Dimer: exact resonant-sector construction, numerical isometry error",
          f"{norm(evolved+1j*pair@X):.2e}")


def check_moments(C, A):
    # A putative all-input clock-reset map on the dimer. An extra neutral
    # tag orthogonal to the input records discharge, Q does not touch it.
    # Thus the third-moment test misses the map, the fifth rejects it.
    H = path(2)
    F = kron(H, I, I) + 2*kron(np.eye(4), E, I)
    Q = kron(Z, I, X, I)
    G = kron(np.eye(3), F) + kron(C, np.eye(16)) + kron(A, Q)
    lo = np.array([[0, 1, -1, 0]]).T/np.sqrt(2)
    hi = kron(X, I)@lo
    J = kron(np.eye(4), one, zero)
    W = J@(np.eye(4)-lo@lo.T) + kron(hi@lo.T, zero, one)
    near(W.T@W, np.eye(4))
    near(F@W, W@(H+2*np.eye(4)))
    near(W.T@Q@W, 0)
    j, w = kron(c, J), kron(c, W)
    for order in range(1, 6):
        g = np.linalg.matrix_power(G, order)
        diff = w.T@g@w-j.T@g@j
        if order < 5:
            near(diff, 0)
        else:
            pred = norm(A@C@c)**2*(W.T@Q@F@Q@W - J.T@Q@F@Q@J)
            near(diff, pred)
            assert norm(diff) > 1
            print(f"False clean reader: G^1 through G^4 agree, G^5 gap {norm(diff):.8f}.")


def reader(C, A, n=4):
    N = 2*n+1
    assert N % 3 == 0
    H, d = path(n), 2**n
    alpha = np.sqrt(3/N)
    raise_mode = create(n, np.sqrt(2/N)*np.sin(pi*np.arange(1, N)/3))
    hole = raise_mode.conj().T@raise_mode
    occ = np.eye(d)-hole
    near(raise_mode@raise_mode, 0)
    near(raise_mode@raise_mode.conj().T, occ)
    near(H@raise_mode-raise_mode@H, 2*raise_mode)
    F = kron(H, I, I) + 2*kron(np.eye(d), E, I)
    Q = kron(at(n, 0, Z), X, X)
    plus = kron(raise_mode, zero@one.T, X)
    W = plus + plus.conj().T
    energy, B = eigh(F)
    Q0 = B@((B.T@Q@B)*(np.abs(energy[:, None]-energy)<1e-9))@B.T
    near(Q0, alpha*W)
    J = kron(c, np.eye(d), one, zero)
    target = kron(c, np.eye(d*4)-W@W-1j*W)@kron(np.eye(d), one, zero)
    hs = kron(np.eye(3), H, I, I)
    K = 2*kron(np.eye(3*d), E, I)
    M = kron(np.eye(3*d), I, E)
    C0, V0 = kron(C, np.eye(d*4)), kron(A, Q)/alpha
    near(V0@J, 0)
    near(V0@target, 0)
    near(target.conj().T@M@target, hole)
    near((M+K/2)@target, target)
    assert norm(F@Q-Q@F) > 1
    fs = hs+K

    # Direct energy expectation for the maximally mixed source.
    def mean(Y, O):
        return (np.vdot(Y, O@Y)/d).real

    print("epsilon  isometry  worstWrong  clockFail    discharge   sourceGain"
          "   deltaClock  meanV       rmsV")
    for eps in (1/8, 1/16, 1/32, 1/64, 1/128, 1/256, 1/512, 1/1024):
        T = 2*pi/eps
        G = fs + eps*(C0+V0)
        # Evolve the full matrix, without dropping the off-resonant modes.
        vals, U = eigh(G)
        out = U@(np.exp(-1j*vals*T)[:, None]*(U.T@J))
        goal = kron(np.eye(3), B@(np.exp(-1j*energy*T)[:, None]*B.T))@target
        err = norm(out-goal)
        wrong = max(norm((M@out-out)@hole), norm(M@out@occ))**2
        clock_fail = norm(out[4*d:])**2
        near((M+K/2)@out, out)
        p = mean(out, M)
        gain = mean(out, hs)-mean(J, hs)
        dc = eps*(mean(out, C0)-mean(J, C0))
        v = eps*mean(out, V0)
        rms = eps*np.linalg.norm(V0@out, "fro")/np.sqrt(d)
        near(gain-2*p+dc+v, 0)
        assert max(wrong, clock_fail) <= err**2 + TOL
        assert abs(v) <= eps*norm(A)*clock_fail/alpha+TOL
        print(f"{eps:.6f} {err:.6f} {wrong:11.4g} {clock_fail:11.4g}"
              f" {p:11.8f} {gain:11.8f} {dc:11.3g} {v:11.3g} {rms:11.3g}")
    assert max(clock_fail, wrong) < 0.001 and abs(p-0.5) < 0.001
    # A fixed mistuning at the same final epsilon, and a stopped clock.
    for detune, speed in ((0.25, 1), (0, 0)):
        vals, U = eigh(fs + detune*K/2 + eps*(speed*C0+V0))
        out = U@(np.exp(-1j*vals*T)[:, None]*(U.T@J))
        print(f"detuning={detune}, clock rate factor={speed}, discharge={mean(out,M):.3g}")
        assert mean(out, M) < (0.001 if speed else TOL)


if __name__ == "__main__":
    C, A = clock()
    dimer(C, A)
    check_moments(C, A)
    reader(C, A)
