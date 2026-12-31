"""P09d.3. Exchange two local advances on an incidence ring.

Static internal marker, units hbar=a=1, spinless position times a passive
classical payload. Selected terms are switched on during a pulse. The
uniform Hamiltonian is their sum with the unaddressed terms, not an
additional always-on drift. No low-momentum or autonomous limit is tested.
"""
import numpy as np
from scipy.linalg import expm

J = 4
d = 2*J  # site 2j is cell j, 2j+1 is edge j
I = np.eye(d)
U = np.roll(I, 2, axis=0)
T = np.kron(U, U)
powers = [np.linalg.matrix_power(T, x) for x in range(J)]
lift = np.vstack(powers)/np.sqrt(J)
g = np.array([1., 2.])
lam = 3.
M = 5.  # per particle, exceeds 2 max(g)
tol = 2.e-11


def check(x, y):
    err = np.max(np.abs(x-y))
    assert err < tol, err


def hop(i, j):
    return np.outer(I[i], I[j])+np.outer(I[j], I[i])


def on_each(X):
    return np.array([np.kron(X, I), np.kron(I, X)])


def comm(A, B):
    return A @ B - B @ A


def relative(O):
    # Blocks of the marker-controlled operation times the invariant lift.
    action = np.vstack([V @ O @ V.T @ V for V in powers])/np.sqrt(J)
    check(action, lift @ O)


left = -sum(g*X for g, X in zip(g, on_each(hop(0, 1))))
right = sum(g*X for g, X in zip(g, on_each(hop(1, 2))))
edge = np.outer(I[1], I[1])
contact = np.kron(edge, edge)
P = on_each(np.outer(I[2], I[2]))
D = left+right
rest = 2*M*np.eye(d*d)+sum(V @ D @ V.T for V in powers[1:])
H = rest+D+lam*contact


def pattern(sign):
    # Empty other edge during each carrier's preparation. A signed
    # half-rotation into edge 0 then a full transfer to cell 1.
    state = I[0]
    if sign:
        state = expm(-1j*sign*np.pi/2*hop(1, 2)) @ expm(1j*np.pi/4*hop(0, 1)) @ state
    goal = (I[0]+sign*I[2])/np.sqrt(1+sign**2)
    check(state, goal)
    return goal


def reader():
    # At the source a classical bit controls two CNOTs onto blank payloads.
    # At readout use the same rule for either rail. Copy payload to pointer
    # only if this position is occupied. Position support is exactly bounded.
    blank = np.array([1, 0])
    cnot = np.eye(4)[[0, 1, 3, 2]]
    for b in np.eye(2, dtype=int):
        check(cnot @ np.kron(b, blank), np.kron(b, b))
    patch = np.diag([1]*3+[0]*(d-3))
    read = np.eye(4*d)
    for i in (0, 1, 2):
        read = (np.eye(4*d)+np.kron(np.outer(I[i], I[i]), cnot-np.eye(4))) @ read
    check(read @ np.kron(patch, np.eye(4)), np.kron(patch, cnot))
    for op in (left, right, contact):
        for proj in on_each(patch):
            check(comm(proj, op), 0.)
    check(lift.T @ lift, np.eye(d*d))
    check(np.kron(np.roll(np.eye(J), 1, axis=0), T) @ lift, lift)
    for op in (H, left, right, contact, *P, *on_each(patch)):
        relative(op)


def main():
    reader()
    labels = [(1, 0), (0, 1), (1, 1), (1, -1)]
    copies = np.stack([np.kron(pattern(x), pattern(y)) for x, y in labels], axis=1)
    # Include both independent occupations at one relative address.
    def readouts(states):
        return np.array([(states.conj()*(op @ states)).sum(axis=0).real for op in P]).T

    for share in (0., .5, 1.):
        F, G = (1-share)*left, share*left+right+lam*contact
        check(rest+F+G, H)
        expected = (1-share)*np.array(labels)*g**2
        predicted = np.array([np.diag(copies.T @ comm(op, comm(F, G)) @ copies)
                              for op in P]).T
        check(predicted, expected)
        Dnorm = 2*sum(np.linalg.norm(op, 2) for op in (F, G))
        for eps in (1/16, 1/32, 1/64, 1/128):
            f, h = expm(-1j*eps*F), expm(-1j*eps*G)
            diff = (readouts(h @ f @ copies)-readouts(f @ h @ copies))/eps**2
            error = np.max(np.abs(diff-expected))
            # Real inputs, projectors and generators make the signals even.
            bound = 2*np.exp(Dnorm*eps)*Dnorm**4*eps**2/24
            assert error <= bound+tol/eps**2
            if eps == 1/128:
                assert error < .005
                print("share, predicted, error", share, expected.tolist(), error)
                print("signed copied imbalance", diff[2, 0]-diff[2, 1])

    # Stronger control: the payload IS the spatial phase. Read the plus
    # projector on one rail or its complement. No rail-specific correction.
    plus = pattern(1)
    minus = pattern(-1)
    encoded = np.stack((np.kron(plus, plus), np.kron(minus, minus)), axis=1)
    success = on_each(np.outer(plus, plus))
    for op in success:
        relative(op)
    for share in (0., .5, 1.):
        F, G = (1-share)*left, share*left+right+lam*contact
        # Directly check that the wrong projector kills orders 0 and 1.
        bad = [np.eye(d*d)-success, success]
        for b in (0, 1):
            check(bad[b] @ encoded[:, b], 0.)
            check(bad[b] @ ((F+G) @ encoded[:, b]), 0.)
        K = sum(np.linalg.norm(op, 2) for op in (F, G))
        for eps in (1/16, 1/32, 1/64, 1/128):
            f, h = expm(-1j*eps*F), expm(-1j*eps*G)
            out = (h @ f @ encoded, f @ h @ encoded)
            # No order flag. Use the cross-order pair of opposite labels
            # to lower-bound any binary decoder confined to a single rail.
            rail_errors, lower = [], []
            for j in (0, 1):
                worst = max(np.linalg.norm(bad[b][j] @ state[:, b])**2
                            for b in (0, 1) for state in out)
                def reduced(q):
                    A = q.reshape(d, d)
                    if j:
                        A = A.T
                    return A @ A.conj().T
                delta = reduced(out[0][:, 0])-reduced(out[1][:, 1])
                helstrom = .5-.25*np.sum(abs(np.linalg.eigvalsh(delta)))
                assert helstrom <= worst+tol
                lower.append(helstrom)
                rail_errors.append(worst)
            err = max(rail_errors)
            assert err <= (.5*(K*eps)**2*np.exp(K*eps))**2+tol
            shifts = (readouts(out[0])-readouts(out[1]))/eps**2
            discrepancy = shifts[:, 0]-shifts[:, 1]
            if eps == 1/128:
                assert np.max(abs(discrepancy-(1-share)*np.array([-3., 3.]))) < .005
                predicted = (1-share)**2*g**4/4
                for value in (rail_errors, lower):
                    assert max(abs(np.asarray(value)/eps**4-predicted)) < .005
                assert 0 <= 3*err**2-2*err**3 <= 3*err**2
                print("phase share, worst error, signed imbalance", share, err, discrepancy)
                print("lower, achieved / eps^4", np.array(lower)/eps**4, np.array(rail_errors)/eps**4)
    # Loaded control. Nonzero joint edge occupation can generate entanglement.
    state = (I[0]+I[1]+I[2])/np.sqrt(3)
    loaded = np.kron(state, state)
    for price in (0., lam):
        out = expm(-.25j*(right+price*contact)) @ expm(-.25j*left) @ loaded
        mat = out.reshape(d, d)
        rho = mat @ mat.conj().T
        purity = np.trace(rho @ rho).real
        print("loaded price, reduced purity", price, purity)
        if price:
            assert purity < .99
        else:
            check(purity, 1.)


if __name__ == "__main__":
    main()
