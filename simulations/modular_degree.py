"""T41b. Spin compression and an explicit infinite shareability witness."""
import numpy as np
from scipy.linalg import expm
from scipy.optimize import brentq

k = np.kron
I = np.eye(2)
X = I[::-1]
Z = np.diag([1., -1.])
Y = 1j*X@Z
pauli = (X, Y, Z)
dot = sum(k(s, s)/4 for s in pauli)
cross = [(k(pauli[i], pauli[j])-k(pauli[j], pauli[i]))/4
         for i, j in ((1, 2), (2, 0), (0, 1))]
singlet = np.eye(4)/4-dot
D = 2/np.sqrt(3)*sum(k(a, b) for a, b in zip(pauli, cross))


def close(a, b):
    np.testing.assert_allclose(a, b, atol=2e-10, rtol=2e-10)


def target(r):
    h = 2*np.arctanh(np.sqrt(r))
    rho = expm(-h*D)
    return rho/rho.trace()


def blocks(m):
    # Work in the symmetric subspace of m outer spins, ordered by J_z.
    j = m/2
    n = np.arange(1, m+1)
    up = np.diag(np.sqrt(n*(m+1-n)), 1)
    J = ((up+up.T)/2, (up-up.T)/(2.0j), np.diag(j-np.arange(m+1)))
    M = k(np.eye(m+1), singlet)
    B = np.eye(len(M))-M
    x = sum(k(a, k(b, I)+k(I, b))/2 for a, b in zip(J, pauli))
    L = 4/np.sqrt(3)*sum(k(a, b) for a, b in zip(J, cross))
    e = np.eye(len(M))
    P = -(x+(j+1)*e)@(x-j*e)@B/(j*(j+1))
    low = (x+e)@(x-j*e)@B/(j*(2*j+1))
    high = B-P-low
    a2 = 4*j*(j+1)/3
    close(x, -(j+1)*low-P+j*high)
    close(L@L, a2*(M+P))
    close(L, M@L@P+P@L@M)
    for Q, dim in zip((P, low, high), (m+1, m-1, m+3)):
        close(Q@Q, Q)
        close(Q.trace(), dim)

    def reduced(r):
        s, d = (1+r)/4, -np.sqrt(r)
        p = 3*m*r/(4*(m+2)*s)
        q = (j*(1-s+r)-(j+1)*p)/(2*j+1)
        z = 1-s-p-q
        full = ((s*M+p*P+m*d/(2*a2)*L)/(m+1)
                +q*low/(m-1)+z*high/(m+3))
        def tr_outer(a):
            return a.reshape(m+1, 4, m+1, 4).trace(axis1=0, axis2=2)
        out = k(I/2, tr_outer(full))
        for op, axes in zip(J, pauli):
            out += k(axes, tr_outer(k(op, np.eye(4))@full))/m
        close(out, target(r))
        return np.linalg.eigvalsh(full)[0]
    return reduced


def independent(r):
    # Before a common spin twirl, all outer qubits point up.
    s = (1+r)/4
    p = 3*r/(4*s)
    zero, one = I
    v = (k(zero, one)-k(one, zero))/np.sqrt(2)
    w = (k(zero, one)+k(one, zero))/np.sqrt(2)
    def projector(u):
        return np.outer(u, u.conj())
    bc = (projector(np.sqrt(s)*v+1j*np.sqrt(p)*w)
          + (1-s-p-r)/2*projector(k(zero, zero))
          + (1-s-p+r)/2*projector(k(one, one)))
    assert np.linalg.eigvalsh(bc)[0] > -1e-12
    # Uniform rotation of z to each of six Cartesian directions is
    # sufficient for this axially invariant triple (moments through 3).
    state = k(projector(zero), bc)
    out = 0
    for H, theta in ((X, 0), (X, np.pi), (X, np.pi/2), (X, -np.pi/2),
                     (Y, np.pi/2), (Y, -np.pi/2)):
        U = expm(-.5j*theta*H)
        W = k(k(U, U), U)
        out = out+W@state@W.conj().T/6
    close(out, target(r))


if __name__ == "__main__":
    for m in (2, 3, 4, 5, 8, 16, 32):
        a = m/(m+2)
        root = brentq(lambda r: (1+r)*(3-r-4*a*r)-12*a*a*r, 0., 1.)
        test = blocks(m)
        assert test(root/2) >= -1e-11 and abs(test(root)) < 1e-11
        assert test(root+.01) < -1e-8
        print("m, max r, max cosh(h)", m, root, (1+root)/(1-root))
    for r in (0., .04, .18, .2):
        independent(r)
    print("six-direction common spin mixture passed")
