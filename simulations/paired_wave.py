"""T58. Two real oscillators per site plus a filled negative fermion band."""
import numpy as np
from scipy.linalg import eigh, eigvalsh

a, b = .75, .25
d = b*b/a


def box(D, n, gap, scale=1.):
    N = n**D
    one = np.eye(N)
    indices = np.arange(N).reshape((n,)*D)
    edges = np.vstack([one-one[np.roll(indices, -1, axis=j).ravel()] for j in range(D)])
    R = np.vstack([edges, np.sqrt(gap)*one])
    L = R.T@R
    def branch(k):
        B = np.vstack([R, np.diag(np.sqrt(d*k))])
        S = L+d*np.diag(k)
        w2, v = eigh(S)
        w = np.sqrt(w2)
        F = np.block([[np.zeros((N,N)), B.T], [B, np.zeros((len(B),len(B)))]])
        f, V = eigh(scale*F)
        np.testing.assert_allclose(f[:N], -scale*w[::-1], rtol=0., atol=1e-11)
        np.testing.assert_allclose(f[N:-N], 0., rtol=0., atol=1e-11)
        h = np.linalg.solve(S, k)
        E = a*k.sum()-b*b*k@h+w.sum()+f[:N].sum()
        Q = (k*(1-d*h)).sum()
        np.testing.assert_allclose(E-a*Q, (1-scale)*w.sum(), atol=2e-11, rtol=0.)
        return E, Q, (v*w)@v.T, np.sqrt(2)*b*h, V[:, :N], B@(v/w)@v.T
    return L, branch


def logdet(matrix):
    sign, log = np.linalg.slogdet(matrix)
    assert sign > 0
    return log


def compare():
    for D, n, gap in [(1, 9, .3), (2, 5, .1), (3, 4, .1), (3, 4, .01)]:
        L, branch = box(D, n, gap)
        e = np.eye(len(L))
        # k=q/(1-d h) sets exactly equal charge by construction.
        gs = np.linalg.inv(L)
        qs = [.15*e[0], .075*(e[0]+e[1])]
        ks = [q/(1-d*(gs@q)) for q in qs]
        z, x, y = [branch(k) for k in [0*ks[0], *ks]]
        np.testing.assert_allclose([x[0], y[0]], a*.15, atol=3e-11, rtol=0.)
        tau = [d*k@gs.diagonal() for k in ks]
        for u, t in zip([x, y], tau):
            assert np.linalg.norm(u[5]-z[5])**2 <= t+1e-10
        A, B = x[2], y[2]
        delta = x[3]-y[3]
        cov = np.exp(.5*(logdet(A)+logdet(B))-logdet((A+B)/2))
        disp = np.exp(-.5*delta@np.linalg.solve(np.linalg.inv(A)+
                                                np.linalg.inv(B), delta))
        ferm = np.exp(np.linalg.slogdet(x[4].T@y[4])[1])
        assert cov >= np.exp(-sum(tau)/2)-1e-10
        assert ferm**2 >= 1-sum(tau)-1e-10
        assert abs(ferm-abs(np.linalg.det((e+x[5].T@y[5])/2))) < 1e-10
        print(D, n, gap, 'E1 E2 cov disp ferm', np.round([x[0],y[0],cov,disp,ferm],10))


def controls():
    # One percent mismatch, subtract only unloaded energy, take a connected difference.
    for scale in [1., 1.01]:
        L, branch = box(1, 9, .3, scale)
        u, v = .5*np.eye(len(L))[:2]
        def defect(k):
            E, Q = branch(k)[:2]
            return E-a*Q
        val = defect(u+v)-defect(u)-defect(v)+defect(0*u)
        print('scale', scale, 'connected residual', val)
        assert abs(val) < 1e-11 if scale == 1 else abs(val) > 1e-8
    # Excite the second scalar. The mean displacement is unchanged.
    w = np.sqrt(eigvalsh(L))[0]
    print('uncounted energy of one unforced normal mode at zero contact', w)
    assert w > .5


def compact():
    # Two equal-energy arms at positive gap, with source changes of both signs.
    n = 27
    gap = .04
    eye = np.eye(n)
    incidence = eye-np.roll(eye, -1, axis=0)
    L = incidence.T@incidence+gap*eye
    ground = np.vstack([incidence, np.sqrt(gap)*eye])
    def polar(B):
        eig, V = eigh(B.T@B)
        return B@(V/np.sqrt(eig))@V.T
    ref = polar(ground)
    for v in [.09*(eye[0]-eye[1]), .07*(eye[0]+eye[1]-2*eye[2])]:
        psi = 1-d*v
        q = L@v
        k = q/psi
        r = np.sqrt(np.roll(psi, -1)/psi)
        B = np.vstack([np.diag(r)-np.roll(eye, -1, axis=0)/r[:,None],
                       np.diag(np.sqrt(gap/psi))])
        S = L+d*np.diag(k)
        np.testing.assert_allclose(B.T@B, S, atol=1e-14, rtol=0.)
        np.testing.assert_allclose(np.linalg.solve(S,k), v, atol=1e-13, rtol=0.)
        assert k.min() < 0 < k.max() and abs(q.sum()) < 1e-14
        assert abs(a*k.sum()-b*b*k@v) < 1e-14
        C = B-ground
        eps = np.sqrt(np.trace(C@np.linalg.solve(L,C.T)))
        assert eps < .1 and np.linalg.norm(polar(B)-ref) <= 2*eps/(1-eps)
        print('signed branch, bare cost, polar factor bound parameter', a*k.sum(), eps)


def hidden_excitation():
    """Infinite 3D lattice, J=1. Staggering maps the upper edge to zero."""
    from scipy.integrate import quad
    from scipy.special import ive
    from scipy.optimize import brentq

    def heat(delta, r=0, power=0):
        def integrand(t):
            return t**power*np.exp(-delta*t)*ive(0, 2*t)**2*ive(r, 2*t)
        return quad(integrand, 0., np.inf, epsabs=1e-16, epsrel=2e-11)[0]

    strength = 5.  # d times the single held contact
    delta = brentq(lambda z: strength*heat(z)-1, .01, 10.)
    norm2 = heat(delta, power=1)
    freq = np.sqrt(12+delta)
    def shift(r):
        return d*heat(delta, r)**2/(2*freq*norm2)
    print('excess squared frequency, energy', delta, freq)
    print('remote shifts at 0 1 2 4 8 16', [shift(r) for r in [0,1,2,4,8,16]])
    assert abs((6+delta-strength)*heat(delta)-6*heat(delta,1)) < 1e-11
    assert shift(8) < 1e-6*shift(0)
    # Independent edge check by a finite rank-one eigenvalue equation.
    for n in [16, 32, 64]:
        p = 4*np.sin(np.arange(n)*np.pi/n)**2
        symbol = p[:,None,None]+p[None,:,None]+p[None,None,:]
        root = brentq(lambda z: strength*np.mean(1/(symbol+z))-1, .01, 10.)
        print('side, root error', n, abs(root-delta))
    assert abs(root-delta) < 1e-10


if __name__ == '__main__':
    compare()
    controls()
    compact()
    hidden_excitation()
